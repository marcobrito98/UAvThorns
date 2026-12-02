#include "star_data.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { F1, F2, F0, H1, H2, V, NFIELDS };

static int fail(char *error, size_t n, const char *message) {
  if (n) snprintf(error, n, "%s", message);
  return -1;
}

void ps_free(PSStarTable *table) {
  free(table->values);
  memset(table, 0, sizeof(*table));
}

int ps_load(PSStarTable *table, const char *path, char *error, size_t n) {
  FILE *file;
  char line[2048], msg[256];
  double *rows = NULL;
  size_t count = 0, capacity = 0, lineno = 0, nr = 0;
  memset(table, 0, sizeof(*table));
  file = fopen(path, "r");
  if (!file) {
    snprintf(msg, sizeof(msg), "Cannot open star data: %s", strerror(errno));
    return fail(error, n, msg);
  }
  while (fgets(line, sizeof(line), file)) {
    char *p = line, *end;
    double v[10];
    ++lineno;
    while (isspace((unsigned char)*p)) ++p;
    if (!*p || *p == '#') continue;
    for (char *q = p; *q; ++q) if (*q == 'D' || *q == 'd') *q = 'E';
    for (int j = 0; j < 10; ++j) {
      v[j] = strtod(p, &end);
      if (p == end || !isfinite(v[j])) goto malformed;
      p = end;
    }
    while (isspace((unsigned char)*p)) ++p;
    if (*p && *p != '#') goto malformed;
    if (fabs(v[5]) > 1e-10 || fabs(v[8]) > 1e-10) {
      fclose(file); free(rows);
      return fail(error, n, "Only static m=0 data with W=H3=0 are supported");
    }
    if (count == capacity) {
      size_t next = capacity ? 2 * capacity : 1024;
      double *grown = realloc(rows, next * 10 * sizeof(*rows));
      if (!grown) { fclose(file); free(rows); return fail(error, n, "Out of memory reading star data"); }
      rows = grown; capacity = next;
    }
    memcpy(rows + 10 * count, v, sizeof(v));
    if (count && !nr && fabs(v[1] - rows[1]) > 1e-12) nr = count;
    ++count;
  }
  if (ferror(file)) { fclose(file); free(rows); return fail(error, n, "Error reading star data"); }
  fclose(file);
  if (nr < 4 || count % nr || count / nr < 4) {
    free(rows); return fail(error, n, "Expected a rectangular grid with at least four points in each direction");
  }
  const size_t nt = count / nr;
  const double dx = (rows[10*(nr-1)] - rows[0]) / (nr-1);
  const double dt = (rows[10*nr*(nt-1)+1] - rows[1]) / (nt-1);
  const double half_pi = acos(-1.0) / 2;
  if (!(dx > 0 && dt > 0) || fabs(rows[0]) > 1e-10 || fabs(rows[1]) > 1e-10 ||
      fabs(rows[10*(nr-1)]-1) > 1e-10 || fabs(rows[10*nr*(nt-1)+1]-half_pi) > 1e-10) {
    free(rows); return fail(error, n, "Expected x in [0,1] and theta in [0,pi/2]");
  }
  for (size_t j = 0; j < nt; ++j) for (size_t i = 0; i < nr; ++i) {
    const double *v = rows + 10*(i + nr*j);
    if (fabs(v[0] - i*dx) > 1e-8 || fabs(v[1] - j*dt) > 1e-8) {
      free(rows); return fail(error, n, "Star grid must be uniformly spaced and ordered with x fastest");
    }
  }
  double field_max = 0, parity_error = 0;
  for (size_t k = 0; k < count; ++k) {
    const double *v = rows + 10*k;
    field_max = fmax(field_max, fmax(fabs(v[6]), fmax(fabs(v[7]), fabs(v[9]))));
  }
  for (size_t i = 0; i < nr; ++i) {
    const double *axis = rows + 10*i, *equator = rows + 10*(i+nr*(nt-1));
    parity_error = fmax(parity_error, fmax(fabs(axis[7]), fmax(fabs(equator[6]), fabs(equator[9]))));
  }
  if (parity_error > 1e-8*fmax(1.0, field_max)) {
    free(rows); return fail(error, n, "Data do not have the required axis regularity and odd equatorial parity");
  }
  table->values = malloc(count * NFIELDS * sizeof(*table->values));
  if (!table->values) { free(rows); return fail(error, n, "Out of memory storing star data"); }
  for (size_t k = 0; k < count; ++k) {
    const double *v = rows + 10*k;
    double *d = table->values + NFIELDS*k;
    d[F1] = v[2]; d[F2] = v[3]; d[F0] = v[4];
    d[H1] = v[6]; d[H2] = v[7]; d[V] = v[9];
  }
  free(rows);
  table->nr = nr; table->nt = nt; table->dx = dx; table->dt = dt;
  return 0;
malformed:
  snprintf(msg, sizeof(msg), "Malformed or non-finite data at line %zu", lineno);
  fclose(file); free(rows); return fail(error, n, msg);
}

/* Interpolate a uniform grid with four-point Lagrange polynomials.  Reflect
 * angular stencils at the axis and equator using the parity in notes1.tex. */
static void weights(double t, double w[4], double dw[4]) {
  for (int i = 0; i < 4; ++i) {
    w[i] = 1; dw[i] = 0;
    for (int j = 0; j < 4; ++j) if (j != i) w[i] *= (t-j)/(double)(i-j);
    for (int k = 0; k < 4; ++k) if (k != i) {
      double term = 1.0/(i-k);
      for (int j = 0; j < 4; ++j) if (j != i && j != k) term *= (t-j)/(double)(i-j);
      dw[i] += term;
    }
  }
}

static void interpolate(const PSStarTable *t, double x, double th,
                        double f[NFIELDS], double fx[NFIELDS], double ft[NFIELDS]) {
  int ir = (int)floor(x/t->dx)-1, it = (int)floor(th/t->dt)-1;
  if (ir < 0) ir = 0;
  if (ir > (int)t->nr-4) ir = (int)t->nr-4;
  double wr[4], dr[4], wt[4], dt[4];
  weights(x/t->dx-ir, wr, dr); weights(th/t->dt-it, wt, dt);
  memset(f, 0, NFIELDS*sizeof(*f)); memset(fx, 0, NFIELDS*sizeof(*fx));
  memset(ft, 0, NFIELDS*sizeof(*ft));
  for (int j = 0; j < 4; ++j) {
    int jt = it+j, axis = 0, equator = 0;
    if (jt < 0) { jt = -jt; axis = 1; }
    if (jt >= (int)t->nt) { jt = 2*((int)t->nt-1)-jt; equator = 1; }
    for (int i = 0; i < 4; ++i) {
      const double *row = t->values + NFIELDS*(ir+i+t->nr*jt);
      for (int k = 0; k < NFIELDS; ++k) {
        const double s = ((axis && k == H2) || (equator && (k == H1 || k == V))) ? -1 : 1;
        const double val = s*row[k];
        f[k] += wr[i]*wt[j]*val;
        fx[k] += dr[i]*wt[j]*val/t->dx;
        ft[k] += wr[i]*dt[j]*val/t->dt;
      }
    }
  }
}

int ps_evaluate(const PSStarTable *table, const PSStarParameters *par,
                const double position[3], PSStarPoint *point) {
  double d[3], er[3], et[3], r2 = 0, costh = 0;
  memset(point, 0, sizeof(*point));
  if (!table->values || !(par->mu > 0) || !(par->compactification > 0)) return -1;
  for (int i = 0; i < 3; ++i) { d[i] = par->mu*(position[i]-par->center[i]); r2 += d[i]*d[i]; }
  double r = sqrt(r2);
  if (r < table->dx * par->compactification * 1e-3) {
    r = table->dx * par->compactification * 1e-3;
    for (int i = 0; i < 3; ++i) er[i] = par->axis[i];
  } else {
    for (int i = 0; i < 3; ++i) er[i] = d[i]/r;
  }
  for (int i = 0; i < 3; ++i) costh += er[i]*par->axis[i];
  if (costh > 1) costh = 1;
  if (costh < -1) costh = -1;
  const double sign = costh < 0 ? -1 : 1;
  const double sth = sqrt(fmax(0, 1-costh*costh));
  if (sth > 1e-10) {
    for (int i = 0; i < 3; ++i) et[i] = (costh*er[i]-par->axis[i])/sth;
  } else {
    for (int i = 0; i < 3; ++i) et[i] = 0;
  }
  const double x = r/(par->compactification+r), th = acos(fabs(costh));
  double f[NFIELDS], fx[NFIELDS], ft[NFIELDS];
  interpolate(table, x, th, f, fx, ft);
  const double dxdr = par->compactification / ((par->compactification+r)*(par->compactification+r));
  const double scale = par->field_scale;
  const double ar = sign * f[H1]/r, at = f[H2]/r;
  const double e_r = sign*(par->omega*f[H1]/r + fx[V]*dxdr);
  const double e_t = (par->omega*f[H2] + ft[V])/r;
  const double edens = scale*par->mu*exp(f[F2]-f[F0]);
  const double curl = scale*par->mu*(fx[H2]*dxdr-ft[H1]/r)/r;
  for (int i = 0; i < 3; ++i) {
    point->a[i] = scale*(ar*er[i]+at*et[i]);
    point->ebar[i] = edens*(e_r*er[i]+e_t*et[i]);
  }
  point->phibar = -sign*scale*exp(2*f[F1]+f[F2]-f[F0])*f[V];
  point->curl_a2 = curl*curl;
  point->f1 = f[F1]; point->f2 = f[F2]; point->f0 = f[F0];
  return 0;
}

/* The phase-space conformal scaling is A_i unchanged, E^i=psi^-6 Ebar^i,
 * Aphi=psi^-6 phibar.  In ComplexProcaEvolve, 8 pi rho is the sum of
 * E^2+B^2+mu^2(Aphi^2+A_i A^i). */
void ps_matter_terms(const PSStarPoint *p, double mu, double psi,
                     double *source, double *derivative) {
  double a2 = 0, e2 = p->curl_a2;
  for (int i = 0; i < 3; ++i) { a2 += p->a[i]*p->a[i]; e2 += p->ebar[i]*p->ebar[i]; }
  const double p2 = psi*psi, p3 = p2*psi, p4 = p2*p2, p7 = p4*p3, p8 = p4*p4;
  const double mu2 = mu*mu, phi2 = p->phibar*p->phibar;
  *source = 0.25*(e2/p3 + mu2*phi2/p7 + mu2*a2*psi);
  *derivative = 0.25*(-3*e2/p4 - 7*mu2*phi2/p8 + mu2*a2);
}
