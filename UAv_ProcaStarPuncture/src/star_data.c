#include "star_data.h"

#include <ctype.h>
#include <complex.h>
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
  point->curl_a[0] = curl*(er[1]*et[2]-er[2]*et[1]);
  point->curl_a[1] = curl*(er[2]*et[0]-er[0]*et[2]);
  point->curl_a[2] = curl*(er[0]*et[1]-er[1]*et[0]);
  point->phibar = -sign*scale*exp(2*f[F1]+f[F2]-f[F0])*f[V];
  point->curl_a2 = curl*curl;
  point->f1 = f[F1]; point->f2 = f[F2]; point->f0 = f[F0];
  return 0;
}

/* Pull back the isolated spacetime and Proca tensors to a slice t=0 in
 * coordinates moving with respect to the star.  The Lorentz transformation
 * is defined in the asymptotically Cartesian coordinates, not in a local
 * orthonormal tetrad.  The new slice must remain spacelike in the seed
 * metric.  Return densitized fields so the Proca constraint has the same
 * conformal scaling as in the unboosted construction. */
int ps_evaluate_boosted(const PSStarTable *table, const PSStarParameters *par,
                        const double velocity[3], const double position[3],
                        PSBoostPoint *point) {
  double v2 = 0, vdotx = 0, distance[3];
  memset(point, 0, sizeof(*point));
  for (int i = 0; i < 3; ++i) {
    if (!isfinite(velocity[i]) || !isfinite(position[i])) return -1;
    v2 += velocity[i]*velocity[i];
    distance[i] = position[i]-par->center[i];
    vdotx += velocity[i]*distance[i];
  }
  if (!(v2 < 1)) return -1;
  const double lorentz = 1/sqrt(1-v2);
  const double factor = lorentz*lorentz/(lorentz+1);
  double rest_position[3];
  for (int i = 0; i < 3; ++i)
    rest_position[i] = position[i] + factor*velocity[i]*vdotx;
  PSStarPoint seed;
  if (ps_evaluate(table, par, rest_position, &seed)) return -1;
  if (v2 == 0) {
    for (int i = 0; i < 3; ++i) {
      point->a[0][i] = seed.a[i];
      point->ebar[1][i] = seed.ebar[i];
      point->bbar[0][i] = seed.curl_a[i];
    }
    point->phibar[1] = seed.phibar;
    return 0;
  }

  /* Spatial Cartesian form of the seed metric.  The F2 direction is the
   * azimuthal unit vector around the star's axis. */
  double er[3], ephi[3] = {0, 0, 0}, length2 = 0, costh = 0;
  for (int i = 0; i < 3; ++i) {
    er[i] = rest_position[i]-par->center[i];
    length2 += er[i]*er[i];
  }
  if (length2 > 0) {
    for (int i = 0; i < 3; ++i) { er[i] /= sqrt(length2); costh += er[i]*par->axis[i]; }
    const double st = sqrt(fmax(0, 1-costh*costh));
    if (st > 1e-10) {
      ephi[0] = (par->axis[1]*er[2]-par->axis[2]*er[1])/st;
      ephi[1] = (par->axis[2]*er[0]-par->axis[0]*er[2])/st;
      ephi[2] = (par->axis[0]*er[1]-par->axis[1]*er[0])/st;
    }
  }
  const double lapse0 = exp(seed.f0), root0 = exp(2*seed.f1+seed.f2);
  const double gmer = exp(2*seed.f1), gaz = exp(2*seed.f2);
  double metric0[4][4] = {{0}}, lambda[4][4] = {{0}}, metric[4][4] = {{0}};
  metric0[0][0] = -lapse0*lapse0;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    metric0[i+1][j+1] = (i == j ? gmer : 0) + (gaz-gmer)*ephi[i]*ephi[j];
  lambda[0][0] = lorentz;
  for (int i = 0; i < 3; ++i) {
    lambda[0][i+1] = lambda[i+1][0] = -lorentz*velocity[i];
    for (int j = 0; j < 3; ++j)
      lambda[i+1][j+1] = (i == j ? 1 : 0) + factor*velocity[i]*velocity[j];
  }
  for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b)
    for (int c = 0; c < 4; ++c) for (int d = 0; d < 4; ++d)
      metric[a][b] += lambda[c][a]*lambda[d][b]*metric0[c][d];

  const double xx = metric[1][1], xy = metric[1][2], xz = metric[1][3];
  const double yy = metric[2][2], yz = metric[2][3], zz = metric[3][3];
  const double det = xx*yy*zz + 2*xy*xz*yz - xx*yz*yz - yy*xz*xz - zz*xy*xy;
  if (!(xx > 0 && xx*yy-xy*xy > 0 && det > 0) || !isfinite(det)) return -1;
  double inverse[3][3] = {
    {(yy*zz-yz*yz)/det, (xz*yz-xy*zz)/det, (xy*yz-xz*yy)/det},
    {(xz*yz-xy*zz)/det, (xx*zz-xz*xz)/det, (xy*xz-xx*yz)/det},
    {(xy*yz-xz*yy)/det, (xy*xz-xx*yz)/det, (xx*yy-xy*xy)/det}
  };
  double shift[3] = {0, 0, 0}, lapse2 = -metric[0][0];
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    shift[i] += inverse[i][j]*metric[0][j+1];
  for (int i = 0; i < 3; ++i) lapse2 += metric[0][i+1]*shift[i];
  if (!(lapse2 > 0) || !isfinite(lapse2)) return -1;

  const double complex phase = cexp(I*par->mu*par->omega*lorentz*vdotx);
  double complex a0[4] = {0}, f0[4][4] = {{0}}, a[4] = {0}, f[4][4] = {{0}};
  a0[0] = -I*lapse0*seed.phibar/root0;
  for (int i = 0; i < 3; ++i) {
    a0[i+1] = seed.a[i];
    for (int j = 0; j < 3; ++j)
      f0[0][i+1] += -I*lapse0*metric0[i+1][j+1]*seed.ebar[j]/root0;
    f0[i+1][0] = -f0[0][i+1];
  }
  f0[2][3] = seed.curl_a[0]; f0[3][2] = -seed.curl_a[0];
  f0[3][1] = seed.curl_a[1]; f0[1][3] = -seed.curl_a[1];
  f0[1][2] = seed.curl_a[2]; f0[2][1] = -seed.curl_a[2];
  for (int m = 0; m < 4; ++m) {
    for (int n = 0; n < 4; ++n) a[m] += phase*lambda[n][m]*a0[n];
    for (int n = 0; n < 4; ++n) for (int p = 0; p < 4; ++p)
      for (int q = 0; q < 4; ++q) f[m][n] += phase*lambda[p][m]*lambda[q][n]*f0[p][q];
  }
  const double root = sqrt(det), lapse = sqrt(lapse2);
  double complex phi = -a[0], e[3] = {0}, b[3] = {f[2][3], f[3][1], f[1][2]};
  for (int i = 0; i < 3; ++i) phi += shift[i]*a[i+1];
  phi *= root/lapse;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
    double complex electric_covector = f[0][j+1];
    for (int k = 0; k < 3; ++k) electric_covector -= shift[k]*f[k+1][j+1];
    e[i] -= root*inverse[i][j]*electric_covector/lapse;
  }
  for (int i = 0; i < 3; ++i) {
    point->a[0][i] = creal(a[i+1]); point->a[1][i] = cimag(a[i+1]);
    point->ebar[0][i] = creal(e[i]); point->ebar[1][i] = cimag(e[i]);
    point->bbar[0][i] = creal(b[i]); point->bbar[1][i] = cimag(b[i]);
    if (!isfinite(point->a[0][i]) || !isfinite(point->a[1][i]) ||
        !isfinite(point->ebar[0][i]) || !isfinite(point->ebar[1][i]) ||
        !isfinite(point->bbar[0][i]) || !isfinite(point->bbar[1][i])) return -1;
  }
  point->phibar[0] = creal(phi); point->phibar[1] = cimag(phi);
  return isfinite(point->phibar[0]) && isfinite(point->phibar[1]) ? 0 : -1;
}

void ps_boost_matter_terms(const PSBoostPoint *p, double mu, double psi,
                           double *source, double *derivative, double momentum[3]) {
  double a2 = 0, e2 = 0, phi2 = 0;
  for (int i = 0; i < 3; ++i) momentum[i] = 0;
  for (int part = 0; part < 2; ++part) {
    phi2 += p->phibar[part]*p->phibar[part];
    for (int i = 0; i < 3; ++i) {
      a2 += p->a[part][i]*p->a[part][i];
      e2 += p->ebar[part][i]*p->ebar[part][i] + p->bbar[part][i]*p->bbar[part][i];
      const int j = (i+1)%3, k = (i+2)%3;
      momentum[i] += p->ebar[part][j]*p->bbar[part][k]
                   - p->ebar[part][k]*p->bbar[part][j]
                   + mu*mu*p->phibar[part]*p->a[part][i];
    }
  }
  const double p2 = psi*psi, p3 = p2*psi, p4 = p2*p2, p7 = p4*p3, p8 = p4*p4;
  const double mu2 = mu*mu;
  *source = 0.25*(e2/p3 + mu2*phi2/p7 + mu2*a2*psi);
  *derivative = 0.25*(-3*e2/p4 - 7*mu2*phi2/p8 + mu2*a2);
  /* Returned momentum is 8 pi psi^6 j_i, matching ComplexProcaEvolve. */
  for (int i = 0; i < 3; ++i) momentum[i] *= 2;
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
