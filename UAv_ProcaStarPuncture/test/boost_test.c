#include "../src/star_data.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void check(int ok, const char *what) {
  if (!ok) { fprintf(stderr, "FAIL: %s\n", what); exit(1); }
}

static void near(double got, double expected, double tolerance, const char *what) {
  if (fabs(got-expected) > tolerance) {
    fprintf(stderr, "FAIL: %s: got %.15g, expected %.15g\n", what, got, expected);
    exit(1);
  }
}

/* A flat-space, spatially uniform A_z exp(-i mu t) is an exact Proca
 * solution.  Tabulate it on an interior ball and taper it outside, so that
 * Lorentz-transformed values and the Gauss constraint have independent,
 * analytic answers without requiring the user's star table. */
int main(int argc, char **argv) {
  const size_t nr = 1200, nt = 120;
  const double half_pi = acos(-1.0)/2;
  PSStarTable table = {nr, nt, 1.0/(nr-1), half_pi/(nt-1), NULL};
  table.values = calloc(nr*nt*6, sizeof(*table.values));
  check(table.values != NULL, "allocate synthetic table");
  for (size_t j = 0; j < nt; ++j) for (size_t i = 0; i < nr; ++i) {
    const double x = i*table.dx, th = j*table.dt;
    const double r = i+1 == nr ? 1e100 : x/(1-x);
    const double q = (r-4)/2;
    const double taper = r <= 4 ? 1 : r >= 6 ? 0 :
      1 - q*q*q*(10+q*(-15+6*q));
    double *v = table.values + 6*(i+nr*j);
    v[3] = r*taper*cos(th); v[4] = -r*taper*sin(th);
  }
  PSStarParameters model = {{0,0,0}, {0,0,1}, 1, 1, 1, 1};
  const double pos[3] = {0.32, -0.27, 0.41};
  const double velocities[][3] = {{0,0,0}, {0.2,0,0}, {0,0,-0.23}, {0.12,-0.16,0.2}};
  for (size_t case_n = 0; case_n < sizeof(velocities)/sizeof(*velocities); ++case_n) {
    const double *vel = velocities[case_n];
    double v2 = 0, vdotx = 0;
    for (int i = 0; i < 3; ++i) { v2 += vel[i]*vel[i]; vdotx += vel[i]*pos[i]; }
    const double g = 1/sqrt(1-v2), f = g*g/(g+1), phase = g*vdotx;
    const double c = cos(phase), s = sin(phase);
    PSBoostPoint point;
    check(ps_evaluate_boosted(&table, &model, vel, pos, &point) == 0, "evaluate boosted point");
    for (int i = 0; i < 3; ++i) {
      const double av = (i == 2 ? 1 : 0) + f*vel[2]*vel[i];
      const double ev = g*(i == 2 ? 1 : 0) - f*vel[2]*vel[i];
      const double bv = g*(i == 0 ? vel[1] : i == 1 ? -vel[0] : 0);
      near(point.a[0][i], av*c, 5e-7, "real Lorentz-transformed potential");
      near(point.a[1][i], av*s, 5e-7, "imaginary Lorentz-transformed potential");
      near(point.ebar[0][i], -ev*s, 5e-7, "real Lorentz-transformed electric field");
      near(point.ebar[1][i], ev*c, 5e-7, "imaginary Lorentz-transformed electric field");
      near(point.bbar[0][i], -bv*s, 5e-7, "real Lorentz-transformed magnetic field");
      near(point.bbar[1][i], bv*c, 5e-7, "imaginary Lorentz-transformed magnetic field");
    }
    near(point.phibar[0], g*vel[2]*c, 5e-7, "real Lorentz-transformed scalar");
    near(point.phibar[1], g*vel[2]*s, 5e-7, "imaginary Lorentz-transformed scalar");

    double div[2] = {0,0}, da[2][3][3] = {{{0}}};
    const double h = 2e-4;
    for (int i = 0; i < 3; ++i) {
      double x[3] = {pos[0], pos[1], pos[2]}; PSBoostPoint plus, minus;
      x[i] += h; check(ps_evaluate_boosted(&table, &model, vel, x, &plus) == 0, "positive offset");
      x[i] -= 2*h; check(ps_evaluate_boosted(&table, &model, vel, x, &minus) == 0, "negative offset");
      for (int part = 0; part < 2; ++part) {
        div[part] += (plus.ebar[part][i]-minus.ebar[part][i])/(2*h);
        for (int j = 0; j < 3; ++j)
          da[part][i][j] = (plus.a[part][j]-minus.a[part][j])/(2*h);
      }
    }
    for (int part = 0; part < 2; ++part) {
      near(div[part]+point.phibar[part], 0, 3e-5, "boosted Gauss constraint");
      for (int i = 0; i < 3; ++i) {
        const int j = (i+1)%3, k = (i+2)%3;
        near(da[part][j][k]-da[part][k][j], point.bbar[part][i], 2e-5,
             "boosted magnetic field agrees with curl of potential");
      }
    }
    double source, derivative, momentum[3], plus, minus, unused, unused_mom[3];
    ps_boost_matter_terms(&point, 1, 1.7, &source, &derivative, momentum);
    ps_boost_matter_terms(&point, 1, 1.7+h, &plus, &unused, unused_mom);
    ps_boost_matter_terms(&point, 1, 1.7-h, &minus, &unused, unused_mom);
    near(derivative, (plus-minus)/(2*h), 2e-8, "boosted source Jacobian");
    for (int i = 0; i < 3; ++i)
      near(momentum[i], 2*g*g*vel[i], 3e-6, "boosted Proca momentum source");
  }
  const double too_fast[3] = {1,0,0}; PSBoostPoint rejected;
  check(ps_evaluate_boosted(&table, &model, too_fast, pos, &rejected) != 0,
        "reject a luminal boost");

  /* Repeat Gauss and curl checks in a non-Minkowski constant seed metric.
   * Its homogeneous exact Proca mode has omega = lapse * mu. */
  for (size_t i = 0; i < nr*nt; ++i) {
    table.values[6*i] = table.values[6*i+1] = 0.15;
    table.values[6*i+2] = -0.2;
  }
  model.omega = exp(-0.2);
  const double curved_v[3] = {0.2,-0.16,0.11};
  PSBoostPoint curved;
  check(ps_evaluate_boosted(&table, &model, curved_v, pos, &curved) == 0,
        "evaluate non-Minkowski boosted seed");
  double curved_div[2] = {0}, curved_da[2][3][3] = {{{0}}};
  const double dh = 2e-4;
  for (int i = 0; i < 3; ++i) {
    double x[3] = {pos[0], pos[1], pos[2]}; PSBoostPoint plus, minus;
    x[i] += dh; check(ps_evaluate_boosted(&table, &model, curved_v, x, &plus) == 0, "curved positive offset");
    x[i] -= 2*dh; check(ps_evaluate_boosted(&table, &model, curved_v, x, &minus) == 0, "curved negative offset");
    for (int part = 0; part < 2; ++part) {
      curved_div[part] += (plus.ebar[part][i]-minus.ebar[part][i])/(2*dh);
      for (int j = 0; j < 3; ++j)
        curved_da[part][i][j] = (plus.a[part][j]-minus.a[part][j])/(2*dh);
    }
  }
  for (int part = 0; part < 2; ++part) {
    near(curved_div[part]+curved.phibar[part], 0, 3e-5, "curved-seed boosted Gauss constraint");
    for (int i = 0; i < 3; ++i) {
      const int j = (i+1)%3, k = (i+2)%3;
      near(curved_da[part][j][k]-curved_da[part][k][j], curved.bbar[part][i], 2e-5,
           "curved-seed boosted magnetic field");
    }
  }
  for (size_t i = 0; i < nr*nt; ++i) {
    table.values[6*i] = table.values[6*i+1] = 0;
    table.values[6*i+2] = 1;
  }
  const double nonspacelike[3] = {0.9,0,0};
  check(ps_evaluate_boosted(&table, &model, nonspacelike, pos, &rejected) != 0,
        "reject a non-spacelike boosted seed slice");
  ps_free(&table);
  puts("Boosted seed checks passed.");
  if (argc > 1) {
    PSStarTable actual = {0}; char error[256];
    check(ps_load(&actual, argv[1], error, sizeof(error)) == 0, error);
    PSStarParameters real_model = {{0,0,0}, {0.6,0,0.8}, 1, 1.5702, 0.82, 1};
    const double velocity[3] = {0.04,-0.08,0.03};
    const double positions[][3] = {{0.5,0.3,1.1},{1.4,0.7,2.1},{2.5,-1.2,-1.7}};
    for (size_t n = 0; n < sizeof(positions)/sizeof(*positions); ++n) {
      PSBoostPoint point; double div[2] = {0}, da[2][3][3] = {{{0}}};
      check(ps_evaluate_boosted(&actual, &real_model, velocity, positions[n], &point) == 0,
            "evaluate boosted tabulated star");
      const double h = 2e-4;
      for (int i = 0; i < 3; ++i) {
        double x[3] = {positions[n][0],positions[n][1],positions[n][2]}; PSBoostPoint plus, minus;
        x[i] += h; check(ps_evaluate_boosted(&actual, &real_model, velocity, x, &plus) == 0, "tabulated positive offset");
        x[i] -= 2*h; check(ps_evaluate_boosted(&actual, &real_model, velocity, x, &minus) == 0, "tabulated negative offset");
        for (int part = 0; part < 2; ++part) {
          div[part] += (plus.ebar[part][i]-minus.ebar[part][i])/(2*h);
          for (int j = 0; j < 3; ++j)
            da[part][i][j] = (plus.a[part][j]-minus.a[part][j])/(2*h);
        }
      }
      for (int part = 0; part < 2; ++part) {
        const double residual = div[part]+real_model.mu*real_model.mu*point.phibar[part];
        printf("Boosted table Gauss component %d point %zu: %.6e\n", part+1, n, residual);
        check(fabs(residual) < 5e-4, "tabulated boosted Gauss constraint");
        for (int i = 0; i < 3; ++i) {
          const int j = (i+1)%3, k = (i+2)%3;
          near(da[part][j][k]-da[part][k][j], point.bbar[part][i], 2e-5,
               "tabulated boosted magnetic curl");
        }
      }
    }
    /* A proper 90-degree rotation around y carries every vector component,
     * the star axis and the velocity together. */
    PSStarParameters rotated = real_model;
    rotated.axis[0] = real_model.axis[2]; rotated.axis[2] = -real_model.axis[0];
    const double rotated_v[3] = {velocity[2], velocity[1], -velocity[0]};
    const double rotated_x[3] = {positions[0][2], positions[0][1], -positions[0][0]};
    PSBoostPoint original, turned;
    check(ps_evaluate_boosted(&actual, &real_model, velocity, positions[0], &original) == 0,
          "evaluate original rotated-star reference");
    check(ps_evaluate_boosted(&actual, &rotated, rotated_v, rotated_x, &turned) == 0,
          "evaluate rotated boosted star");
    for (int part = 0; part < 2; ++part) {
      near(turned.phibar[part], original.phibar[part], 1e-11, "rotated scalar density");
      for (int i = 0; i < 3; ++i) {
        const int from = i == 0 ? 2 : i == 2 ? 0 : 1;
        const int sign = i == 2 ? -1 : 1;
        near(turned.a[part][i], sign*original.a[part][from], 1e-11, "rotated boosted potential");
        near(turned.ebar[part][i], sign*original.ebar[part][from], 1e-11, "rotated boosted electric field");
        near(turned.bbar[part][i], sign*original.bbar[part][from], 1e-11, "rotated boosted magnetic field");
      }
    }
    ps_free(&actual);
    puts("Boosted tabulated-star checks passed.");
  }
  return 0;
}
