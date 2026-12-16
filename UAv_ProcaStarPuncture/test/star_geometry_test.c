#include "../src/star_data.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void check(int ok, const char *message) {
  if (!ok) { fprintf(stderr, "FAIL: %s\n", message); exit(1); }
}
static void close_to(double value, double expected, const char *message) {
  if (!isfinite(value) || fabs(value-expected) > 2e-12*(1+fabs(expected))) {
    fprintf(stderr, "FAIL: %s: %.17g != %.17g\n", message, value, expected);
    exit(1);
  }
}

int main(int argc, char **argv) {
  PSStarTable table = {5, 5, 0.25, 0, NULL};
  table.dt = acos(-1.0)/8;
  table.values = calloc(table.nr*table.nt*6, sizeof(*table.values));
  check(table.values != NULL, "allocate table");
  for (size_t i = 0; i < table.nr*table.nt; ++i) {
    table.values[6*i] = 0.13; table.values[6*i+1] = 0.24; table.values[6*i+2] = -0.2;
  }
  PSStarParameters model = {{0,0,0}, {0,0,1}, 1, 1, 0.82, 1};
  const double position[3] = {1,0,1};
  PSStarPoint point; PSStarGeometry g;
  check(ps_evaluate_star_geometry(&table, &model, position, &point, &g) == 0, "evaluate geometry");
  const double mer = exp(0.26), az = exp(0.48);
  close_to(g.metric[0][0], mer, "radial metric");
  close_to(g.metric[1][1], az, "azimuthal metric");
  close_to(g.metric[2][2], mer, "axial metric");
  close_to(g.sqrt_gamma, exp(2*0.13+0.24), "metric determinant");
  close_to(g.stationary_lapse, exp(-0.2), "stationary lapse");
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
    double product = 0;
    for (int k = 0; k < 3; ++k) product += g.metric[i][k]*g.inverse_metric[k][j];
    close_to(product, i == j ? 1 : 0, "inverse metric");
  }
  /* Proper rotation (x,y,z)->(z,y,-x) must rotate the whole tensor. */
  PSStarParameters rotated = model; rotated.axis[0] = 1; rotated.axis[2] = 0;
  const double rotated_position[3] = {1,0,-1};
  PSStarPoint point2; PSStarGeometry gr;
  check(ps_evaluate_star_geometry(&table, &rotated, rotated_position, &point2, &gr) == 0,
        "evaluate rotated geometry");
  const int index[3] = {2,1,0}, sign[3] = {1,1,-1};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    close_to(gr.metric[i][j], sign[i]*sign[j]*g.metric[index[i]][index[j]], "rotated metric");

  /* A regular center is isotropic; verify its finite limit. */
  for (size_t i = 0; i < table.nr*table.nt; ++i) table.values[6*i+1] = 0.13;
  const double origin[3] = {0,0,0};
  check(ps_evaluate_star_geometry(&table, &model, origin, &point, &g) == 0, "regular center");
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    close_to(g.metric[i][j], i == j ? mer : 0, "isotropic center");
  model.axis[2] = 2;
  check(ps_evaluate_star_geometry(&table, &model, position, &point, &g) != 0, "reject invalid axis");
  ps_free(&table);
  if (argc > 1) {
    char error[256]; PSStarTable actual = {0};
    check(ps_load(&actual, argv[1], error, sizeof(error)) == 0, error);
    PSStarParameters real = {{0,0,0}, {0,0,1}, 1, 1.5702, 0.82, 1};
    const double locations[][3] = {{0.5,0.3,1.1},{1.4,0.7,2.1},{2.5,-1.2,-1.7}};
    for (size_t n = 0; n < sizeof(locations)/sizeof(*locations); ++n) {
      const double *x = locations[n];
      check(ps_evaluate_star_geometry(&actual, &real, x, &point, &g) == 0, "evaluate tabulated geometry");
      /* Independent Cartesian form used by the existing isolated-star reader. */
      const double rho2 = x[0]*x[0]+x[1]*x[1];
      const double m = exp(2*point.f1), a = exp(2*point.f2), difference = a-m;
      close_to(g.metric[0][0], m+difference*x[1]*x[1]/rho2, "tabulated gxx");
      close_to(g.metric[0][1], -difference*x[0]*x[1]/rho2, "tabulated gxy");
      close_to(g.metric[1][1], m+difference*x[0]*x[0]/rho2, "tabulated gyy");
      close_to(g.metric[2][2], m, "tabulated gzz");
      close_to(g.sqrt_gamma, exp(2*point.f1+point.f2), "tabulated determinant");
    }
    ps_free(&actual);
    puts("Tabulated-star geometry checks passed.");
  }
  puts("Isolated-star geometry checks passed.");
  return 0;
}
