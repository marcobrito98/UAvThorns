#include "../src/star_data.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void check(int ok, const char *what) {
  if (!ok) { fprintf(stderr, "FAIL: %s\n", what); exit(1); }
}

int main(int argc, char **argv) {
  if (argc != 2) { fprintf(stderr, "Usage: %s star.dat\n", argv[0]); return 2; }
  PSStarTable t = {0}; char error[256];
  check(ps_load(&t, argv[1], error, sizeof(error)) == 0, error);
  PSStarParameters p = {{0,0,0}, {0,0,1}, 1, 1, 0.82, 1};
  const double points[][3] = {{0.5,0.3,1.1},{1.4,0.7,2.1},{2.5,-1.2,-1.7},{5.1,2.3,3.8}};
  for (int mass_case = 0; mass_case < 2; ++mass_case) {
  p.mu = mass_case ? 1.5702 : 1;
  {
    const double origin[3] = {0,0,0};
    PSStarPoint center;
    check(ps_evaluate(&t, &p, origin, &center) == 0, "evaluate center");
    for (int direction = 0; direction < 3; ++direction) {
      double near[3] = {0,0,0}; PSStarPoint close;
      near[direction] = 1e-5;
      ps_evaluate(&t, &p, near, &close);
      for (int component = 0; component < 3; ++component) {
        check(isfinite(center.a[component]) && isfinite(center.ebar[component]), "finite star center");
        check(fabs(center.a[component]-close.a[component]) < 3e-3, "continuous potential at center");
        check(fabs(center.ebar[component]-close.ebar[component]) < 3e-3, "continuous electric field at center");
      }
    }
  }
  for (size_t j = 0; j < sizeof(points)/sizeof(*points); ++j) {
    PSStarPoint v, plus, minus;
    check(ps_evaluate(&t, &p, points[j], &v) == 0, "evaluate");
    double div = 0, h = 1e-4, da[3][3] = {{0}};
    for (int i = 0; i < 3; ++i) {
      double x[3] = {points[j][0],points[j][1],points[j][2]};
      x[i] += h; ps_evaluate(&t, &p, x, &plus);
      x[i] -= 2*h; ps_evaluate(&t, &p, x, &minus);
      div += (plus.ebar[i]-minus.ebar[i])/(2*h);
      for (int k = 0; k < 3; ++k) da[i][k] = (plus.a[k]-minus.a[k])/(2*h);
    }
    const double charge = p.mu*p.mu*v.phibar;
    printf("Gauss mu=%g at (%g,%g,%g): divE=% .6e, -mu^2 phi=% .6e, residual=% .3e\n",
           p.mu, points[j][0], points[j][1], points[j][2], div, -charge, div+charge);
    check(fabs(div+charge) < 1e-4*(1+fabs(div)+fabs(charge)), "Gauss constraint");
    const double curl2 = pow(da[1][2]-da[2][1],2) + pow(da[2][0]-da[0][2],2) +
                         pow(da[0][1]-da[1][0],2);
    check(fabs(curl2-v.curl_a2) < 2e-6*(1+curl2), "magnetic field from spatial potential");
    double s, d, sp, sm, ignored;
    ps_matter_terms(&v, p.mu, 1.7, &s, &d);
    ps_matter_terms(&v, p.mu, 1.7+h, &sp, &ignored);
    ps_matter_terms(&v, p.mu, 1.7-h, &sm, &ignored);
    check(fabs(d-(sp-sm)/(2*h)) < 1e-8*(1+fabs(d)), "Hamiltonian source Jacobian");

    /* A 90 degree rotation around y carries the original z axis to x. */
    PSStarParameters rotated = p;
    rotated.axis[0] = 1; rotated.axis[2] = 0;
    const double xrot[3] = {points[j][2], points[j][1], -points[j][0]};
    PSStarPoint w;
    ps_evaluate(&t, &rotated, xrot, &w);
    check(fabs(w.phibar-v.phibar) < 1e-12 && fabs(w.curl_a2-v.curl_a2) < 1e-12,
          "rotated scalars");
    check(fabs(w.a[0]-v.a[2]) < 1e-12 && fabs(w.a[1]-v.a[1]) < 1e-12 &&
          fabs(w.a[2]+v.a[0]) < 1e-12, "rotated spatial potential");
    check(fabs(w.ebar[0]-v.ebar[2]) < 1e-12 && fabs(w.ebar[1]-v.ebar[1]) < 1e-12 &&
          fabs(w.ebar[2]+v.ebar[0]) < 1e-12, "rotated electric field");
  }
  }
  ps_free(&t);
  puts("Star-data checks passed.");
  return 0;
}
