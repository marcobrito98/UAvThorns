#include "../src/manufactured_constraints.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
  const double points[][3]={{-2,0,0},{2,0,0},{-1.3,.2,-.1},{.2,-.1,.15},
                            {-.7,.45,-.35},{1.4,-.8,.6}};
  double max_error=0;
  for (int curved=0;curved<=1;curved++) for (size_t n=0;n<sizeof(points)/sizeof(*points);n++) {
    PSCurvedFreeData data; PSCurvedUnknowns exact; double forcing[4],residual[4];
    if (ps_manufactured_background(points[n],curved,1,1,&data) ||
        ps_manufactured_exact(points[n],curved,&exact,forcing) ||
        ps_curved_residual(&data,&exact,residual)) {
      fputs("Cannot evaluate manufactured constraints.\n",stderr); return 1;
    }
    for (int i=0;i<4;i++) {
      const double error=fabs(residual[i]-forcing[i]);
      max_error=fmax(max_error,error);
      if (!isfinite(error) || error>1e-12*(1+fabs(forcing[i]))) {
        fprintf(stderr,"Manufactured %s point %zu component %d: %.17g != %.17g\n",
                curved ? "curved" : "flat",n,i,residual[i],forcing[i]); return 1;
      }
    }
  }
  printf("Manufactured flat/curved equation checks passed (max error %.3e).\n",max_error);
  return 0;
}
