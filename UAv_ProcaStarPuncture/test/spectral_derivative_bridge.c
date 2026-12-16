/* Test-only bridge to the actual TwoPunctures spectral derivative routine.
 * This is compiled into a temporary shared library by
 * spectral_axis_diagnostic.py, not linked into the Cactus executable. */
#include <stdlib.h>
#include "cctk.h"
#include "TwoPunctures.h"

void CCTK_Error(int line,const char *file,const char *thorn,const char *message) {
  (void)line; (void)file; (void)thorn; (void)message;
  abort();
}

__attribute__((visibility("default")))
void spectral_test_derivatives(int n1,int n2,int n3,double *values,double *out) {
  const int n=n1*n2*n3;
  derivs v;
  v.d0=values;
  v.d1=out;     v.d2=out+n;   v.d3=out+2*n;
  v.d11=out+3*n;v.d12=out+4*n;v.d13=out+5*n;
  v.d22=out+6*n;v.d23=out+7*n;v.d33=out+8*n;
  Derivatives_AB3(1,n1,n2,n3,v);
}
