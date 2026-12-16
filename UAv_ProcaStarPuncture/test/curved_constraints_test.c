#include "../src/curved_constraints.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void check(int ok, const char *what) {
  if (!ok) { fprintf(stderr, "FAIL: %s\n", what); exit(1); }
}
static void close_to(double value, double expected, double tolerance, const char *what) {
  if (!isfinite(value) || fabs(value-expected)>tolerance*(1+fabs(expected))) {
    fprintf(stderr, "FAIL: %s: %.15g != %.15g\n", what, value, expected); exit(1);
  }
}

static void geometry_at(const double x[3], double a, PSCurvedGeometry *out) {
  double g[3][3]={{0}}, dg[3][3][3]={{{0}}}, ddg[3][3][3][3]={{{{0}}}};
  const double r2=x[0]*x[0]+x[1]*x[1]+x[2]*x[2], factor=exp(2*a*r2);
  for (int i=0;i<3;i++) {
    g[i][i]=factor;
    for (int k=0;k<3;k++) {
      dg[k][i][i]=4*a*x[k]*factor;
      for (int l=0;l<3;l++)
        ddg[l][k][i][i]=(4*a*(l==k)+16*a*a*x[l]*x[k])*factor;
    }
  }
  check(ps_curved_geometry(g,dg,ddg,out)==0, "construct geometry");
}

static void polynomial_vector(const double x[3], double w[3], double dw[3][3], double ddw[3][3][3]) {
  const double c[3]={0.7,-0.4,0.2};
  for (int i=0;i<3;i++) {
    w[i]=c[i]*x[i]*x[i]; dw[i][i]=2*c[i]*x[i]; ddw[i][i][i]=2*c[i];
  }
}

int main(void) {
  const double x[3]={0.3,-0.5,0.8}, a=0.07, r2=0.98;
  PSCurvedGeometry g; geometry_at(x,a,&g);
  close_to(g.scalar_curvature, exp(-2*a*r2)*(-24*a-8*a*a*r2), 1e-12, "scalar curvature");
  double grad[3], hess[3][3]={{0}};
  const double coefficient=0.17;
  for (int i=0;i<3;i++) { grad[i]=2*coefficient*x[i]; hess[i][i]=2*coefficient; }
  close_to(ps_curved_laplacian(&g,grad,hess),
           exp(-2*a*r2)*(6*coefficient+4*a*coefficient*r2), 1e-12, "curved Laplacian");

  double w[3], dw[3][3]={{0}}, ddw[3][3][3]={{{0}}}, lw[3][3], div[3];
  for (int i=0;i<3;i++) { w[i]=x[i]; dw[i][i]=1; }
  ps_curved_longitudinal(&g,w,dw,ddw,lw,div);
  for (int i=0;i<3;i++) {
    close_to(div[i],0,1e-12,"conformal Killing divergence");
    for (int j=0;j<3;j++) close_to(lw[i][j],0,1e-12,"conformal Killing tensor");
  }

  /* A non-Killing vector checks the curved divergence against independent
   * finite differences of the longitudinal tensor. */
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) dw[i][j]=0;
  polynomial_vector(x,w,dw,ddw);
  ps_curved_longitudinal(&g,w,dw,ddw,lw,div);
  double finite_difference[3]={0};
  const double h=1e-5;
  for (int j=0;j<3;j++) {
    double plus[3]={x[0],x[1],x[2]}, minus[3]={x[0],x[1],x[2]}; plus[j]+=h; minus[j]-=h;
    PSCurvedGeometry gp,gm; geometry_at(plus,a,&gp); geometry_at(minus,a,&gm);
    double wp[3],wm[3],dwp[3][3]={{0}},dwm[3][3]={{0}},ddp[3][3][3]={{{0}}},ddm[3][3][3]={{{0}}};
    double lp[3][3],lm[3][3],unused[3];
    polynomial_vector(plus,wp,dwp,ddp); polynomial_vector(minus,wm,dwm,ddm);
    ps_curved_longitudinal(&gp,wp,dwp,ddp,lp,unused);
    ps_curved_longitudinal(&gm,wm,dwm,ddm,lm,unused);
    for (int i=0;i<3;i++) finite_difference[i]+=(lp[i][j]-lm[i][j])/(2*h);
  }
  for (int i=0;i<3;i++) {
    for (int j=0;j<3;j++) for (int k=0;k<3;k++)
      finite_difference[i]+=g.connection[i][j][k]*lw[k][j]+g.connection[j][j][k]*lw[i][k];
    close_to(div[i],finite_difference[i],1e-9,"curved longitudinal divergence");
  }
  geometry_at(x,0,&g);
  ps_curved_longitudinal(&g,w,dw,ddw,lw,div);
  const double expected[3]={8*0.7/3,-8*0.4/3,8*0.2/3};
  for (int i=0;i<3;i++) close_to(div[i],expected[i],1e-12,"flat vector Laplacian");

  PSBoostPoint p={0};
  for (int part=0;part<2;part++) for (int i=0;i<3;i++) {
    p.a[part][i]=0.13*(1+i+part); p.ebar[part][i]=0.07*(1+2*i-part);
    p.bbar[part][i]=0.04*(2-i+part);
  }
  p.phibar[0]=0.09; p.phibar[1]=-0.12;
  double s,deriv,mom[3],sf,df,mf[3];
  check(ps_curved_matter_terms(&g,&p,1.3,1.7,&s,&deriv,mom)==0,"curved matter source");
  ps_boost_matter_terms(&p,1.3,1.7,&sf,&df,mf);
  close_to(s,sf,1e-12,"flat matter source"); close_to(deriv,df,1e-12,"flat matter derivative");
  for (int i=0;i<3;i++) close_to(mom[i],mf[i],1e-12,"flat matter momentum");
  geometry_at(x,a,&g);
  double sp,sm,ignored,unused[3];
  ps_curved_matter_terms(&g,&p,1.3,1.7,&s,&deriv,mom);
  ps_curved_matter_terms(&g,&p,1.3,1.7+h,&sp,&ignored,unused);
  ps_curved_matter_terms(&g,&p,1.3,1.7-h,&sm,&ignored,unused);
  close_to(deriv,(sp-sm)/(2*h),1e-9,"curved matter source derivative");

  /* A constant off-diagonal metric checks index raising independently of
   * the diagonal conformal test metric. */
  const double offdiag[3][3]={{1.4,0.2,0.1},{0.2,1.2,-0.15},{0.1,-0.15,0.9}};
  const double zeros1[3][3][3]={{{0}}}, zeros2[3][3][3][3]={{{{0}}}};
  check(ps_curved_geometry(offdiag,zeros1,zeros2,&g)==0,"off-diagonal metric");
  close_to(g.scalar_curvature,0,1e-12,"constant metric curvature");
  ps_curved_longitudinal(&g,w,dw,ddw,lw,div);
  const double c[3]={0.7,-0.4,0.2};
  for (int i=0;i<3;i++) {
    double expected_div=2*c[i]*g.inverse[i][i];
    for (int j=0;j<3;j++) expected_div+=2.0/3*g.inverse[i][j]*c[j];
    close_to(div[i],expected_div,1e-12,"off-diagonal vector Laplacian");
  }
  check(ps_curved_matter_terms(&g,&p,1.3,1.7,&s,&deriv,mom)==0,"off-diagonal matter");
  double physical_j_cov[3]={0};
  const double psi=1.7, psi4=pow(psi,4), physical_root=pow(psi,6)*g.sqrt_det;
  for (int part=0;part<2;part++) for (int i=0;i<3;i++) {
    const int j=(i+1)%3,k=(i+2)%3;
    const double ej=p.ebar[part][j]/physical_root, ek=p.ebar[part][k]/physical_root;
    const double bj=p.bbar[part][j]/physical_root, bk=p.bbar[part][k]/physical_root;
    const double phi=p.phibar[part]/physical_root;
    physical_j_cov[i]+=physical_root*(ej*bk-ek*bj)+1.3*1.3*phi*p.a[part][i];
  }
  for (int i=0;i<3;i++) {
    double expected_momentum=0;
    for (int j=0;j<3;j++) expected_momentum+=2*pow(psi,10)*g.inverse[i][j]/psi4*physical_j_cov[j];
    close_to(mom[i],expected_momentum,1e-12,"physical stress-energy momentum scaling");
  }

  PSCurvedFreeData data={0}; geometry_at(x,a,&data.geo); data.matter=p; data.mu=1.3;
  data.mean_curvature=0.2;
  for (int i=0;i<3;i++) {
    data.grad_k[i]=0.05*(i-1); data.div_seed_a[i]=0.02*(i+1);
    data.seed_a[i][i]=(i==0 ? 0.1 : i==1 ? -0.1 : 0);
  }
  PSCurvedUnknowns u={0}, du={0}, up={0}, um={0}; u.psi=1.4; du.psi=0.12;
  for (int i=0;i<3;i++) {
    u.grad_psi[i]=0.04*(i+1); du.grad_psi[i]=0.03*(i-1);
    u.w[i]=0.1*(i+1); du.w[i]=0.04*(i+1);
    for (int j=0;j<3;j++) {
      u.hess_psi[i][j]=0.02*(i+j+1); du.hess_psi[i][j]=0.01*(i+j-1);
      u.dw[i][j]=0.02*(i-j); du.dw[i][j]=0.01*(i+j+1);
      for (int k=0;k<3;k++) {
        u.ddw[i][j][k]=0.01*(i+j+k+1); du.ddw[i][j][k]=0.002*(i+j-k);
      }
    }
  }
  up=u; um=u; up.psi+=h*du.psi; um.psi-=h*du.psi;
  for (int i=0;i<3;i++) {
    up.grad_psi[i]+=h*du.grad_psi[i]; um.grad_psi[i]-=h*du.grad_psi[i];
    up.w[i]+=h*du.w[i]; um.w[i]-=h*du.w[i];
    for (int j=0;j<3;j++) {
      up.hess_psi[i][j]+=h*du.hess_psi[i][j]; um.hess_psi[i][j]-=h*du.hess_psi[i][j];
      up.dw[i][j]+=h*du.dw[i][j]; um.dw[i][j]-=h*du.dw[i][j];
      for (int k=0;k<3;k++) { up.ddw[i][j][k]+=h*du.ddw[i][j][k]; um.ddw[i][j][k]-=h*du.ddw[i][j][k]; }
    }
  }
  double rp[4],rm[4],jac[4];
  check(ps_curved_residual(&data,&up,rp)==0 && ps_curved_residual(&data,&um,rm)==0,"curved residual");
  check(ps_curved_jacobian_action(&data,&u,&du,jac)==0,"curved Jacobian action");
  for (int i=0;i<4;i++) close_to(jac[i],(rp[i]-rm[i])/(2*h),1e-9,"curved coupled Jacobian");
  double uncached_residual[4], cached_residual[4], cached_jacobian[4];
  check(ps_curved_residual(&data,&u,uncached_residual)==0,"uncached residual");
  ps_curved_prepare_vector_operator(&data);
  check(ps_curved_residual(&data,&u,cached_residual)==0 &&
        ps_curved_jacobian_action(&data,&u,&du,cached_jacobian)==0,"cached curved operator");
  for (int i=0;i<4;i++) {
    close_to(cached_residual[i],uncached_residual[i],1e-12,"cached residual matches direct operator");
    close_to(cached_jacobian[i],jac[i],1e-12,"cached Jacobian matches direct operator");
  }
  data.vector_operator_ready=0;
  /* A harmonic puncture Hessian can be enormous near the hole. Its flat
   * Laplacian must cancel analytically, without losing the regular terms. */
  geometry_at(x,0,&data.geo);
  PSCurvedUnknowns singular=u; double regular_residual[4], singular_residual[4];
  singular.puncture_gradient[0]=1e14;
  singular.puncture_hessian[0][0]=2e16;
  singular.puncture_hessian[1][1]=-1e16;
  singular.puncture_hessian[2][2]=-1e16;
  check(ps_curved_residual(&data,&u,regular_residual)==0 &&
        ps_curved_residual(&data,&singular,singular_residual)==0,"puncture residual");
  for (int i=0;i<4;i++) close_to(singular_residual[i],regular_residual[i],1e-14,"analytic flat puncture cancellation");
  puts("Curved constraint-kernel checks passed.");
  return 0;
}
