#include "curved_constraints.h"
#include <math.h>
#include <string.h>

int ps_curved_geometry(const double g[3][3], const double dg[3][3][3],
                       const double ddg[3][3][3][3], PSCurvedGeometry *o) {
  if (!g || !dg || !ddg || !o) return -1;
  memset(o, 0, sizeof(*o));
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    if (!isfinite(g[i][j]) || fabs(g[i][j]-g[j][i]) > 1e-12*(1+fabs(g[i][j]))) return -1;
    o->g[i][j]=g[i][j];
    for (int a=0;a<3;a++) {
      if (!isfinite(dg[a][i][j])) return -1;
      for (int b=0;b<3;b++) if (!isfinite(ddg[a][b][i][j])) return -1;
    }
  }
  const double xx=g[0][0], xy=g[0][1], xz=g[0][2], yy=g[1][1], yz=g[1][2], zz=g[2][2];
  const double det=xx*yy*zz+2*xy*xz*yz-xx*yz*yz-yy*xz*xz-zz*xy*xy;
  if (!(xx>0 && xx*yy-xy*xy>0 && det>0) || !isfinite(det)) return -1;
  o->sqrt_det=sqrt(det);
  o->inverse[0][0]=(yy*zz-yz*yz)/det; o->inverse[0][1]=o->inverse[1][0]=(xz*yz-xy*zz)/det;
  o->inverse[0][2]=o->inverse[2][0]=(xy*yz-xz*yy)/det; o->inverse[1][1]=(xx*zz-xz*xz)/det;
  o->inverse[1][2]=o->inverse[2][1]=(xy*xz-xx*yz)/det; o->inverse[2][2]=(xx*yy-xy*xy)/det;
  for (int a=0;a<3;a++) for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    for (int m=0;m<3;m++) for (int n=0;n<3;n++)
      o->dinverse[a][i][j]-=o->inverse[i][m]*o->inverse[j][n]*dg[a][m][n];
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) for (int k=0;k<3;k++) for (int l=0;l<3;l++) {
    const double c=dg[j][k][l]+dg[k][j][l]-dg[l][j][k];
    o->connection[i][j][k]+=0.5*o->inverse[i][l]*c;
    for (int a=0;a<3;a++)
      o->dconnection[a][i][j][k]+=0.5*(o->dinverse[a][i][l]*c + o->inverse[i][l]*
        (ddg[a][j][k][l]+ddg[a][k][j][l]-ddg[a][l][j][k]));
  }
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    double ricci=0;
    for (int k=0;k<3;k++) {
      ricci+=o->dconnection[k][k][i][j]-o->dconnection[j][k][i][k];
      for (int l=0;l<3;l++)
        ricci+=o->connection[k][k][l]*o->connection[l][i][j]
              -o->connection[k][j][l]*o->connection[l][i][k];
    }
    o->scalar_curvature+=o->inverse[i][j]*ricci;
  }
  return isfinite(o->scalar_curvature) ? 0 : -1;
}

double ps_curved_laplacian(const PSCurvedGeometry *g, const double gradient[3],
                           const double hessian[3][3]) {
  double result=0;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    double term=hessian[i][j];
    for (int k=0;k<3;k++) term-=g->connection[k][i][j]*gradient[k];
    result+=g->inverse[i][j]*term;
  }
  return result;
}

void ps_curved_longitudinal(const PSCurvedGeometry *g, const double w[3],
                            const double dw[3][3], const double ddw[3][3][3],
                            double lw[3][3], double divergence[3]) {
  /* dw[a][i] = partial_a W^i. */
  double cov[3][3], dcov[3][3][3], div=0, ddiv[3]={0}, dlw[3][3][3]={{{0}}};
  for (int k=0;k<3;k++) for (int i=0;i<3;i++) {
    cov[k][i]=dw[k][i];
    for (int a=0;a<3;a++) dcov[a][k][i]=ddw[a][k][i];
    for (int l=0;l<3;l++) {
      cov[k][i]+=g->connection[i][k][l]*w[l];
      for (int a=0;a<3;a++) dcov[a][k][i]+=g->dconnection[a][i][k][l]*w[l]
                                                  +g->connection[i][k][l]*dw[a][l];
    }
  }
  for (int k=0;k<3;k++) {
    div+=cov[k][k];
    for (int a=0;a<3;a++) ddiv[a]+=dcov[a][k][k];
  }
  memset(lw,0,9*sizeof(double));
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    lw[i][j]=-2.0/3*g->inverse[i][j]*div;
    for (int a=0;a<3;a++) dlw[a][i][j]=-2.0/3*(g->dinverse[a][i][j]*div+g->inverse[i][j]*ddiv[a]);
    for (int k=0;k<3;k++) {
      lw[i][j]+=g->inverse[i][k]*cov[k][j]+g->inverse[j][k]*cov[k][i];
      for (int a=0;a<3;a++)
        dlw[a][i][j]+=g->dinverse[a][i][k]*cov[k][j]+g->inverse[i][k]*dcov[a][k][j]
                       +g->dinverse[a][j][k]*cov[k][i]+g->inverse[j][k]*dcov[a][k][i];
    }
  }
  for (int i=0;i<3;i++) {
    divergence[i]=0;
    for (int j=0;j<3;j++) {
      divergence[i]+=dlw[j][i][j];
      for (int k=0;k<3;k++) divergence[i]+=g->connection[i][j][k]*lw[k][j]
                                             +g->connection[j][j][k]*lw[i][k];
    }
  }
}

void ps_curved_prepare_vector_operator(PSCurvedFreeData *d) {
  double w[3]={0}, dw[3][3]={{0}}, ddw[3][3][3]={{{0}}}, lw[3][3], div[3];
  for (int component=0;component<3;component++) {
    w[component]=1;
    ps_curved_longitudinal(&d->geo,w,dw,ddw,lw,div);
    for (int i=0;i<3;i++) d->vector_zero[i][component]=div[i];
    w[component]=0;
    for (int derivative=0;derivative<3;derivative++) {
      dw[derivative][component]=1;
      ps_curved_longitudinal(&d->geo,w,dw,ddw,lw,div);
      for (int i=0;i<3;i++) d->vector_first[i][derivative][component]=div[i];
      dw[derivative][component]=0;
    }
  }
  d->vector_operator_ready=1;
}

static void cached_longitudinal(const PSCurvedFreeData *d, const PSCurvedUnknowns *u,
                                double lw[3][3],double divergence[3]) {
  if (!d->vector_operator_ready) {
    ps_curved_longitudinal(&d->geo,u->w,u->dw,u->ddw,lw,divergence);
    return;
  }
  const PSCurvedGeometry *g=&d->geo;
  double cov[3][3], trace=0;
  for (int k=0;k<3;k++) for (int i=0;i<3;i++) {
    cov[k][i]=u->dw[k][i];
    for (int l=0;l<3;l++) cov[k][i]+=g->connection[i][k][l]*u->w[l];
  }
  for (int k=0;k<3;k++) trace+=cov[k][k];
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    lw[i][j]=-2.0/3*g->inverse[i][j]*trace;
    for (int k=0;k<3;k++) lw[i][j]+=g->inverse[i][k]*cov[k][j]+g->inverse[j][k]*cov[k][i];
  }
  for (int i=0;i<3;i++) {
    divergence[i]=0;
    for (int j=0;j<3;j++) {
      divergence[i]+=d->vector_zero[i][j]*u->w[j];
      for (int k=0;k<3;k++)
        divergence[i]+=d->vector_first[i][j][k]*u->dw[j][k]
                      +g->inverse[j][k]*u->ddw[j][k][i]
                      +g->inverse[i][j]*u->ddw[j][k][k]/3;
    }
  }
}

int ps_curved_matter_terms(const PSCurvedGeometry *g, const PSBoostPoint *p,
                           double mu, double psi, double *source, double *derivative,
                           double momentum_source[3]) {
  if (!g || !p || !source || !derivative || !momentum_source ||
      !(g->sqrt_det>0) || !(mu>0) || !(psi>0) || !isfinite(psi)) return -1;
  double a2=0, fields2=0, phi2=0, covmomentum[3]={0};
  const double invdet=1/(g->sqrt_det*g->sqrt_det);
  for (int part=0;part<2;part++) {
    phi2+=p->phibar[part]*p->phibar[part]*invdet;
    for (int i=0;i<3;i++) {
      int j=(i+1)%3,k=(i+2)%3;
      covmomentum[i]+=p->ebar[part][j]*p->bbar[part][k]-p->ebar[part][k]*p->bbar[part][j]
                       +mu*mu*p->phibar[part]*p->a[part][i];
      for (int j2=0;j2<3;j2++) {
        a2+=g->inverse[i][j2]*p->a[part][i]*p->a[part][j2];
        fields2+=g->g[i][j2]*(p->ebar[part][i]*p->ebar[part][j2]
                              +p->bbar[part][i]*p->bbar[part][j2])*invdet;
      }
    }
  }
  const double p2=psi*psi, p3=p2*psi, p4=p2*p2, p7=p4*p3, p8=p4*p4;
  *source=0.25*(fields2/p3+mu*mu*phi2/p7+mu*mu*a2*psi);
  *derivative=0.25*(-3*fields2/p4-7*mu*mu*phi2/p8+mu*mu*a2);
  for (int i=0;i<3;i++) {
    momentum_source[i]=0;
    for (int j=0;j<3;j++) momentum_source[i]+=2*g->inverse[i][j]*covmomentum[j]/g->sqrt_det;
  }
  return isfinite(*source) && isfinite(*derivative) && isfinite(momentum_source[0]) &&
         isfinite(momentum_source[1]) && isfinite(momentum_source[2]) ? 0 : -1;
}

/* Contraction of two contravariant tensors with the conformal metric. */
static double tensor_contract(const PSCurvedGeometry *g, const double a[3][3],
                              const double b[3][3]) {
  double result=0;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    for (int k=0;k<3;k++) for (int l=0;l<3;l++)
      result+=g->g[i][k]*g->g[j][l]*a[i][j]*b[k][l];
  return result;
}

int ps_curved_residual(const PSCurvedFreeData *d, const PSCurvedUnknowns *u,
                        double result[4]) {
  if (!d || !u || !result || !(u->psi>0) || !isfinite(u->psi)) return -1;
  double lw[3][3], vector_operator[3], total_a[3][3], source, derivative, momentum[3];
  cached_longitudinal(d,u,lw,vector_operator);
  if (ps_curved_matter_terms(&d->geo,&d->matter,d->mu,u->psi,&source,&derivative,momentum)) return -1;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) total_a[i][j]=d->seed_a[i][j]+lw[i][j];
  const double psi2=u->psi*u->psi, psi4=psi2*psi2, psi5=psi4*u->psi, psi7=psi5*psi2;
  const double a2=tensor_contract(&d->geo,total_a,total_a);
  /* Delta_flat(m/2r)=0 analytically. Contracting the singular Hessian
   * directly with g^{-1} loses precision near the puncture. */
  double puncture_laplacian=0;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    puncture_laplacian+=(d->geo.inverse[i][j]-(i==j ? 1 : 0))*u->puncture_hessian[i][j];
    for (int k=0;k<3;k++) puncture_laplacian-=d->geo.inverse[i][j]*d->geo.connection[k][i][j]
                                                    *u->puncture_gradient[k];
  }
  result[0]=ps_curved_laplacian(&d->geo,u->grad_psi,u->hess_psi)
            +puncture_laplacian
            -d->geo.scalar_curvature*u->psi/8+a2/(8*psi7)
            -d->mean_curvature*d->mean_curvature*psi5/12+source;
  for (int i=0;i<3;i++) {
    double gradk=0;
    for (int j=0;j<3;j++) gradk+=d->geo.inverse[i][j]*d->grad_k[j];
    result[i+1]=d->div_seed_a[i]+vector_operator[i]-2.0/3*psi5*u->psi*gradk-momentum[i];
  }
  for (int i=0;i<4;i++) if (!isfinite(result[i])) return -1;
  return 0;
}

int ps_curved_jacobian_action(const PSCurvedFreeData *d, const PSCurvedUnknowns *u,
                               const PSCurvedUnknowns *du, double result[4]) {
  if (!d || !u || !du || !result || !(u->psi>0) || !isfinite(u->psi)) return -1;
  double lw[3][3], dlw[3][3], ignored[3], vector_operator[3], total_a[3][3];
  double source, derivative, momentum[3];
  cached_longitudinal(d,u,lw,ignored);
  cached_longitudinal(d,du,dlw,vector_operator);
  if (ps_curved_matter_terms(&d->geo,&d->matter,d->mu,u->psi,&source,&derivative,momentum)) return -1;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) total_a[i][j]=d->seed_a[i][j]+lw[i][j];
  const double psi2=u->psi*u->psi, psi4=psi2*psi2, psi5=psi4*u->psi, psi7=psi5*psi2, psi8=psi7*u->psi;
  const double a2=tensor_contract(&d->geo,total_a,total_a), cross=tensor_contract(&d->geo,total_a,dlw);
  result[0]=ps_curved_laplacian(&d->geo,du->grad_psi,du->hess_psi)
            +(-d->geo.scalar_curvature/8-7*a2/(8*psi8)
              -5*d->mean_curvature*d->mean_curvature*psi4/12+derivative)*du->psi
            +cross/(4*psi7);
  for (int i=0;i<3;i++) {
    double gradk=0;
    for (int j=0;j<3;j++) gradk+=d->geo.inverse[i][j]*d->grad_k[j];
    result[i+1]=vector_operator[i]-4*psi5*du->psi*gradk;
  }
  for (int i=0;i<4;i++) if (!isfinite(result[i])) return -1;
  return 0;
}
