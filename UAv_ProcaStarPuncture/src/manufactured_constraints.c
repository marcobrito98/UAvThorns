#include "manufactured_constraints.h"
#include <math.h>
#include <string.h>

/* Independent analytic reference: q_ij = exp(2 f) delta_ij, psi = 1+u,
 * W^i = p^i G.  Both f and the unknowns are smooth Cartesian Gaussians. */
static const double center_u[3]={-1.3,0.2,-0.1};
static const double center_w[3]={-1.5,0.3,-0.2};
static const double center_f[3]={0.2,-0.1,0.15};
static const double vector_p[3]={0.025,-0.03,0.02};

static void gaussian(const double x[3],const double center[3],double width,double amplitude,
                     double *value,double gradient[3],double hessian[3][3]) {
  double d[3],r2=0;
  for (int i=0;i<3;i++) { d[i]=x[i]-center[i]; r2+=d[i]*d[i]; }
  *value=amplitude*exp(-width*r2);
  for (int i=0;i<3;i++) {
    gradient[i]=-2*width*d[i]*(*value);
    for (int j=0;j<3;j++)
      hessian[i][j]=(4*width*width*d[i]*d[j]-(i==j ? 2*width : 0))*(*value);
  }
}

int ps_manufactured_background(const double x[3],int curved,double mu,
                               int prepare_operator,PSCurvedFreeData *data) {
  if (!x || !data || !(mu>0) || (curved!=0 && curved!=1)) return -1;
  double f,df[3],ddf[3][3],q[3][3]={{0}},dq[3][3][3]={{{0}}},ddq[3][3][3][3]={{{{0}}}};
  gaussian(x,center_f,0.12,curved ? 0.08 : 0,&f,df,ddf);
  const double factor=exp(2*f);
  for (int i=0;i<3;i++) {
    q[i][i]=factor;
    for (int a=0;a<3;a++) {
      dq[a][i][i]=2*factor*df[a];
      for (int b=0;b<3;b++) ddq[a][b][i][i]=factor*(2*ddf[a][b]+4*df[a]*df[b]);
    }
  }
  memset(data,0,sizeof(*data));
  if (ps_curved_geometry(q,dq,ddq,&data->geo)) return -1;
  data->mu=mu;
  data->seed_omega=1;
  if (prepare_operator) ps_curved_prepare_vector_operator(data);
  return 0;
}

int ps_manufactured_exact(const double x[3],int curved,PSCurvedUnknowns *solution,double forcing[4]) {
  if (!x || !solution || !forcing || (curved!=0 && curved!=1)) return -1;
  double u,du[3],ddu[3][3],G,dG[3],ddG[3][3],f,df[3],ddf[3][3];
  gaussian(x,center_u,0.2,0.04,&u,du,ddu);
  gaussian(x,center_w,0.3,1,&G,dG,ddG);
  gaussian(x,center_f,0.12,curved ? 0.08 : 0,&f,df,ddf);
  memset(solution,0,sizeof(*solution));
  solution->psi=1+u;
  double lapu=0,lapG=0,lapf=0,df2=0,dfdu=0,pgrad=0,flat_lw[3][3],a2=0;
  for (int i=0;i<3;i++) {
    solution->grad_psi[i]=du[i]; solution->w[i]=vector_p[i]*G;
    lapu+=ddu[i][i];lapG+=ddG[i][i];lapf+=ddf[i][i];
    df2+=df[i]*df[i];dfdu+=df[i]*du[i];pgrad+=vector_p[i]*dG[i];
    for (int j=0;j<3;j++) {
      solution->hess_psi[i][j]=ddu[i][j];
      solution->dw[i][j]=vector_p[j]*dG[i];
      for (int k=0;k<3;k++) solution->ddw[i][j][k]=vector_p[k]*ddG[i][j];
    }
  }
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    flat_lw[i][j]=vector_p[j]*dG[i]+vector_p[i]*dG[j]-(i==j ? 2*pgrad/3 : 0);
    a2+=flat_lw[i][j]*flat_lw[i][j];
  }
  /* For q=e^(2f) delta, R=e^(-2f)(-4 Delta f-2|grad f|^2),
   * Delta_q psi=e^(-2f)(Delta psi+grad f.grad psi), and
   * (L_q W)^ij=e^(-2f)(L_flat W)^ij. */
  const double invq=exp(-2*f), curvature=invq*(-4*lapf-2*df2), psi=solution->psi;
  forcing[0]=invq*(lapu+dfdu)-curvature*psi/8+a2/(8*pow(psi,7));
  for (int i=0;i<3;i++) {
    double hess_contract=0,connection_term=0;
    for (int j=0;j<3;j++) {
      hess_contract+=vector_p[j]*ddG[i][j];
      connection_term+=df[j]*flat_lw[i][j];
    }
    forcing[i+1]=invq*(vector_p[i]*lapG+hess_contract/3+3*connection_term);
  }
  for (int i=0;i<4;i++) if (!isfinite(forcing[i])) return -1;
  return 0;
}
