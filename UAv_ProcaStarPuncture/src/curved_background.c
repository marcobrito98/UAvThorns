#include "curved_constraints.h"
#include <math.h>
#include <string.h>

typedef struct {
  double metric[3][3], seed_a[3][3], mean_curvature, seed_omega;
} BackgroundPoint;

static double star_weight(const PSCurvedBackgroundSettings *s, const double x[3]) {
  if (s->black_hole_mass==0) return 1;
  double r2=0;
  for (int i=0;i<3;i++) r2+=(x[i]-s->black_hole_center[i])*(x[i]-s->black_hole_center[i]);
  if (s->taper_profile==PS_TAPER_SMOOTH) {
    /* A flat core and a smooth, noncompact tail.  The latter approaches the
     * isolated background as O(r^-4), instead of reaching it at a finite
     * radius.  This changes the freely specified binary data. */
    const double d=sqrt(r2)-0.25*s->attenuation_radius;
    if (d<=0) return 0;
    const double t=s->attenuation_radius/d, t2=t*t;
    return t2>27 ? 0 : exp(-t2*t2);
  }
  const double u=sqrt(r2)/s->attenuation_radius-1;
  if (u<=0) return 0;
  if (u>=1) return 1;
  /* C-infinity transition, without overflow at either endpoint. */
  const double q=1/u-1/(1-u);
  if (q>700) return 0;
  if (q< -700) return 1;
  return 1/(1+exp(q));
}

static int background_point(const PSStarTable *table, const PSStarParameters *star,
                            const PSCurvedBackgroundSettings *s, const double x[3],
                            int need_curvature,BackgroundPoint *point) {
  memset(point,0,sizeof(*point));
  const double weight=star_weight(s,x);
  PSBoostGeometry bg;
  if ((need_curvature && weight!=0 ?
       ps_evaluate_boost_geometry(table,star,s->velocity,x,s->boost_curvature_step,&bg) :
       ps_evaluate_boost_metric(table,star,s->velocity,x,&bg))) return -1;
  const double omega=pow(bg.sqrt_gamma,1.0/6.0), omega2=omega*omega, omega4=omega2*omega2;
  point->seed_omega=omega;
  if (weight==0) {
    for (int i=0;i<3;i++) point->metric[i][i]=1;
    return 0;
  }
  /* Separate the seed's isotropic volume factor: gamma_star = omega^4 q,
   * det(q)=1. Only the anisotropic q is attenuated near the puncture; the
   * Hamiltonian solve retains the stellar conformal factor in psi. */
  for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    point->metric[i][j]=(i==j ? 1-weight : 0)+weight*bg.metric[i][j]/omega4;
  PSCurvedGeometry geom;
  const double zero_d[3][3][3]={{{0}}}, zero_dd[3][3][3][3]={{{{0}}}};
  if (ps_curved_geometry(point->metric,zero_d,zero_dd,&geom)) return -1;
  double trace=0;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    trace+=weight*omega2*geom.inverse[i][j]*bg.extrinsic_curvature[i][j];
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    point->seed_a[i][j]=-geom.inverse[i][j]*trace/3;
    for (int k=0;k<3;k++) for (int l=0;l<3;l++)
      point->seed_a[i][j]+=weight*omega2*geom.inverse[i][k]*geom.inverse[j][l]*bg.extrinsic_curvature[k][l];
  }
  point->mean_curvature=weight*bg.trace_k;
  return 0;
}

int ps_curved_star_values(const PSStarTable *table, const PSStarParameters *star,
                          const PSCurvedBackgroundSettings *settings, const double x[3],
                          PSCurvedFreeData *out) {
  if (!table || !star || !settings || !x || !out || !(settings->boost_curvature_step>0) ||
      !(settings->black_hole_mass>=0) || (settings->taper_profile!=PS_TAPER_COMPACT &&
                                          settings->taper_profile!=PS_TAPER_SMOOTH) ||
      (settings->black_hole_mass>0 && !(settings->attenuation_radius>0))) return -1;
  BackgroundPoint point;
  if (background_point(table,star,settings,x,1,&point)) return -1;
  memset(out,0,sizeof(*out));
  const double zero_d[3][3][3]={{{0}}}, zero_dd[3][3][3][3]={{{{0}}}};
  if (ps_curved_geometry(point.metric,zero_d,zero_dd,&out->geo)) return -1;
  out->mu=star->mu; out->mean_curvature=point.mean_curvature; out->seed_omega=point.seed_omega;
  memcpy(out->seed_a,point.seed_a,sizeof(point.seed_a));
  return 0;
}

int ps_curved_star_background(const PSStarTable *table, const PSStarParameters *star,
                               const PSCurvedBackgroundSettings *settings, const double x[3],
                               PSCurvedFreeData *out) {
  if (!table || !star || !settings || !x || !out || !(settings->geometry_step>0) ||
      !(settings->boost_curvature_step>0) || !(settings->black_hole_mass>=0) ||
      (settings->taper_profile!=PS_TAPER_COMPACT && settings->taper_profile!=PS_TAPER_SMOOTH) ||
      (settings->black_hole_mass>0 && !(settings->attenuation_radius>0))) return -1;
  memset(out,0,sizeof(*out));
  const double h=settings->geometry_step;
  BackgroundPoint center;
  if (background_point(table,star,settings,x,1,&center)) return -1;
  double dg[3][3][3]={{{0}}}, ddg[3][3][3][3]={{{{0}}}}, dseed[3][3][3]={{{0}}};
  for (int a=0;a<3;a++) {
    double plus[3]={x[0],x[1],x[2]}, minus[3]={x[0],x[1],x[2]};
    BackgroundPoint bp,bm; plus[a]+=h; minus[a]-=h;
    if (background_point(table,star,settings,plus,1,&bp) || background_point(table,star,settings,minus,1,&bm)) return -1;
    out->grad_k[a]=(bp.mean_curvature-bm.mean_curvature)/(2*h);
    out->seed_omega_gradient[a]=(bp.seed_omega-bm.seed_omega)/(2*h);
    out->seed_omega_hessian[a][a]=(bp.seed_omega-2*center.seed_omega+bm.seed_omega)/(h*h);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
      dg[a][i][j]=(bp.metric[i][j]-bm.metric[i][j])/(2*h);
      ddg[a][a][i][j]=(bp.metric[i][j]-2*center.metric[i][j]+bm.metric[i][j])/(h*h);
      dseed[a][i][j]=(bp.seed_a[i][j]-bm.seed_a[i][j])/(2*h);
    }
    for (int b=a+1;b<3;b++) {
      double mixed[3][3]={{0}}, mixed_omega=0;
      for (int sa=-1;sa<=1;sa+=2) for (int sb=-1;sb<=1;sb+=2) {
        double pos[3]={x[0],x[1],x[2]}; BackgroundPoint v;
        pos[a]+=sa*h; pos[b]+=sb*h;
        if (background_point(table,star,settings,pos,0,&v)) return -1;
        mixed_omega+=sa*sb*v.seed_omega/(4*h*h);
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) mixed[i][j]+=sa*sb*v.metric[i][j]/(4*h*h);
      }
      for (int i=0;i<3;i++) for (int j=0;j<3;j++) ddg[a][b][i][j]=ddg[b][a][i][j]=mixed[i][j];
      out->seed_omega_hessian[a][b]=out->seed_omega_hessian[b][a]=mixed_omega;
    }
  }
  if (ps_curved_geometry(center.metric,dg,ddg,&out->geo) ||
      ps_evaluate_boosted(table,star,settings->velocity,x,&out->matter)) return -1;
  out->mu=star->mu; out->mean_curvature=center.mean_curvature; out->seed_omega=center.seed_omega;
  memcpy(out->seed_a,center.seed_a,sizeof(center.seed_a));
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    out->div_seed_a[i]+=dseed[j][i][j];
    for (int k=0;k<3;k++)
      out->div_seed_a[i]+=out->geo.connection[i][j][k]*out->seed_a[k][j]
                          +out->geo.connection[j][j][k]*out->seed_a[i][k];
  }
  ps_curved_prepare_vector_operator(out);
  return 0;
}

int ps_curved_add_bowen_york(PSCurvedFreeData *data, const double position[3],
                             const double center[3], const double momentum[3], const double spin[3]) {
  if (!data || !position || !center || !momentum || !spin) return -1;
  double r2=0, size=0, n[3];
  for (int i=0;i<3;i++) {
    if (!isfinite(position[i]) || !isfinite(center[i]) || !isfinite(momentum[i]) || !isfinite(spin[i])) return -1;
    n[i]=position[i]-center[i]; r2+=n[i]*n[i]; size+=fabs(momentum[i])+fabs(spin[i]);
  }
  if (size==0) return 0;
  if (!(r2>0) || !isfinite(r2)) return -1;
  const double r=sqrt(r2), invr=1/r, invr2=invr*invr, invr3=invr2*invr, invr4=invr3*invr;
  for (int i=0;i<3;i++) n[i]*=invr;
  double dot=0, cross[3], dn[3][3], dcross[3][3], ddot[3];
  for (int i=0;i<3;i++) dot+=momentum[i]*n[i];
  for (int i=0;i<3;i++) {
    const int j=(i+1)%3,k=(i+2)%3;
    cross[i]=n[j]*spin[k]-n[k]*spin[j];
    for (int a=0;a<3;a++) dn[a][i]=((a==i ? 1 : 0)-n[a]*n[i])*invr;
  }
  for (int a=0;a<3;a++) {
    ddot[a]=(momentum[a]-dot*n[a])*invr;
    for (int i=0;i<3;i++) {
      const int j=(i+1)%3,k=(i+2)%3;
      dcross[a][i]=dn[a][j]*spin[k]-dn[a][k]*spin[j];
    }
  }
  double by[3][3], dby[3][3][3];
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    const double pterm=momentum[i]*n[j]+momentum[j]*n[i]-(i==j ? dot : 0)+dot*n[i]*n[j];
    const double sterm=cross[i]*n[j]+cross[j]*n[i];
    by[i][j]=1.5*invr2*pterm-3*invr3*sterm;
    for (int a=0;a<3;a++) {
      const double dp=momentum[i]*dn[a][j]+momentum[j]*dn[a][i]-(i==j ? ddot[a] : 0)
                      +ddot[a]*n[i]*n[j]+dot*(dn[a][i]*n[j]+n[i]*dn[a][j]);
      const double ds=dcross[a][i]*n[j]+cross[i]*dn[a][j]+dcross[a][j]*n[i]+cross[j]*dn[a][i];
      dby[a][i][j]=1.5*invr2*dp-3*invr3*n[a]*pterm+9*invr4*n[a]*sterm-3*invr3*ds;
    }
  }
  const PSCurvedGeometry *g=&data->geo;
  /* The taper makes the conformal metric exactly Euclidean sufficiently
   * close to the puncture.  There the Bowen--York tensor has identically
   * zero divergence away from r=0.  Summing its O(r^-4) derivatives would
   * otherwise leave roundoff that grows without bound as r approaches zero. */
  int flat=1;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    if (g->g[i][j]!=(i==j ? 1.0 : 0.0)) flat=0;
    for (int a=0;a<3;a++)
      if (g->dinverse[a][i][j]!=0 || g->connection[a][i][j]!=0) flat=0;
  }
  double dg[3][3][3]={{{0}}}, trace=0, dtrace[3]={0}, projected[3][3];
  for (int a=0;a<3;a++) for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    for (int m=0;m<3;m++) for (int k=0;k<3;k++)
      dg[a][i][j]-=g->g[i][m]*g->g[j][k]*g->dinverse[a][m][k];
  /* delta_ij BY^ij and delta_ij partial_a BY^ij are identically zero.
   * Subtract the flat metric before contracting, so that close to a nearly
   * flat puncture we do not subtract huge O(r^-4) terms numerically. */
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    const double delta_g=g->g[i][j]-(i==j ? 1.0 : 0.0);
    trace+=delta_g*by[i][j];
    for (int a=0;a<3;a++) dtrace[a]+=dg[a][i][j]*by[i][j]+delta_g*dby[a][i][j];
  }
  for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    projected[i][j]=by[i][j]-g->inverse[i][j]*trace/3;
  for (int i=0;i<3;i++) {
    double divergence=0;
    for (int j=0;!flat && j<3;j++) {
      /* The flat divergence partial_j BY^ij is exactly zero. */
      divergence-=(g->dinverse[j][i][j]*trace+g->inverse[i][j]*dtrace[j])/3;
      for (int k=0;k<3;k++) divergence+=g->connection[i][j][k]*projected[k][j]
                                           +g->connection[j][j][k]*projected[i][k];
    }
    if (!isfinite(divergence)) return -1;
    data->div_seed_a[i]+=divergence;
    for (int j=0;j<3;j++) data->seed_a[i][j]+=projected[i][j];
  }
  return 0;
}
