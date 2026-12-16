#include "../src/curved_constraints.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void check(int ok,const char *message) {
  if (!ok) { fprintf(stderr,"FAIL: %s\n",message); exit(1); }
}
static void compare(double a,double b,double tolerance,const char *message) {
  if (!isfinite(a) || !isfinite(b) || fabs(a-b)>tolerance*(1+fabs(b))) {
    fprintf(stderr,"FAIL: %s: %.15g != %.15g\n",message,a,b); exit(1);
  }
}
static double seed_psi(const PSStarTable *t,const PSStarParameters *p,
                       const PSCurvedBackgroundSettings *s,const double x[3]) {
  PSBoostGeometry bg;
  check(ps_evaluate_boost_geometry(t,p,s->velocity,x,s->boost_curvature_step,&bg)==0,"seed psi");
  return pow(bg.sqrt_gamma,1.0/6.0);
}
static PSCurvedUnknowns seed_unknowns(const PSStarTable *t,const PSStarParameters *p,
                                       const PSCurvedBackgroundSettings *s,const double x[3],double h) {
  PSCurvedUnknowns u={0}; u.psi=seed_psi(t,p,s,x);
  for (int i=0;i<3;i++) {
    double plus[3]={x[0],x[1],x[2]},minus[3]={x[0],x[1],x[2]}; plus[i]+=h;minus[i]-=h;
    const double pp=seed_psi(t,p,s,plus),pm=seed_psi(t,p,s,minus);
    u.grad_psi[i]=(pp-pm)/(2*h);u.hess_psi[i][i]=(pp-2*u.psi+pm)/(h*h);
    for (int j=i+1;j<3;j++) {
      double mixed=0;
      for (int a=-1;a<=1;a+=2) for (int b=-1;b<=1;b+=2) {
        double pos[3]={x[0],x[1],x[2]};pos[i]+=a*h;pos[j]+=b*h;
        mixed+=a*b*seed_psi(t,p,s,pos)/(4*h*h);
      }
      u.hess_psi[i][j]=u.hess_psi[j][i]=mixed;
    }
  }
  return u;
}
int main(int argc,char **argv) {
  if (argc!=2) { fprintf(stderr,"Usage: %s /path/to/0.82.dat\n",argv[0]); return 2; }
  PSStarTable table={0}; char error[256];
  check(ps_load(&table,argv[1],error,sizeof(error))==0,error);
  const PSStarParameters star={{0,0,0},{0,0,1},1,1.5702,0.82,1};
  PSCurvedBackgroundSettings settings={{0,0,0},{4,-1,0},0,0.5,0.04,0.002,PS_TAPER_COMPACT};
  const double points[][3]={{0.5,0.3,1.1},{1.4,0.7,2.1}};
  for (int boosted=0;boosted<2;boosted++) {
    if (boosted) { settings.velocity[0]=0.04; settings.velocity[1]=-0.08; settings.velocity[2]=0.03; }
    for (size_t n=0;n<sizeof(points)/sizeof(*points);n++) {
      PSCurvedFreeData coarse, fine; double rc[4],rf[4];
      settings.geometry_step=0.04;
      check(ps_curved_star_background(&table,&star,&settings,points[n],&coarse)==0,"coarse background");
      PSCurvedUnknowns uc=seed_unknowns(&table,&star,&settings,points[n],0.04);
      settings.geometry_step=0.01;
      check(ps_curved_star_background(&table,&star,&settings,points[n],&fine)==0,"fine background");
      PSCurvedUnknowns uf=seed_unknowns(&table,&star,&settings,points[n],0.01);
      check(ps_curved_residual(&coarse,&uc,rc)==0 && ps_curved_residual(&fine,&uf,rf)==0,"background residual");
      printf("boost=%d point=%zu H(.04)=% .6e H(.01)=% .6e M=(% .3e,% .3e,% .3e)\n",
             boosted,n,rc[0],rf[0],rf[1],rf[2],rf[3]);
      check(fabs(rf[0])<5e-5 && fabs(rf[0])<fabs(rc[0]),"zero-BH Hamiltonian limit");
      for (int i=1;i<4;i++) check(fabs(rf[i])<5e-5,"zero-BH momentum limit");
      PSBoostGeometry exact;
      check(ps_evaluate_boost_geometry(&table,&star,settings.velocity,points[n],settings.boost_curvature_step,&exact)==0,
            "isolated boosted geometry");
      compare(fine.mean_curvature,exact.trace_k,1e-12,"zero-BH mean curvature");
      double trace=0;
      for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
        compare(pow(uf.psi,4)*fine.geo.g[i][j],exact.metric[i][j],1e-12,"zero-BH physical metric");
        trace+=fine.geo.g[i][j]*fine.seed_a[i][j];
      }
      compare(trace,0,1e-12,"trace-free star curvature");
    }
  }
  settings.black_hole_mass=0.5; settings.geometry_step=0.01;
  PSCurvedFreeData inner, outer, reference;
  const double hole[3]={4,-1,0};
  check(ps_curved_star_background(&table,&star,&settings,hole,&inner)==0,"puncture neighborhood");
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    compare(inner.geo.g[i][j],i==j ? 1 : 0,1e-12,"flat puncture metric");
    compare(inner.seed_a[i][j],0,1e-12,"zero star curvature at puncture");
  }
  compare(inner.geo.scalar_curvature,0,1e-12,"flat puncture scalar curvature");
  const double P[3]={0.04,-0.05,0.02}, S[3]={-0.01,0.02,0.03};
  const double near_hole[3]={4.25,-0.95,0.1}; PSCurvedFreeData by;
  check(ps_curved_star_background(&table,&star,&settings,near_hole,&by)==0,"near-hole background");
  check(ps_curved_add_bowen_york(&by,near_hole,hole,P,S)==0,"near-hole Bowen-York seed");
  for (int i=0;i<3;i++) compare(by.div_seed_a[i],0,1e-10,"flat Bowen-York momentum constraint");
  /* Large individually singular derivatives must cancel analytically, not
   * leave an r^-4-sized roundoff error at high spectral resolution. */
  const double very_near[3]={4+1e-7,-1+2e-7,1e-7};
  PSCurvedFreeData close_by=inner;
  check(ps_curved_add_bowen_york(&close_by,very_near,hole,P,S)==0,"near-puncture Bowen-York seed");
  for (int i=0;i<3;i++) compare(close_by.div_seed_a[i],0,0,"analytic near-puncture divergence");
  /* Exchanging x and z is an improper rotation: P is a polar vector but S
   * is an axial vector and must acquire the extra minus sign. */
  const double origin[3]={0,0,0}, position[3]={0.7,-0.4,0.2};
  const double reflected_position[3]={position[2],position[1],position[0]};
  const double reflected_P[3]={P[2],P[1],P[0]}, reflected_S[3]={-S[2],-S[1],-S[0]};
  const int permutation[3]={2,1,0};
  PSCurvedFreeData original_by=inner, reflected_by=inner;
  check(ps_curved_add_bowen_york(&original_by,position,origin,P,S)==0,"original Bowen-York orientation");
  check(ps_curved_add_bowen_york(&reflected_by,reflected_position,origin,reflected_P,reflected_S)==0,
        "reflected Bowen-York orientation");
  for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    compare(reflected_by.seed_a[i][j],original_by.seed_a[permutation[i]][permutation[j]],1e-12,
            "Bowen-York spin pseudovector parity");

  /* A nearly flat constant metric isolates cancellation in the projected
   * divergence.  The unprojected BY divergence and flat trace vanish
   * analytically even when the individual derivatives are enormous. */
  PSCurvedFreeData nearly_flat={0};
  const double ng[3][3]={{1+1e-12,0,0},{0,1,0},{0,0,1}};
  const double dg0[3][3][3]={{{0}}}, ddg0[3][3][3][3]={{{{0}}}};
  check(ps_curved_geometry(ng,dg0,ddg0,&nearly_flat.geo)==0,"nearly flat geometry");
  const double close_position[3]={1e-7,2e-7,-1e-7}, no_spin[3]={0,0,0};
  check(ps_curved_add_bowen_york(&nearly_flat,close_position,origin,P,no_spin)==0,
        "near-puncture non-flat Bowen-York seed");
  const double radius=sqrt(6.0)*1e-7, eps=ng[0][0]-1;
  double unit[3],dot=0;
  for (int i=0;i<3;i++) { unit[i]=close_position[i]/radius; dot+=P[i]*unit[i]; }
  const double pxx=2*P[0]*unit[0]-dot+dot*unit[0]*unit[0];
  for (int i=0;i<3;i++) {
    const double dn=((i==0 ? 1 : 0)-unit[i]*unit[0])/radius;
    const double ddot=(P[i]-dot*unit[i])/radius;
    const double dpxx=2*P[0]*dn-ddot+ddot*unit[0]*unit[0]+2*dot*unit[0]*dn;
    const double dbyxx=1.5/(radius*radius)*(dpxx-2*unit[i]*pxx/radius);
    const double expected=-eps*nearly_flat.geo.inverse[i][i]*dbyxx/3;
    compare(nearly_flat.div_seed_a[i],expected,1e-9,"near-flat projected BY divergence");
  }
  PSCurvedFreeData nearly_flat_spin={0};
  const double no_momentum[3]={0,0,0};
  check(ps_curved_geometry(ng,dg0,ddg0,&nearly_flat_spin.geo)==0,"nearly flat spin geometry");
  check(ps_curved_add_bowen_york(&nearly_flat_spin,close_position,origin,no_momentum,S)==0,
        "near-puncture non-flat spinning Bowen-York seed");
  const double crossx=unit[1]*S[2]-unit[2]*S[1];
  for (int i=0;i<3;i++) {
    const double dnx=((i==0 ? 1 : 0)-unit[i]*unit[0])/radius;
    const double dny=((i==1 ? 1 : 0)-unit[i]*unit[1])/radius;
    const double dnz=((i==2 ? 1 : 0)-unit[i]*unit[2])/radius;
    const double dcross=dny*S[2]-dnz*S[1];
    const double dbyxx=-6/(radius*radius*radius)*
      (dcross*unit[0]+crossx*dnx-3*unit[i]*crossx*unit[0]/radius);
    const double expected=-eps*nearly_flat_spin.geo.inverse[i][i]*dbyxx/3;
    compare(nearly_flat_spin.div_seed_a[i],expected,1e-9,"near-flat projected spinning BY divergence");
  }
  double trace_by=0;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) trace_by+=by.geo.g[i][j]*by.seed_a[i][j];
  compare(trace_by,0,1e-12,"Bowen-York trace");

  /* Verify the projected BY divergence independently in the blending zone. */
  const double transition[3]={4.75,-1.05,0.1}, dh=0.001;
  for (int taper=PS_TAPER_COMPACT;taper<=PS_TAPER_SMOOTH;taper++) {
    settings.taper_profile=taper;
    PSCurvedFreeData before, after;
    check(ps_curved_star_background(&table,&star,&settings,transition,&before)==0,"transition background");
    after=before;
    check(ps_curved_add_bowen_york(&after,transition,hole,P,S)==0,"projected Bowen-York seed");
    double projected[3][3], fd_div[3]={0};
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) projected[i][j]=after.seed_a[i][j]-before.seed_a[i][j];
    for (int j=0;j<3;j++) {
      double xp[3]={transition[0],transition[1],transition[2]}, xm[3]={transition[0],transition[1],transition[2]};
      xp[j]+=dh; xm[j]-=dh;
      PSCurvedFreeData bp,bm,ap,am;
      check(ps_curved_star_background(&table,&star,&settings,xp,&bp)==0,"plus transition background");
      check(ps_curved_star_background(&table,&star,&settings,xm,&bm)==0,"minus transition background");
      ap=bp; am=bm;
      check(ps_curved_add_bowen_york(&ap,xp,hole,P,S)==0 && ps_curved_add_bowen_york(&am,xm,hole,P,S)==0,
            "shifted projected Bowen-York seed");
      for (int i=0;i<3;i++)
        fd_div[i]+=((ap.seed_a[i][j]-bp.seed_a[i][j])-(am.seed_a[i][j]-bm.seed_a[i][j]))/(2*dh);
    }
    for (int i=0;i<3;i++) {
      for (int j=0;j<3;j++) for (int k=0;k<3;k++)
        fd_div[i]+=before.geo.connection[i][j][k]*projected[k][j]+before.geo.connection[j][j][k]*projected[i][k];
      compare(after.div_seed_a[i]-before.div_seed_a[i],fd_div[i],2e-4,"curved Bowen-York divergence");
    }
  }
  settings.taper_profile=PS_TAPER_COMPACT;
  check(ps_curved_star_background(&table,&star,&settings,points[0],&outer)==0,"outer background");
  settings.black_hole_mass=0;
  check(ps_curved_star_background(&table,&star,&settings,points[0],&reference)==0,"isolated background");
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    compare(outer.geo.g[i][j],reference.geo.g[i][j],1e-12,"unmodified exterior metric");
    compare(outer.seed_a[i][j],reference.seed_a[i][j],1e-12,"unmodified exterior curvature");
  }
  settings.taper_profile=PS_TAPER_SMOOTH;
  PSCurvedFreeData zero_mass_smooth;
  check(ps_curved_star_background(&table,&star,&settings,points[0],&zero_mass_smooth)==0,
        "zero-mass smooth profile");
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    compare(zero_mass_smooth.geo.g[i][j],reference.geo.g[i][j],1e-12,"smooth profile zero-BH metric");
    compare(zero_mass_smooth.seed_a[i][j],reference.seed_a[i][j],1e-12,"smooth profile zero-BH curvature");
  }
  settings.black_hole_mass=.5;
  PSCurvedFreeData smooth_core,smooth_transition;
  check(ps_curved_star_background(&table,&star,&settings,hole,&smooth_core)==0,"smooth flat core");
  for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    compare(smooth_core.geo.g[i][j],i==j ? 1 : 0,1e-12,"smooth profile puncture metric");
  check(ps_curved_star_values(&table,&star,&settings,transition,&smooth_transition)==0,"smooth profile transition");
  PSBoostGeometry exact_smooth;
  check(ps_evaluate_boost_metric(&table,&star,settings.velocity,transition,&exact_smooth)==0,"smooth seed metric");
  const double omega=pow(exact_smooth.sqrt_gamma,1.0/6.0), transition_radius=sqrt(.75*.75+.05*.05+.1*.1);
  const double ratio=settings.attenuation_radius/(transition_radius-.25*settings.attenuation_radius);
  const double weight=exp(-pow(ratio,4));
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
    const double delta=i==j ? 1 : 0;
    compare(smooth_transition.geo.g[i][j],delta+weight*(exact_smooth.metric[i][j]/pow(omega,4)-delta),
            1e-12,"smooth profile prescribed conformal metric");
  }
  PSCurvedFreeData smooth_star,compact_star;
  check(ps_curved_star_values(&table,&star,&settings,star.center,&smooth_star)==0,"smooth star center");
  settings.taper_profile=PS_TAPER_COMPACT;
  check(ps_curved_star_values(&table,&star,&settings,star.center,&compact_star)==0,"compact star center");
  for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    compare(smooth_star.geo.g[i][j],compact_star.geo.g[i][j],1e-5,"taper difference at star center");
  ps_free(&table);
  puts("Curved star background checks passed.");
  return 0;
}
