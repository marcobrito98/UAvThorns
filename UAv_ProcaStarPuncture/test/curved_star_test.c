#include "../src/curved_constraints.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void check(int ok, const char *what) {
  if (!ok) { fprintf(stderr, "FAIL: %s\n", what); exit(1); }
}
static void sample(const PSStarTable *t, const PSStarParameters *p, const double x[3],
                   PSStarPoint *point, PSStarGeometry *geo) {
  check(ps_evaluate_star_geometry(t,p,x,point,geo)==0,"sample star geometry");
}
static double constraint(const PSStarTable *t, const PSStarParameters *p,
                         const double x[3], double h) {
  PSStarPoint point, ignored; PSStarGeometry seed, tmp;
  sample(t,p,x,&point,&seed);
  double dg[3][3][3]={{{0}}}, ddg[3][3][3][3]={{{{0}}}};
  for (int a=0;a<3;a++) {
    double plus[3]={x[0],x[1],x[2]}, minus[3]={x[0],x[1],x[2]};
    PSStarGeometry gp,gm;
    plus[a]+=h; minus[a]-=h; sample(t,p,plus,&ignored,&gp); sample(t,p,minus,&ignored,&gm);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
      dg[a][i][j]=(gp.metric[i][j]-gm.metric[i][j])/(2*h);
      ddg[a][a][i][j]=(gp.metric[i][j]-2*seed.metric[i][j]+gm.metric[i][j])/(h*h);
    }
    for (int b=a+1;b<3;b++) {
      double mixed[3][3]={{0}};
      for (int sa=-1;sa<=1;sa+=2) for (int sb=-1;sb<=1;sb+=2) {
        double pos[3]={x[0],x[1],x[2]}; pos[a]+=sa*h; pos[b]+=sb*h;
        sample(t,p,pos,&ignored,&tmp);
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) mixed[i][j]+=sa*sb*tmp.metric[i][j]/(4*h*h);
      }
      for (int i=0;i<3;i++) for (int j=0;j<3;j++) ddg[a][b][i][j]=ddg[b][a][i][j]=mixed[i][j];
    }
  }
  PSCurvedGeometry geometry;
  check(ps_curved_geometry(seed.metric,dg,ddg,&geometry)==0,"curved geometry");
  PSBoostPoint fields={0};
  for (int i=0;i<3;i++) {
    fields.a[0][i]=point.a[i]; fields.ebar[1][i]=point.ebar[i]; fields.bbar[0][i]=point.curl_a[i];
  }
  fields.phibar[1]=point.phibar;
  double source, derivative, momentum[3];
  check(ps_curved_matter_terms(&geometry,&fields,p->mu,1,&source,&derivative,momentum)==0,"matter source");
  for (int i=0;i<3;i++) check(fabs(momentum[i])<1e-14,"unboosted momentum density");
  return geometry.scalar_curvature-8*source; /* R - 16 pi rho, K_ij=0 */
}
int main(int argc, char **argv) {
  if (argc!=2) { fprintf(stderr,"Usage: %s /path/to/0.82.dat\n",argv[0]); return 2; }
  PSStarTable table={0}; char error[256];
  check(ps_load(&table,argv[1],error,sizeof(error))==0,error);
  const PSStarParameters pars={{0,0,0},{0,0,1},1,1.5702,0.82,1};
  const double points[][3]={{0.5,0.3,1.1},{1.4,0.7,2.1}};
  for (size_t n=0;n<sizeof(points)/sizeof(*points);n++) {
    const double coarse=constraint(&table,&pars,points[n],0.04), fine=constraint(&table,&pars,points[n],0.01);
    printf("point %zu: H(.04)=% .6e H(.01)=% .6e\n",n,coarse,fine);
    check(fabs(fine)<5e-4 && fabs(fine)<fabs(coarse),"isolated-star Hamiltonian residual");
  }
  ps_free(&table);
  puts("Curved isolated-star matter and geometry checks passed.");
  return 0;
}
