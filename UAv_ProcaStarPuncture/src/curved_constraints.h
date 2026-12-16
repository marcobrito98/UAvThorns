#ifndef UAV_CURVED_CONSTRAINTS_H
#define UAV_CURVED_CONSTRAINTS_H

#include "star_data.h"

/* Cartesian components. dg[a][i][j] = partial_a g_ij and
 * ddg[a][b][i][j] = partial_a partial_b g_ij. */
typedef struct {
  double g[3][3], inverse[3][3], sqrt_det;
  double dinverse[3][3][3], connection[3][3][3];
  double dconnection[3][3][3][3], scalar_curvature;
} PSCurvedGeometry;

/* Fixed free data for the conformal transverse-traceless equations.
 * seed_a is contravariant and trace-free with respect to geo.g; div_seed_a
 * is its covariant divergence. grad_k contains covariant scalar derivatives. */
typedef struct {
  PSCurvedGeometry geo;
  PSBoostPoint matter;
  double mu, mean_curvature, grad_k[3];
  double seed_a[3][3], div_seed_a[3];
  /* Exact isolated-star volume factor omega = gamma_star^(1/12), and its
   * numerical derivatives. The elliptic unknown is the correction to it. */
  double seed_omega, seed_omega_gradient[3], seed_omega_hessian[3][3];
  /* Cached lower-order coefficients of the linear vector operator. */
  double vector_zero[3][3], vector_first[3][3][3];
  int vector_operator_ready;
} PSCurvedFreeData;

typedef struct {
  double psi, grad_psi[3], hess_psi[3][3];
  double w[3], dw[3][3], ddw[3][3][3];
  /* Derivatives of the analytically harmonic puncture terms only. */
  double puncture_gradient[3], puncture_hessian[3][3];
} PSCurvedUnknowns;

enum { PS_TAPER_COMPACT=0, PS_TAPER_SMOOTH=1 };

/* Settings for the star-metric background. attenuation_radius is the length
 * scale of the selected puncture taper. A zero black-hole mass always disables
 * the taper. Both steps are physical-coordinate finite-difference spacings
 * and must be converged. */
typedef struct {
  double velocity[3], black_hole_center[3], black_hole_mass;
  double attenuation_radius, geometry_step, boost_curvature_step;
  int taper_profile;
} PSCurvedBackgroundSettings;

int ps_curved_geometry(const double g[3][3], const double dg[3][3][3],
                       const double ddg[3][3][3][3], PSCurvedGeometry *out);
double ps_curved_laplacian(const PSCurvedGeometry *geo, const double gradient[3],
                           const double hessian[3][3]);
void ps_curved_longitudinal(const PSCurvedGeometry *geo, const double w[3],
                            const double dw[3][3], const double ddw[3][3][3],
                            double longitudinal[3][3], double divergence[3]);
int ps_curved_matter_terms(const PSCurvedGeometry *geo, const PSBoostPoint *point,
                           double mu, double psi, double *source, double *derivative,
                           double momentum_source[3]);
void ps_curved_prepare_vector_operator(PSCurvedFreeData *data);
int ps_curved_residual(const PSCurvedFreeData *data, const PSCurvedUnknowns *u,
                        double residual[4]);
int ps_curved_jacobian_action(const PSCurvedFreeData *data, const PSCurvedUnknowns *u,
                               const PSCurvedUnknowns *du, double result[4]);
int ps_curved_star_background(const PSStarTable *table, const PSStarParameters *star,
                               const PSCurvedBackgroundSettings *settings, const double position[3],
                               PSCurvedFreeData *result);
/* Lightweight point values, for reconstruction on the evolution grid.
 * Connection, curvature, matter and seed divergence are deliberately not computed. */
int ps_curved_star_values(const PSStarTable *table, const PSStarParameters *star,
                          const PSCurvedBackgroundSettings *settings, const double position[3],
                          PSCurvedFreeData *result);
/* Add the trace-free projection of the flat Bowen--York seed, plus its
 * divergence in the curved conformal metric. */
int ps_curved_add_bowen_york(PSCurvedFreeData *data, const double position[3],
                             const double center[3], const double momentum[3], const double spin[3]);

#endif
