#include "cctk.h"
#include "cctk_Arguments.h"
#include "cctk_Parameters.h"
#include "star_data.h"

#include <math.h>
#include <string.h>

static PSStarTable star;
static PSStarParameters model;
static double velocity[3];
static int boosted;

static void load_model(void) {
  DECLARE_CCTK_PARAMETERS;
  if (star.values) return;
  char error[256];
  if (ps_load(&star, star_file, error, sizeof(error)))
    CCTK_VError(__LINE__, __FILE__, CCTK_THORNSTRING, "%s: %s", star_file, error);
  for (int i = 0; i < 3; ++i) {
    model.center[i] = star_center[i];
    velocity[i] = boost_velocity[i];
    if (velocity[i] != 0) boosted = 1;
  }
  model.axis[0] = sin(axis_theta)*cos(axis_phi);
  model.axis[1] = sin(axis_theta)*sin(axis_phi);
  model.axis[2] = cos(axis_theta);
  model.compactification = compactification;
  model.mu = mu;
  model.omega = omega;
  model.field_scale = normalization_Tmunu == 1 ? 2*sqrt(acos(-1.0)) :
                      normalization_Tmunu == 2 ? sqrt(2*acos(-1.0)) : 1;
  CCTK_VInfo(CCTK_THORNSTRING, "Read %zu x %zu static Proca-star data points", star.nr, star.nt);
}

void UAvPS_ParamCheck(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;
  if (!CCTK_Equals(initial_data, "twopunctures") || !use_uav_proca_source)
    CCTK_WARN(0, "Enable TwoPunctures initial data and use_uav_proca_source.");
  if (!CCTK_Equals(metric_type, "physical"))
    CCTK_WARN(0, "UAv_ProcaStarPuncture requires ADMBase::metric_type = physical.");
  if (!(mu > 0) || !*star_file)
    CCTK_WARN(0, "A positive Proca mass and a star data file are required.");
  if (!give_bare_mass && target_M_minus != 0)
    CCTK_WARN(0, "Set TwoPunctures::target_M_minus = 0: the second focus is not a black hole.");
  double speed2 = 0;
  for (int i = 0; i < 3; ++i) speed2 += boost_velocity[i]*boost_velocity[i];
  if (!(speed2 < 1) || !isfinite(speed2))
    CCTK_WARN(0, "The star boost velocity must be finite and have magnitude below one.");
  if (speed2 > 0 && !solve_momentum_constraint)
    CCTK_WARN(0, "A boosted star requires TwoPunctures::solve_momentum_constraint = yes.");
  if (solve_momentum_constraint && use_external_initial_guess)
    CCTK_WARN(0, "The momentum solve does not support an external initial guess.");
  if (par_m_minus != 0 || par_P_minus[0] != 0 || par_P_minus[1] != 0 ||
      par_P_minus[2] != 0 || par_S_minus[0] != 0 || par_S_minus[1] != 0 || par_S_minus[2] != 0)
    CCTK_WARN(0, "The second TwoPunctures object must have zero mass, momentum, and spin.");
  load_model();
}

CCTK_INT UAvPS_MatterSource_Impl(CCTK_REAL x, CCTK_REAL y, CCTK_REAL z,
                                 CCTK_REAL psi, CCTK_REAL *source, CCTK_REAL *derivative) {
  DECLARE_CCTK_PARAMETERS;
  if (!enabled || !star.values)
    CCTK_WARN(0, "Proca-star source requested without enabled and initialized thorn.");
  if (!(psi > 0) || !isfinite(psi))
    CCTK_WARN(0, "Non-positive or non-finite conformal factor during Proca-star solve.");
  const double pos[3] = { (swap_xz ? z : x) + center_offset[0],
                          y + center_offset[1],
                          (swap_xz ? x : z) + center_offset[2] };
  double s, d;
  if (boosted) {
    PSBoostPoint point; double momentum[3];
    if (ps_evaluate_boosted(&star, &model, velocity, pos, &point))
      CCTK_WARN(0, "Could not evaluate boosted star; check that the boosted slice is spacelike.");
    ps_boost_matter_terms(&point, mu, psi, &s, &d, momentum);
  } else {
    PSStarPoint point;
    if (ps_evaluate(&star, &model, pos, &point)) CCTK_WARN(0, "Could not evaluate Proca-star seed.");
    ps_matter_terms(&point, mu, psi, &s, &d);
  }
  *source = s; *derivative = d;
  return 0;
}

CCTK_INT UAvPS_MomentumSource_Impl(CCTK_REAL x, CCTK_REAL y, CCTK_REAL z,
                                   CCTK_REAL *jx, CCTK_REAL *jy, CCTK_REAL *jz) {
  DECLARE_CCTK_PARAMETERS;
  *jx = *jy = *jz = 0;
  if (!enabled || !star.values)
    CCTK_WARN(0, "Proca-star momentum requested without an initialized thorn.");
  if (boosted) {
    const double pos[3] = { (swap_xz ? z : x) + center_offset[0],
                            y + center_offset[1],
                            (swap_xz ? x : z) + center_offset[2] };
    PSBoostPoint point; double momentum[3], source, derivative;
    if (ps_evaluate_boosted(&star, &model, velocity, pos, &point))
      CCTK_WARN(0, "Could not evaluate boosted star; check that the boosted slice is spacelike.");
    ps_boost_matter_terms(&point, mu, 1, &source, &derivative, momentum);
    *jx = momentum[swap_xz ? 2 : 0]; *jy = momentum[1]; *jz = momentum[swap_xz ? 0 : 2];
  }
  return 0;
}

void UAvPS_Initialize(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;
  if (!star.values) CCTK_WARN(0, "Proca-star table was not initialized.");
#pragma omp parallel for
  for (int k = 0; k < cctk_lsh[2]; ++k) for (int j = 0; j < cctk_lsh[1]; ++j)
    for (int i = 0; i < cctk_lsh[0]; ++i) {
      const int q = CCTK_GFINDEX3D(cctkGH, i, j, k);
      const double pos[3] = {x[q], y[q], z[q]};
      const double psi = pow(gxx[q], 0.25), inv6 = pow(psi, -6);
      if (boosted) {
        PSBoostPoint p;
        if (ps_evaluate_boosted(&star, &model, velocity, pos, &p))
          CCTK_WARN(0, "Could not evaluate boosted star; check that the boosted slice is spacelike.");
        A1x[q] = p.a[0][0]; A1y[q] = p.a[0][1]; A1z[q] = p.a[0][2];
        A2x[q] = p.a[1][0]; A2y[q] = p.a[1][1]; A2z[q] = p.a[1][2];
        E1x[q] = p.ebar[0][0]*inv6; E1y[q] = p.ebar[0][1]*inv6; E1z[q] = p.ebar[0][2]*inv6;
        E2x[q] = p.ebar[1][0]*inv6; E2y[q] = p.ebar[1][1]*inv6; E2z[q] = p.ebar[1][2]*inv6;
        Aphi1[q] = p.phibar[0]*inv6; Aphi2[q] = p.phibar[1]*inv6;
      } else {
        PSStarPoint p;
        if (ps_evaluate(&star, &model, pos, &p)) CCTK_WARN(0, "Could not evaluate Proca-star seed.");
        A1x[q] = p.a[0]; A1y[q] = p.a[1]; A1z[q] = p.a[2];
        A2x[q] = A2y[q] = A2z[q] = 0;
        E1x[q] = E1y[q] = E1z[q] = 0;
        E2x[q] = p.ebar[0]*inv6; E2y[q] = p.ebar[1]*inv6; E2z[q] = p.ebar[2]*inv6;
        Aphi1[q] = 0; Aphi2[q] = p.phibar*inv6;
      }
      Zeta1[q] = Zeta2[q] = 0;
    }
}

static double sqrt_det(double xx, double xy, double xz, double yy, double yz, double zz) {
  return sqrt(xx*yy*zz + 2*xy*xz*yz - xx*yz*yz - yy*xz*xz - zz*xy*xy);
}

void UAvPS_Gauss(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;
  if (cctk_nghostzones[0] < 2 || cctk_nghostzones[1] < 2 || cctk_nghostzones[2] < 2)
    CCTK_WARN(0, "The fourth-order Proca Gauss diagnostic requires at least two ghost zones.");
  const int nx = cctk_lsh[0], ny = cctk_lsh[1], nz = cctk_lsh[2];
  const int strides[3] = {1, cctk_ash[0], cctk_ash[0]*cctk_ash[1]};
  const CCTK_REAL *e1[3] = {E1x, E1y, E1z};
  const CCTK_REAL *e2[3] = {E2x, E2y, E2z};
  const double inv12h[3] = {1/(12*CCTK_DELTA_SPACE(0)), 1/(12*CCTK_DELTA_SPACE(1)),
                            1/(12*CCTK_DELTA_SPACE(2))};
#pragma omp parallel for
  for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      const int q = CCTK_GFINDEX3D(cctkGH, i, j, k);
      gauss1[q] = gauss2[q] = 0;
    }
#pragma omp parallel for
  for (int k = cctk_nghostzones[2]; k < nz-cctk_nghostzones[2]; ++k)
    for (int j = cctk_nghostzones[1]; j < ny-cctk_nghostzones[1]; ++j)
      for (int i = cctk_nghostzones[0]; i < nx-cctk_nghostzones[0]; ++i) {
        const int q = CCTK_GFINDEX3D(cctkGH, i, j, k);
        const double detroot = sqrt_det(gxx[q], gxy[q], gxz[q], gyy[q], gyz[q], gzz[q]);
        double div1 = 0, div2 = 0;
        for (int d = 0; d < 3; ++d) {
          const int offsets[4] = {-2*strides[d], -strides[d], strides[d], 2*strides[d]};
          const double coeff[4] = {1, -8, 8, -1};
          for (int p = 0; p < 4; ++p) {
            const int a = q + offsets[p];
            const double root = sqrt_det(gxx[a], gxy[a], gxz[a], gyy[a], gyz[a], gzz[a]);
            div1 += coeff[p]*root*e1[d][a]*inv12h[d];
            div2 += coeff[p]*root*e2[d][a]*inv12h[d];
          }
        }
        gauss1[q] = div1/detroot + mu*mu*Aphi1[q];
        gauss2[q] = div2/detroot + mu*mu*Aphi2[q];
      }
}
