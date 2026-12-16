
/* TwoPunctures:  File  "TwoPunctures.c"*/

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include "cctk.h"
#include "cctk_Arguments.h"
#include "cctk_Parameters.h"
#include "TP_utilities.h"
#include "TwoPunctures.h"

static derivs tp_v = {0};
static derivs tp_cf_v = {0};
static int tp_n1 = 0;
static int tp_n2 = 0;
static int tp_n3 = 0;
static int tp_nvar = 1;
static int tp_solved = 0;



/* Swap two variables */
static inline
void swap (CCTK_REAL * restrict const a, CCTK_REAL * restrict const b)
{
  CCTK_REAL const t = *a; *a=*b; *b=t;
}
#undef SWAP
#define SWAP(a,b) (swap(&(a),&(b)))

/* The massless second puncture is a coordinate focus, not a physical
 * singularity.  Its bispherical coordinates are degenerate: roundoff can
 * select different angular limits for an interpolated Cartesian tensor.
 * At the focus take a symmetric, fourth-order estimate of its smooth limit. */
static CCTK_REAL interpolate_lw_component(CCTK_REAL *coefficients,
                                           int n1, int n2, int n3,
                                           CCTK_REAL x, CCTK_REAL y, CCTK_REAL z,
                                           int at_empty_focus, CCTK_REAL step)
{
  derivs coeff = {0};
  coeff.d0 = coefficients;
  if (!at_empty_focus)
    return PunctIntPolAtArbitPositionFast(0, 1, n1, n2, n3, coeff, x, y, z);
  CCTK_REAL half_sum = 0, full_sum = 0;
  for (int axis = 0; axis < 3; ++axis) for (int sign = -1; sign <= 1; sign += 2) {
    CCTK_REAL pos[3] = {x, y, z};
    pos[axis] += sign * step / 2;
    half_sum += PunctIntPolAtArbitPositionFast(0, 1, n1, n2, n3, coeff,
                                              pos[0], pos[1], pos[2]);
    pos[axis] += sign * step / 2;
    full_sum += PunctIntPolAtArbitPositionFast(0, 1, n1, n2, n3, coeff,
                                              pos[0], pos[1], pos[2]);
  }
  return (4*half_sum-full_sum)/18;
}



static
void set_initial_guess(CCTK_POINTER_TO_CONST cctkGH,
                       derivs v)
{
  DECLARE_CCTK_PARAMETERS;

  int nvar = 1, n1 = npoints_A, n2 = npoints_B, n3 = npoints_phi;

  CCTK_REAL *s_x, *s_y, *s_z;
  CCTK_REAL al, A, Am1, be, B, phi, R, r, X;
  CCTK_INT ivar, i, j, k, i3D, indx;
  derivs U;
  FILE *debug_file;

  if (solve_momentum_constraint)
    nvar = 4;

  s_x    =calloc(n1*n2*n3, sizeof(CCTK_REAL));
  s_y    =calloc(n1*n2*n3, sizeof(CCTK_REAL));
  s_z    =calloc(n1*n2*n3, sizeof(CCTK_REAL));
  allocate_derivs (&U, nvar);
  for (ivar = 0; ivar < nvar; ivar++)
    for (i = 0; i < n1; i++)
      for (j = 0; j < n2; j++)
        for (k = 0; k < n3; k++)
        {
          i3D = Index(ivar,i,j,k,1,n1,n2,n3);

          al = Pih * (2 * i + 1) / n1;
          A = -cos (al);
          be = Pih * (2 * j + 1) / n2;
          B = -cos (be);
          phi = 2. * Pi * k / n3;

          /* Calculation of (X,R)*/
          AB_To_XR (nvar, A, B, &X, &R, U);
          /* Calculation of (x,r)*/
          C_To_c (nvar, X, R, &(s_x[i3D]), &r, U);
          /* Calculation of (y,z)*/
          rx3_To_xyz (nvar, s_x[i3D], r, phi, &(s_y[i3D]), &(s_z[i3D]), U);
        }
  Set_Initial_Guess_for_u(cctkGH, n1*n2*n3, v.d0, s_x, s_y, s_z);
  for (ivar = 0; ivar < nvar; ivar++)
    for (i = 0; i < n1; i++)
      for (j = 0; j < n2; j++)
        for (k = 0; k < n3; k++)
        {
          indx = Index(ivar,i,j,k,1,n1,n2,n3);
          v.d0[indx]/=(-cos(Pih * (2 * i + 1) / n1)-1.0);
        }
  Derivatives_AB3 (nvar, n1, n2, n3, v);
  if (do_initial_debug_output && CCTK_MyProc(cctkGH) == 0)
  {
    debug_file=fopen("initial.dat", "w");
    assert(debug_file);
    for (ivar = 0; ivar < nvar; ivar++)
      for (i = 0; i < n1; i++)
        for (j = 0; j < n2; j++)
        {
          al = Pih * (2 * i + 1) / n1;
          A = -cos (al);
          Am1 = A -1.0;
          be = Pih * (2 * j + 1) / n2;
          B = -cos (be);
          phi = 0.0;
          indx = Index(ivar,i,j,0,1,n1,n2,n3);
          U.d0[0] = Am1 * v.d0[indx];        /* U*/
          U.d1[0] = v.d0[indx] + Am1 * v.d1[indx];        /* U_A*/
          U.d2[0] = Am1 * v.d2[indx];        /* U_B*/
          U.d3[0] = Am1 * v.d3[indx];        /* U_3*/
          U.d11[0] = 2 * v.d1[indx] + Am1 * v.d11[indx];        /* U_AA*/
          U.d12[0] = v.d2[indx] + Am1 * v.d12[indx];        /* U_AB*/
          U.d13[0] = v.d3[indx] + Am1 * v.d13[indx];        /* U_AB*/
          U.d22[0] = Am1 * v.d22[indx];        /* U_BB*/
          U.d23[0] = Am1 * v.d23[indx];        /* U_B3*/
          U.d33[0] = Am1 * v.d33[indx];        /* U_33*/
        /* Calculation of (X,R)*/
        AB_To_XR (nvar, A, B, &X, &R, U);
        /* Calculation of (x,r)*/
        C_To_c (nvar, X, R, &(s_x[indx]), &r, U);
        /* Calculation of (y,z)*/
        rx3_To_xyz (nvar, s_x[i3D], r, phi, &(s_y[indx]), &(s_z[indx]), U);
        fprintf(debug_file,
                "%.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g "
                "%.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g\n",
                (double)s_x[indx], (double)s_y[indx],
                (double)A,(double)B,
                (double)U.d0[0],
                (double)(-cos(Pih * (2 * i + 1) / n1)-1.0),
                (double)U.d1[0],
                (double)U.d2[0],
                (double)U.d3[0],
                (double)U.d11[0],
                (double)U.d22[0],
                (double)U.d33[0],
                (double)v.d0[indx],
                (double)v.d1[indx],
                (double)v.d2[indx],
                (double)v.d3[indx],
                (double)v.d11[indx],
                (double)v.d22[indx],
                (double)v.d33[indx]
                );
        }
    fprintf(debug_file, "\n\n");
    for (i=n2-10; i<n2; i++)
    {
      CCTK_REAL d;
      indx = Index(0,0,i,0,1,n1,n2,n3);
      d = PunctIntPolAtArbitPosition(0, nvar, n1, n2, n3, v,
              s_x[indx], 0.0, 0.0);
      fprintf(debug_file, "%.16g %.16g\n",
                (double)s_x[indx], (double)d);
    }
    fprintf(debug_file, "\n\n");
    for (i=n2-10; i<n2-1; i++)
    {
      CCTK_REAL d;
      int ip= Index(0,0,i+1,0,1,n1,n2,n3);
      indx = Index(0,0,i,0,1,n1,n2,n3);
      for (j=-10; j<10; j++)
      {
        d = PunctIntPolAtArbitPosition(0, nvar, n1, n2, n3, v,
                s_x[indx]+(s_x[ip]-s_x[indx])*j/10,
                0.0, 0.0);
        fprintf(debug_file, "%.16g %.16g\n",
                (double)(s_x[indx]+(s_x[ip]-s_x[indx])*j/10), (double)d);
      }
    }
    fprintf(debug_file, "\n\n");
    for (i = 0; i < n1; i++)
      for (j = 0; j < n2; j++)
      {
        X = 2*(2.0*i/n1-1.0);
        R = 2*(1.0*j/n2);
        if (X*X+R*R > 1.0)
        {
          C_To_c (nvar, X, R, &(s_x[indx]), &r, U);
          rx3_To_xyz (nvar, s_x[i3D], r, phi, &(s_y[indx]), &(s_z[indx]), U);
          *U.d0  = s_x[indx]*s_x[indx];
          *U.d1  = 2*s_x[indx];
          *U.d2  = 0.0;
          *U.d3 = 0.0;
          *U.d11 = 2.0;
          *U.d22 = 0.0;
          *U.d33 = *U.d12 = *U.d23 = *U.d13 = 0.0;
          C_To_c (nvar, X, R, &(s_x[indx]), &r, U);
          fprintf(debug_file,
                  "%.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g %.16g\n",
                  (double)s_x[indx], (double)r, (double)X, (double)R, (double)U.d0[0],
                  (double)U.d1[0],
                  (double)U.d2[0],
                  (double)U.d3[0],
                  (double)U.d11[0],
                  (double)U.d22[0],
                  (double)U.d33[0]);
        }
      }
    fclose(debug_file);
  }
  free(s_z);
  free(s_y);
  free(s_x);
  free_derivs (&U, nvar);
  /*exit(0);*/
}

static CCTK_REAL
evaluate_psi_at_point(CCTK_REAL xx, CCTK_REAL yy, CCTK_REAL zz)
{
  DECLARE_CCTK_PARAMETERS;

  if (!tp_solved) {
    CCTK_WARN(0, "TwoPunctures metric requested before the solve completed.");
    return NAN;
  }

  if (swap_xz) {
    SWAP(xx, zz);
  }

  CCTK_REAL r_plus = sqrt(pow(xx - par_b, 2) + pow(yy, 2) + pow(zz, 2));
  CCTK_REAL r_minus = sqrt(pow(xx + par_b, 2) + pow(yy, 2) + pow(zz, 2));

  CCTK_REAL U;
  if (CCTK_EQUALS(grid_setup_method, "evaluation")) {
    U = PunctIntPolAtArbitPositionFast(0, tp_nvar, tp_n1, tp_n2, tp_n3, tp_cf_v, xx, yy, zz);
  } else {
    U = PunctTaylorExpandAtArbitPosition(0, tp_nvar, tp_n1, tp_n2, tp_n3, tp_v, xx, yy, zz);
  }

  r_plus = pow(pow(r_plus, 4) + pow(TP_epsilon, 4), 0.25);
  r_minus = pow(pow(r_minus, 4) + pow(TP_epsilon, 4), 0.25);
  if (r_plus < TP_Tiny) {
    r_plus = TP_Tiny;
  }
  if (r_minus < TP_Tiny) {
    r_minus = TP_Tiny;
  }

  CCTK_REAL psi1 = 1 + 0.5 * par_m_plus / r_plus + 0.5 * par_m_minus / r_minus + U;

#define EXTEND(M, r) \
  (M * (3. / 8 * pow(r, 4) / pow(TP_Extend_Radius, 5) - \
        5. / 4 * pow(r, 2) / pow(TP_Extend_Radius, 3) + \
        15. / 8 / TP_Extend_Radius))
  if (r_plus < TP_Extend_Radius) {
    psi1 = 1 + 0.5 * EXTEND(par_m_plus, r_plus) + 0.5 * par_m_minus / r_minus + U;
  }
  if (r_minus < TP_Extend_Radius) {
    psi1 = 1 + 0.5 * EXTEND(par_m_minus, r_minus) + 0.5 * par_m_plus / r_plus + U;
  }

  CCTK_REAL static_psi = 1.0;
  if (CCTK_EQUALS(metric_type, "static conformal")) {
    CCTK_REAL p = 1.0;
    CCTK_REAL xp, yp, zp, rp, ir;
    CCTK_REAL s1;

    xp = xx - par_b;
    yp = yy;
    zp = zz;
    rp = sqrt(xp * xp + yp * yp + zp * zp);
    rp = pow(pow(rp, 4) + pow(TP_epsilon, 4), 0.25);
    if (rp < TP_Tiny) {
      rp = TP_Tiny;
    }
    ir = 1.0 / rp;
    if (rp < TP_Extend_Radius) {
      ir = EXTEND(1., rp);
    }
    s1 = 0.5 * par_m_plus * ir;
    p += s1;

    xp = xx + par_b;
    yp = yy;
    zp = zz;
    rp = sqrt(xp * xp + yp * yp + zp * zp);
    rp = pow(pow(rp, 4) + pow(TP_epsilon, 4), 0.25);
    if (rp < TP_Tiny) {
      rp = TP_Tiny;
    }
    ir = 1.0 / rp;
    if (rp < TP_Extend_Radius) {
      ir = EXTEND(1., rp);
    }
    s1 = 0.5 * par_m_minus * ir;
    p += s1;

    static_psi = p;
  }

  return pow(psi1 / static_psi, 4);
}

CCTK_REAL
TwoPunctures_EvaluatePsiAtPoint(CCTK_POINTER_TO_CONST cctkGH,
                                CCTK_REAL x,
                                CCTK_REAL y,
                                CCTK_REAL z)
{
  DECLARE_CCTK_PARAMETERS;
  (void) cctkGH;
  return evaluate_psi_at_point(x - center_offset[0],
                                      y - center_offset[1],
                                      z - center_offset[2]);
}

/* -------------------------------------------------------------------*/
void TwoPunctures(CCTK_ARGUMENTS);
void
TwoPunctures (CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS_TwoPunctures;
  DECLARE_CCTK_PARAMETERS;

  * mp = par_m_plus;
  * mm = par_m_minus;

  enum GRID_SETUP_METHOD { GSM_Taylor_expansion, GSM_evaluation };
  enum GRID_SETUP_METHOD gsm;

  int antisymmetric_lapse, averaged_lapse, pmn_lapse, brownsville_lapse;

  int const nvar = use_uav_proca_source && solve_momentum_constraint ? 4 : 1;
  int const n1 = npoints_A, n2 = npoints_B, n3 = npoints_phi;

  int imin[3], imax[3];
  int const ntotal = n1 * n2 * n3 * nvar;
#if 0
  int percent10 = 0;
#endif
  static CCTK_REAL *F = NULL;
  static CCTK_REAL *cf_lw[6] = {NULL, NULL, NULL, NULL, NULL, NULL};
  static derivs u, v, cf_v;
  CCTK_REAL admMass;

  if (! F) {
    CCTK_REAL up, um;
    const int single_mass_target = !give_bare_mass && use_uav_proca_source &&
                                   par_m_minus == 0 && target_M_minus == 0;
    /* Solve only when called for the first time */
    F = dvector (0, ntotal - 1);
    allocate_derivs (&u, ntotal);
    allocate_derivs (&v, ntotal);
    allocate_derivs (&cf_v, ntotal);

    if (nvar == 4 && use_external_initial_guess)
      CCTK_WARN(0, "The Proca momentum solve does not support an external initial guess.");

    if (use_uav_proca_source) {
      CCTK_INFO(nvar == 4 ? "Solving Hamiltonian and momentum constraints with Proca matter" :
                            "Solving puncture Hamiltonian constraint with Proca matter");
    } else if (use_sources) {
      CCTK_INFO ("Solving puncture equation for BH-NS/NS-NS system");
    } else {
      CCTK_INFO ("Solving puncture equation for BH-BH system");
    }
    CCTK_VInfo (CCTK_THORNSTRING, "b = %g", par_b);
    
    /* initialise to 0 */
    for (int j = 0; j < ntotal; j++)
    {
      cf_v.d0[j] = 0.0;
      cf_v.d1[j] = 0.0;
      cf_v.d2[j] = 0.0;
      cf_v.d3[j] = 0.0;
      cf_v.d11[j] = 0.0;
      cf_v.d12[j] = 0.0;
      cf_v.d13[j] = 0.0;
      cf_v.d22[j] = 0.0;
      cf_v.d23[j] = 0.0;
      cf_v.d33[j] = 0.0;
      v.d0[j] = 0.0;
      v.d1[j] = 0.0;
      v.d2[j] = 0.0;
      v.d3[j] = 0.0;
      v.d11[j] = 0.0;
      v.d12[j] = 0.0;
      v.d13[j] = 0.0;
      v.d22[j] = 0.0;
      v.d23[j] = 0.0;
      v.d33[j] = 0.0;
    }
    /* call for external initial guess */
    if (use_external_initial_guess)
    {
      set_initial_guess(cctkGH, v);
    }

    /* If bare masses are not given, iteratively solve for them given the 
       target ADM masses target_M_plus and target_M_minus and with initial 
       guesses given by par_m_plus and par_m_minus. */
    if(!(give_bare_mass)) {
      CCTK_REAL tmp, mp_adm_err, mm_adm_err;
      char valbuf[100];
      int mass_trials = 0;

      CCTK_REAL M_p = target_M_plus;
      CCTK_REAL M_m = target_M_minus;

      CCTK_VInfo (CCTK_THORNSTRING, "Attempting to find bare masses.");
      CCTK_VInfo (CCTK_THORNSTRING, "Target ADM masses: M_p=%g and M_m=%g",
                  (double) M_p, (double) M_m);
      CCTK_VInfo (CCTK_THORNSTRING, "ADM mass tolerance: %g", (double) adm_tol);

      /* Loop until both ADM masses are within adm_tol of their target */
      do {
        CCTK_VInfo (CCTK_THORNSTRING, "Bare masses: mp=%.15g, mm=%.15g",
                    (double)*mp, (double)*mm);
        Newton (cctkGH, nvar, n1, n2, n3, v, Newton_tol,
                single_mass_target ? Newton_maxit : 1);

        F_of_v (cctkGH, nvar, n1, n2, n3, v, F, u);

        up = PunctIntPolAtArbitPosition(0, nvar, n1, n2, n3, v, par_b, 0., 0.);
        um = PunctIntPolAtArbitPosition(0, nvar, n1, n2, n3, v,-par_b, 0., 0.);

        /* Calculate the ADM masses from the current bare mass guess */
        *mp_adm = (1 + up) * *mp + *mp * *mm / (4. * par_b);
        *mm_adm = (1 + um) * *mm + *mp * *mm / (4. * par_b);

        /* Check how far the current ADM masses are from the target */
        mp_adm_err = fabs(M_p-*mp_adm);
        mm_adm_err = fabs(M_m-*mm_adm);
        CCTK_VInfo (CCTK_THORNSTRING, "ADM mass error: M_p_err=%.15g, M_m_err=%.15g",
                    (double)mp_adm_err, (double)mm_adm_err);
        
        /* Invert the ADM mass equation and update the bare mass guess so that
           it gives the correct target ADM masses */
        if (single_mass_target) {
          /* M_plus = mp*(1+up). Keep mm exactly zero and retain the
             solved fields at the accepted mass, not at a new guess. */
          if (!isfinite(mp_adm_err) || !(1 + up > 0))
            CCTK_WARN(0, "Invalid puncture mass during Proca ADM targeting.");
          if (mp_adm_err <= adm_tol) break;
          if (++mass_trials >= 64)
            CCTK_VError(__LINE__, __FILE__, CCTK_THORNSTRING,
                        "Could not reach target_M_plus=%.17g; last mass %.17g (adm_tol %.3g)",
                        (double)M_p, (double)*mp_adm, (double)adm_tol);
          *mp = M_p / (1 + up);
          snprintf(valbuf, sizeof valbuf, "%.17g", (double)*mp);
          if (CCTK_ParameterSet("par_m_plus", "TwoPunctures", valbuf) != 0)
            CCTK_WARN(0, "Could not set par_m_plus during Proca ADM targeting.");
          continue;
        }
        tmp = -4*par_b*( 1 + um + up + um*up ) + 
                sqrt(16*par_b*M_m*(1 + um)*(1 + up) + 
                  pow(-M_m + M_p + 4*par_b*(1 + um)*(1 + up),2));
        *mp = (tmp + M_p - M_m)/(2.*(1 + up));
        *mm = (tmp - M_p + M_m)/(2.*(1 + um));
        
        /* Set the par_m_plus and par_m_minus parameters */
        sprintf (valbuf,"%.17g", (double) *mp);
        CCTK_ParameterSet ("par_m_plus", "TwoPunctures", valbuf);
        
        sprintf (valbuf,"%.17g", (double) *mm);
        CCTK_ParameterSet ("par_m_minus", "TwoPunctures", valbuf);
        
      } while ( (mp_adm_err > adm_tol) ||
                (mm_adm_err > adm_tol) );
                
      CCTK_VInfo (CCTK_THORNSTRING, "Found bare masses.");
    }

    if (!single_mass_target)
      Newton (cctkGH, nvar, n1, n2, n3, v, Newton_tol, Newton_maxit);
 
    F_of_v (cctkGH, nvar, n1, n2, n3, v, F, u);

    if (use_uav_proca_source) {
      CCTK_REAL residual = 0, momentum_residual = 0;
      for (int j = 0; j < ntotal; ++j) {
        if (!isfinite(F[j])) { residual = INFINITY; break; }
        if (fabs(F[j]) > residual) residual = fabs(F[j]);
        if (nvar == 4 && j % nvar && fabs(F[j]) > momentum_residual) momentum_residual = fabs(F[j]);
      }
      CCTK_VInfo(CCTK_THORNSTRING, "Proca constraint spectral residual: %.12g (momentum %.12g)",
                 (double)residual, (double)momentum_residual);
      if (!isfinite(residual) || residual > Newton_tol)
        CCTK_VError(__LINE__, __FILE__, CCTK_THORNSTRING,
                    "Proca constraint solve failed: residual %.12g exceeds tolerance %.12g",
                    (double)residual, (double)Newton_tol);
    }

    SpecCoef(n1, n2, n3, nvar, v.d0, cf_v.d0);

    if (nvar == 4) {
      /* Spectrally interpolate the six Cartesian components of (LW)_ij
       * independently.  As with u, factor out A-1 at infinity. */
      const int npoints = n1*n2*n3;
      CCTK_REAL *work = dvector(0, npoints-1);
      for (int component = 0; component < 6; ++component) {
        cf_lw[component] = dvector(0, npoints-1);
        for (int i = 0; i < n1; ++i) for (int j = 0; j < n2; ++j)
          for (int k = 0; k < n3; ++k) {
            const int a = Index(1,i,j,k,nvar,n1,n2,n3);
            const int b = Index(2,i,j,k,nvar,n1,n2,n3);
            const int c = Index(3,i,j,k,nvar,n1,n2,n3);
            const CCTK_REAL div = u.d1[a]+u.d2[b]+u.d3[c];
            CCTK_REAL lw;
            switch (component) {
              case 0: lw = 2*u.d1[a]-2*div/3; break;
              case 1: lw = u.d2[a]+u.d1[b]; break;
              case 2: lw = u.d3[a]+u.d1[c]; break;
              case 3: lw = 2*u.d2[b]-2*div/3; break;
              case 4: lw = u.d3[b]+u.d2[c]; break;
              default: lw = 2*u.d3[c]-2*div/3; break;
            }
            const CCTK_REAL Am1 = -cos(Pih*(2*i+1)/n1)-1;
            work[Index(0,i,j,k,1,n1,n2,n3)] = lw/Am1;
          }
        SpecCoef(n1, n2, n3, 1, work, cf_lw[component]);
      }
      free_dvector(work, 0, npoints-1);
    }

  tp_v = v;
  tp_cf_v = cf_v;
  tp_n1 = n1;
  tp_n2 = n2;
  tp_n3 = n3;
  tp_nvar = nvar;
  tp_solved = 1;

    CCTK_VInfo (CCTK_THORNSTRING,
		  "The two puncture masses are mp=%.17g and mm=%.17g",
                (double) *mp, (double) *mm);

    up = PunctIntPolAtArbitPosition(0, nvar, n1, n2, n3, v, par_b, 0., 0.);
    um = PunctIntPolAtArbitPosition(0, nvar, n1, n2, n3, v,-par_b, 0., 0.);

    /* Calculate the ADM masses from the current bare mass guess */
    *mp_adm = (1 + up) * *mp + *mp * *mm / (4. * par_b);
    *mm_adm = (1 + um) * *mm + *mp * *mm / (4. * par_b);

    if (single_mass_target && !(fabs(*mp_adm - target_M_plus) <= adm_tol))
      CCTK_WARN(0, "Final puncture ADM mass is outside adm_tol.");
    CCTK_VInfo (CCTK_THORNSTRING, "Puncture 1 ADM mass is %.17g", (double) *mp_adm);
    CCTK_VInfo (CCTK_THORNSTRING, "Puncture 2 ADM mass is %g", (double) *mm_adm);

    /* print out ADM mass, eq.: \Delta M_ADM=2*r*u=4*b*V for A=1,B=0,phi=0 */
    admMass = (*mp + *mm
               - 4*par_b*PunctEvalAtArbitPosition(v.d0, 0, 1, 0, 0, nvar, n1, n2, n3));
    CCTK_VInfo (CCTK_THORNSTRING, "The total ADM mass is %g", (double) admMass);
    *E = admMass;

    /*
      Run this in Mathematica (version 8 or later) with
        math -script <file>

      Needs["SymbolicC`"];
      co = Table["center_offset[" <> ToString[i] <> "]", {i, 0, 2}];
      r1 = co + {"par_b", 0, 0};
      r2 = co + {-"par_b", 0, 0};
      {p1, p2} = Table["par_P_" <> bh <> "[" <> ToString[i] <> "]", {bh, {"plus", "minus"}}, {i, 0, 2}];
      {s1, s2} = Table["par_S_" <> bh <> "[" <> ToString[i] <> "]", {bh, {"plus", "minus"}}, {i, 0, 2}];

      J = Cross[r1, p1] + Cross[r2, p2] + s1 + s2;

      JVar = Table["*J" <> ToString[i], {i, 1, 3}];
      Print[OutputForm@StringReplace[
        ToCCodeString@MapThread[CAssign[#1, CExpression[#2]] &, {JVar, J}], 
        "\"" -> ""]];
     */

    *J1 = -(center_offset[2]*par_P_minus[1]) + center_offset[1]*par_P_minus[2] - center_offset[2]*par_P_plus[1] + center_offset[1]*par_P_plus[2] + par_S_minus[0] + par_S_plus[0];
    *J2 = center_offset[2]*par_P_minus[0] - center_offset[0]*par_P_minus[2] + par_b*par_P_minus[2] + center_offset[2]*par_P_plus[0] - center_offset[0]*par_P_plus[2] - par_b*par_P_plus[2] + par_S_minus[1] + par_S_plus[1];
    *J3 = -(center_offset[1]*par_P_minus[0]) + center_offset[0]*par_P_minus[1] - par_b*par_P_minus[1] - center_offset[1]*par_P_plus[0] + center_offset[0]*par_P_plus[1] + par_b*par_P_plus[1] + par_S_minus[2] + par_S_plus[2];
  }

  if (CCTK_EQUALS(grid_setup_method, "Taylor expansion"))
  {
    gsm = GSM_Taylor_expansion;
  }
  else if (CCTK_EQUALS(grid_setup_method, "evaluation"))
  {
    gsm = GSM_evaluation;
  }
  else
  {
    CCTK_WARN (0, "internal error");
  }

  antisymmetric_lapse = CCTK_EQUALS(initial_lapse, "twopunctures-antisymmetric");
  averaged_lapse = CCTK_EQUALS(initial_lapse, "twopunctures-averaged");
	pmn_lapse = CCTK_EQUALS(initial_lapse, "psi^n");
  if (pmn_lapse)
		CCTK_VInfo(CCTK_THORNSTRING, "Setting initial lapse to psi^%f profile.",
               (double)initial_lapse_psi_exponent);
  brownsville_lapse = CCTK_EQUALS(initial_lapse, "brownsville");
  if (brownsville_lapse)
    CCTK_VInfo(CCTK_THORNSTRING, 
               "Setting initial lapse to a Brownsville-style profile "
               "with exp %f.",
               (double)initial_lapse_psi_exponent);

  CCTK_INFO ("Interpolating result");
  if (CCTK_EQUALS(metric_type, "static conformal")) {
    if (CCTK_EQUALS(conformal_storage, "factor")) {
      *conformal_state = 1;
    } else if (CCTK_EQUALS(conformal_storage, "factor+derivs")) {
      *conformal_state = 2;
    } else if (CCTK_EQUALS(conformal_storage, "factor+derivs+2nd derivs")) {
      *conformal_state = 3;
    }
  } else {
    *conformal_state = 0;
  }

  for (int d = 0; d < 3; ++ d)
  {
    /*
    imin[d] = 0           + (cctk_bbox[2*d  ] ? 0 : cctk_nghostzones[d]);
    imax[d] = cctk_lsh[d] - (cctk_bbox[2*d+1] ? 0 : cctk_nghostzones[d]);
    */
    imin[d] = 0;
    imax[d] = cctk_lsh[d];
  }

#pragma omp parallel for
  for (int k = imin[2]; k < imax[2]; ++k)
  {
    for (int j = imin[1]; j < imax[1]; ++j)
    {
      for (int i = imin[0]; i < imax[0]; ++i)
      {
#if 0
        /* We can't output this when running in parallel */
        if (percent10 != 10*(i+j*cctk_lsh[0]+k*cctk_lsh[0]*cctk_lsh[1]) /
                            (cctk_lsh[0] * cctk_lsh[1] * cctk_lsh[2]))
        {
            percent10 = 10*(i+j*cctk_lsh[0]+k*cctk_lsh[0]*cctk_lsh[1]) /
                           (cctk_lsh[0] * cctk_lsh[1] * cctk_lsh[2]);
            CCTK_VInfo(CCTK_THORNSTRING, "%3d%% done", percent10*10);
        }
#endif

        const int ind = CCTK_GFINDEX3D (cctkGH, i, j, k);

        CCTK_REAL xx, yy, zz;
        xx = x[ind] - center_offset[0];
        yy = y[ind] - center_offset[1];
        zz = z[ind] - center_offset[2];

        /* We implement swapping the x and z coordinates as follows.
           The bulk of the code that performs the actual calculations
           is unchanged.  This code looks only at local variables.
           Before the bulk --i.e., here-- we swap all x and z tensor
           components, and after the code --i.e., at the end of this
           main loop-- we swap everything back.  */
        if (swap_xz) {
          /* Swap the x and z coordinates */
          SWAP (xx, zz);
        }

        CCTK_REAL r_plus
          = sqrt(pow(xx - par_b, 2) + pow(yy, 2) + pow(zz, 2));
        CCTK_REAL r_minus
          = sqrt(pow(xx + par_b, 2) + pow(yy, 2) + pow(zz, 2));

        CCTK_REAL U;
        switch (gsm)
        {
        case GSM_Taylor_expansion:
          U = PunctTaylorExpandAtArbitPosition
            (0, nvar, n1, n2, n3, v, xx, yy, zz);
          break;
        case GSM_evaluation:
          U = PunctIntPolAtArbitPositionFast(0, nvar, n1, n2, n3, cf_v, xx, yy, zz);
          break;
        default:
          assert (0);
        }
        r_plus = pow (pow (r_plus, 4) + pow (TP_epsilon, 4), 0.25);
        r_minus = pow (pow (r_minus, 4) + pow (TP_epsilon, 4), 0.25);
        if (r_plus < TP_Tiny)
            r_plus = TP_Tiny;
        if (r_minus < TP_Tiny)
            r_minus = TP_Tiny;
        CCTK_REAL psi1 = 1
          + 0.5 * *mp / r_plus
          + 0.5 * *mm / r_minus + U;
#define EXTEND(M,r) \
          ( M * (3./8 * pow(r, 4) / pow(TP_Extend_Radius, 5) - \
                 5./4 * pow(r, 2) / pow(TP_Extend_Radius, 3) + \
                 15./8 / TP_Extend_Radius))
        if (r_plus < TP_Extend_Radius) {
          psi1 = 1
             + 0.5 * EXTEND(*mp,r_plus)
             + 0.5 * *mm / r_minus + U;
        }
        if (r_minus < TP_Extend_Radius) {
          psi1 = 1
             + 0.5 * EXTEND(*mm,r_minus)
             + 0.5 * *mp / r_plus + U;
        }
        CCTK_REAL static_psi = 1;
        
        CCTK_REAL Aij[3][3];
        BY_Aijofxyz (xx, yy, zz, Aij);
        if (nvar == 4) {
          CCTK_REAL lw[6];
          const CCTK_REAL scale = fmax(1.0, fabs(par_b));
          const CCTK_REAL focus_distance = sqrt((xx+par_b)*(xx+par_b)+yy*yy+zz*zz);
          const int at_empty_focus = par_m_minus == 0 && focus_distance < 1.e-10*scale;
          const CCTK_REAL h = fmax(1.e-6*scale, 0.5*fmin(CCTK_DELTA_SPACE(0),
                                     fmin(CCTK_DELTA_SPACE(1), CCTK_DELTA_SPACE(2))));
          for (int component = 0; component < 6; ++component) {
            lw[component] = interpolate_lw_component(cf_lw[component], n1, n2, n3,
                                                       xx, yy, zz, at_empty_focus, h);
          }
          Aij[0][0] += lw[0]; Aij[0][1] += lw[1]; Aij[0][2] += lw[2];
          Aij[1][0] += lw[1]; Aij[1][1] += lw[3]; Aij[1][2] += lw[4];
          Aij[2][0] += lw[2]; Aij[2][1] += lw[4]; Aij[2][2] += lw[5];
        }

        CCTK_REAL old_alp=1.0;
        if (multiply_old_lapse)
            old_alp = alp[ind];

        if ((*conformal_state > 0) || (pmn_lapse) || (brownsville_lapse)) {

          CCTK_REAL xp, yp, zp, rp, ir;
          CCTK_REAL s1, s3, s5;
          CCTK_REAL p, px, py, pz, pxx, pxy, pxz, pyy, pyz, pzz;
          p = 1.0;
          px = py = pz = 0.0;
          pxx = pxy = pxz = 0.0;
          pyy = pyz = pzz = 0.0;

          /* first puncture */
          xp = xx - par_b;
          yp = yy;
          zp = zz;
          rp = sqrt (xp*xp + yp*yp + zp*zp);
          rp = pow (pow (rp, 4) + pow (TP_epsilon, 4), 0.25);
          if (rp < TP_Tiny)
              rp = TP_Tiny;
          ir = 1.0/rp;

          if (rp < TP_Extend_Radius) {
            ir = EXTEND(1., rp);
          }

          s1 = 0.5* *mp *ir;
          s3 = -s1*ir*ir;
          s5 = -3.0*s3*ir*ir;

          p += s1;

          px += xp*s3;
          py += yp*s3;
          pz += zp*s3;

          pxx += xp*xp*s5 + s3;
          pxy += xp*yp*s5;
          pxz += xp*zp*s5;
          pyy += yp*yp*s5 + s3;
          pyz += yp*zp*s5;
          pzz += zp*zp*s5 + s3;

          /* second puncture */
          xp = xx + par_b;
          yp = yy;
          zp = zz;
          rp = sqrt (xp*xp + yp*yp + zp*zp);
          rp = pow (pow (rp, 4) + pow (TP_epsilon, 4), 0.25);
          if (rp < TP_Tiny)
              rp = TP_Tiny;
          ir = 1.0/rp;

          if (rp < TP_Extend_Radius) {
            ir = EXTEND(1., rp);
          }

          s1 = 0.5* *mm *ir;
          s3 = -s1*ir*ir;
          s5 = -3.0*s3*ir*ir;

          p += s1;

          px += xp*s3;
          py += yp*s3;
          pz += zp*s3;

          pxx += xp*xp*s5 + s3;
          pxy += xp*yp*s5;
          pxz += xp*zp*s5;
          pyy += yp*yp*s5 + s3;
          pyz += yp*zp*s5;
          pzz += zp*zp*s5 + s3;

          if (*conformal_state >= 1) {
            static_psi = p;
            psi[ind] = static_psi;
          }
          if (*conformal_state >= 2) {
            psix[ind] = px / static_psi;
            psiy[ind] = py / static_psi;
            psiz[ind] = pz / static_psi;
          }
          if (*conformal_state >= 3) {
            psixx[ind] = pxx / static_psi;
            psixy[ind] = pxy / static_psi;
            psixz[ind] = pxz / static_psi;
            psiyy[ind] = pyy / static_psi;
            psiyz[ind] = pyz / static_psi;
            psizz[ind] = pzz / static_psi;
          }

          if (pmn_lapse)
            alp[ind] = pow(p, initial_lapse_psi_exponent);
          if (brownsville_lapse)
            alp[ind] = 2.0/(1.0+pow(p, initial_lapse_psi_exponent));

        } /* if conformal-state > 0 */
          
        puncture_u[ind] = U;

        gxx[ind] = pow (psi1 / static_psi, 4);
        gxy[ind] = 0;
        gxz[ind] = 0;
        gyy[ind] = pow (psi1 / static_psi, 4);
        gyz[ind] = 0;
        gzz[ind] = pow (psi1 / static_psi, 4);

        kxx[ind] = Aij[0][0] / pow(psi1, 2);
        kxy[ind] = Aij[0][1] / pow(psi1, 2);
        kxz[ind] = Aij[0][2] / pow(psi1, 2);
        kyy[ind] = Aij[1][1] / pow(psi1, 2);
        kyz[ind] = Aij[1][2] / pow(psi1, 2);
        kzz[ind] = Aij[2][2] / pow(psi1, 2);

        if (antisymmetric_lapse || averaged_lapse) {
          alp[ind] =
            ((1.0 -0.5* *mp /r_plus -0.5* *mm/r_minus)
            /(1.0 +0.5* *mp /r_plus +0.5* *mm/r_minus));

          if (r_plus < TP_Extend_Radius) {
            alp[ind] =
              ((1.0 -0.5*EXTEND(*mp, r_plus) -0.5* *mm/r_minus)
              /(1.0 +0.5*EXTEND(*mp, r_plus) +0.5* *mm/r_minus));
          }
          if (r_minus < TP_Extend_Radius) {
            alp[ind] =
              ((1.0 -0.5*EXTEND(*mm, r_minus) -0.5* *mp/r_plus)
              /(1.0 +0.5*EXTEND(*mp, r_minus) +0.5* *mp/r_plus));
          }
          
          if (averaged_lapse) {
            alp[ind] = 0.5 * (1.0 + alp[ind]);
          }
        }
        if (multiply_old_lapse)
          alp[ind] *= old_alp;

        if (swap_xz) {
          /* Swap the x and z components of all tensors */
          if (*conformal_state >= 2) {
            SWAP (psix[ind], psiz[ind]);
          }
          if (*conformal_state >= 3) {
            SWAP (psixx[ind], psizz[ind]);
            SWAP (psixy[ind], psiyz[ind]);
          }
          SWAP (gxx[ind], gzz[ind]);
          SWAP (gxy[ind], gyz[ind]);
          SWAP (kxx[ind], kzz[ind]);
          SWAP (kxy[ind], kyz[ind]);
        } /* if swap_xz */

      } /* for i */
    }   /* for j */
  }     /* for k */

  if (use_sources && rescale_sources)
  {
    Rescale_Sources(cctkGH,
                    cctk_lsh[0]*cctk_lsh[1]*cctk_lsh[2],
                    x, y, z,
                    (*conformal_state > 0) ? psi : NULL,
                    gxx, gyy, gzz,
                    gxy, gxz, gyz);
  }

  if (0) {
    /* Keep the result around for the next time */
    free_dvector (F, 0, ntotal - 1);
    free_derivs (&u, ntotal);
    free_derivs (&v, ntotal);
    free_derivs (&cf_v, ntotal);
  }
}

