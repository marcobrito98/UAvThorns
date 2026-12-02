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

/* -------------------------------------------------------------------*/
void
TwoPunctures_ParamCheck (CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;
  
  if (use_sources)
  {
    if (! CCTK_IsFunctionAliased ("Set_Rho_ADM"))
      CCTK_WARN (0, "Matter sources have been enabled, "
                 "but there is no aliased function for matter sources.");
  }
  if (use_uav_proca_source) {
    if (!CCTK_IsFunctionAliased("UAvPS_MatterSource"))
      CCTK_WARN(0, "The UAv Proca-star matter source provider is not active.");
    if (use_sources)
      CCTK_WARN(0, "The UAv Proca-star source cannot be combined with use_sources.");
    if (solve_momentum_constraint && !CCTK_IsFunctionAliased("UAvPS_MomentumSource"))
      CCTK_WARN(0, "The UAv Proca-star momentum source provider is not active.");
  }
}
