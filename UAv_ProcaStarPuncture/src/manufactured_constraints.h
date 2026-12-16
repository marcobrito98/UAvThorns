#ifndef UAV_MANUFACTURED_CONSTRAINTS_H
#define UAV_MANUFACTURED_CONSTRAINTS_H

#include "curved_constraints.h"

/* Test-only manufactured data.  The forcing is an artificial source, not a
 * Proca stress tensor, and the resulting fields are not physical initial data.
 * `curved` selects q_ij = exp(2 f) delta_ij instead of the flat metric. */
int ps_manufactured_background(const double x[3], int curved, double mu,
                               int prepare_operator, PSCurvedFreeData *data);
int ps_manufactured_exact(const double x[3], int curved,
                          PSCurvedUnknowns *solution, double forcing[4]);

#endif
