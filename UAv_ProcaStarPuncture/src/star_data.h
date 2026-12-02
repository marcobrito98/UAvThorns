#ifndef UAV_PROCA_STAR_DATA_H
#define UAV_PROCA_STAR_DATA_H

#include <stddef.h>

/* This module is independent of Cactus, so the file reader and the field
 * conventions can also be exercised in a small standalone test. */
typedef struct {
  size_t nr, nt;
  double dx, dt;
  double *values; /* theta-major: F1, F2, F0, H1, H2, V */
} PSStarTable;

typedef struct {
  double center[3], axis[3];
  double compactification, mu, omega, field_scale;
} PSStarParameters;

typedef struct {
  double a[3];       /* real spatial 1-form */
  double ebar[3];    /* imaginary electric vector density */
  double phibar;     /* imaginary scalar potential density */
  double curl_a[3];  /* real densitized magnetic vector */
  double curl_a2;    /* Euclidean norm squared of curl(a) */
  double f1, f2, f0;
} PSStarPoint;

/* Real and imaginary components of the conformal matter seed. */
typedef struct {
  double a[2][3], ebar[2][3], bbar[2][3], phibar[2];
} PSBoostPoint;

int ps_load(PSStarTable *table, const char *path, char *error, size_t error_size);
void ps_free(PSStarTable *table);
int ps_evaluate(const PSStarTable *table, const PSStarParameters *par,
                const double position[3], PSStarPoint *point);
int ps_evaluate_boosted(const PSStarTable *table, const PSStarParameters *par,
                        const double velocity[3], const double position[3],
                        PSBoostPoint *point);
void ps_boost_matter_terms(const PSBoostPoint *point, double mu, double psi,
                           double *source, double *derivative, double momentum[3]);
void ps_matter_terms(const PSStarPoint *point, double mu, double psi,
                     double *source, double *derivative);

#endif
