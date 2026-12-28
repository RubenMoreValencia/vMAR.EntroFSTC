#ifndef VMAR_ENTROFSTC_H
#define VMAR_ENTROFSTC_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { EF_OK=0, EF_ARGUMENT=1, EF_DOMAIN=2, EF_MEMORY=3, EF_INFINITE=4 } ef_status;
/* Nonnegative comparable quantities; all-zero is undefined. Natural logarithms. */
ef_status ef_shannon(const double *z,size_t n,double *entropy,double *normalized);
ef_status ef_kl(const double *z,const double *q,size_t n,double *divergence);
/* group[i] in [0,groups); disjoint partition. Hwithin is weighted. */
ef_status ef_hierarchy(const double *z,const size_t *group,size_t n,size_t groups,
 double *between,double *within);
/* Row-major time x compartment. Trapezoidal time average. */
typedef struct { double mean, normalized_mean, normalized_final, normalized_min; } ef_report;
ef_status ef_trajectory(const double *time,size_t steps,const double *z,
 size_t length,size_t compartments,ef_report *out);
/* Integrate nonnegative rates; caller supplies compatible units. */
ef_status ef_integrate_rate(const double *time,const double *rate,size_t n,double *total);
/* Conjugate flux-force products, physical units must be checked by caller.
   Negative total production is a domain error. */
ef_status ef_production(const double *flux,const double *force,size_t n,double *sigma);
#ifdef __cplusplus
}
#endif
#endif
