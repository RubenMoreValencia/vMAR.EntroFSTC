#ifndef VMAR_ENTROFSTC_MODELFSTC_H
#define VMAR_ENTROFSTC_MODELFSTC_H
#include "vmar_entrofstc/entropy.h"
#include <vmar_modelfstc/model.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Select stock IDs in caller order from a row-major full trajectory. */
ef_status ef_mf_trajectory(const mf_compiled *model,const char *const *ids,
 size_t count,const double *time,size_t steps,const double *states,
 size_t state_len,ef_report *out);
#ifdef __cplusplus
}
#endif
#endif
