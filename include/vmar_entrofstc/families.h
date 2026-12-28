#ifndef VMAR_ENTROFSTC_FAMILIES_H
#define VMAR_ENTROFSTC_FAMILIES_H
#include "vmar_entrofstc/modelfstc.h"
#include <vmar_modelfstc/family.h>
/* Gather members of a stock family in declaration order; returns group
   indices in provider family coordinates via caller-supplied dimension axis. */
ef_status ef_mf_family(const mf_compiled *model,const char *base,size_t axis,
 const double *states,size_t state_len,size_t steps,ef_report *report,
 const double *times,double *between,double *within,size_t group_count);
#endif
