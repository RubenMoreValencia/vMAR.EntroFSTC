#include "vmar_entrofstc/modelfstc.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
ef_status ef_mf_trajectory(const mf_compiled *m,const char *const *ids,size_t n,
 const double *t,size_t steps,const double *x,size_t len,ef_report *out) {
 size_t stocks,flows;
 if(!m||!ids||!n||!x||!out||steps<2||n>SIZE_MAX/sizeof(size_t)||
    mf_balance_shape(m,&stocks,&flows)!=MF_OK||!stocks||steps>SIZE_MAX/stocks||
    len<steps*stocks||steps>SIZE_MAX/n||steps*n>SIZE_MAX/sizeof(double)) return EF_ARGUMENT;
 size_t *idx=malloc(n*sizeof(*idx));
 double *z=malloc(steps*n*sizeof(*z));
 if(!idx||!z) { free(idx);free(z);return EF_MEMORY; }
 for(size_t i=0;i<n;i++) {
  if(!ids[i]) { free(idx);free(z);return EF_ARGUMENT; }
  idx[i]=stocks;
  for(size_t j=0;j<stocks;j++) {
   const char *s=mf_balance_stock_id(m,j);
   if(s&&!strcmp(s,ids[i])) { idx[i]=j;break; }
  }
  if(idx[i]==stocks) { free(idx);free(z);return EF_ARGUMENT; }
  for(size_t j=0;j<i;j++) if(idx[j]==idx[i]) { free(idx);free(z);return EF_ARGUMENT; }
 }
 for(size_t k=0;k<steps;k++) for(size_t i=0;i<n;i++) z[k*n+i]=x[k*stocks+idx[i]];
 ef_status s=ef_trajectory(t,steps,z,steps*n,n,out);
 free(idx);free(z);return s;
}
