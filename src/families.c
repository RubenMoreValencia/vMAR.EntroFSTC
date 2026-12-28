#include "vmar_entrofstc/families.h"
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
ef_status ef_mf_family(const mf_compiled *m,const char *base,size_t axis,
 const double *x,size_t len,size_t steps,ef_report *report,const double *t,
 double *between,double *within,size_t groups) {
 size_t stocks,flows;
 if(!m||!base||!x||!report||!t||!between||!within||!groups||steps<2||
    mf_balance_shape(m,&stocks,&flows)!=MF_OK||!stocks||
    steps>SIZE_MAX/stocks||len<steps*stocks) return EF_ARGUMENT;
 size_t count=0;
 for(size_t i=0;i<stocks;i++) {
  const char *id=mf_balance_stock_id(m,i);
  for(size_t j=0;j<mf_compiled_entity_count(m);j++) {
   const mf_entity_spec *e=mf_compiled_entity_at(m,j);
   mf_family_member f;
   if(e&&id&&!strcmp(id,e->id)&&mf_compiled_family_at(m,j,&f)==MF_OK&&
      !strcmp(f.base,base)&&axis<f.rank) {count++;break;}
  }
 }
 if(!count||steps>SIZE_MAX/count||steps*count>SIZE_MAX/sizeof(double)||
    count>SIZE_MAX/sizeof(size_t)) return EF_ARGUMENT;
 size_t *indices=malloc(count*sizeof(size_t)),*g=malloc(count*sizeof(size_t));
 double *z=malloc(steps*count*sizeof(double));
 if(!indices||!g||!z) {free(indices);free(g);free(z);return EF_MEMORY;}
 size_t k=0;
 for(size_t i=0;i<stocks;i++) {
  const char *id=mf_balance_stock_id(m,i);
  for(size_t j=0;j<mf_compiled_entity_count(m);j++) {
   const mf_entity_spec *e=mf_compiled_entity_at(m,j);mf_family_member f;
   if(e&&id&&!strcmp(id,e->id)&&mf_compiled_family_at(m,j,&f)==MF_OK&&
      !strcmp(f.base,base)&&axis<f.rank) {
    if(f.index[axis]>=groups) {free(indices);free(g);free(z);return EF_ARGUMENT;}
    indices[k]=i;g[k++]=f.index[axis];break;
   }
  }
 }
 for(size_t i=0;i<steps;i++) for(size_t j=0;j<count;j++) z[i*count+j]=x[i*stocks+indices[j]];
 ef_status st=ef_trajectory(t,steps,z,steps*count,count,report);
 /* Hierarchy at final sample, not time average. */
 if(st==EF_OK) st=ef_hierarchy(z+(steps-1)*count,g,count,groups,between,within);
 free(indices);free(g);free(z);return st;
}
