#include "vmar_entrofstc/entropy.h"
void ef_r_shannon(double *z,int *n,double *h,double *hn,int *status) {
 if(*n<1) { *status=EF_ARGUMENT;return; }
 *status=ef_shannon(z,(size_t)*n,h,hn);
}
