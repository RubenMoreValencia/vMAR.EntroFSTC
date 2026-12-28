#include "vmar_entrofstc/entropy.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do { if(!(x)) {fprintf(stderr,"failure line %d\n",__LINE__);return 1;} } while(0)
int main(void) {
 double z[]={1,1},q[]={0,1},h,hn;
 CHECK(ef_shannon(z,2,&h,&hn)==EF_OK && fabs(h-log(2))<1e-12 && fabs(hn-1)<1e-12);
 CHECK(ef_kl(z,q,2,&h)==EF_INFINITE && isinf(h));
 CHECK(ef_kl(z,z,2,&h)==EF_OK && fabs(h)<1e-12);
 double zero[]={0,0};CHECK(ef_shannon(zero,2,&h,&hn)==EF_DOMAIN);
 double v[]={1,1,1,1};size_t g[]={0,0,1,1};double b,w;
 CHECK(ef_hierarchy(v,g,4,2,&b,&w)==EF_OK);
 CHECK(fabs(b+w-log(4))<1e-12);
 double t[]={0,1,3},mat[]={1,1,2,0,1,1},total;
 ef_report r;CHECK(ef_trajectory(t,3,mat,6,2,&r)==EF_OK);
 CHECK(fabs(r.normalized_mean-.5)<1e-12 && r.normalized_min==0);
 double rate[]={1,2,3};
 CHECK(ef_integrate_rate(t,rate,3,&total)==EF_OK && fabs(total-6.5)<1e-12);
 CHECK(ef_production(z,rate,2,&total)==EF_OK && total==3);
 puts("EntroFSTC core contract PASS");return 0;
}
