#include <vmar_entrofstc/entropy.h>
#include <math.h>
int main(void) {
 double x[]={1,1},h,hn;
 return ef_shannon(x,2,&h,&hn)!=EF_OK || fabs(hn-1)>1e-12;
}
