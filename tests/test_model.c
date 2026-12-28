#include <vmar_modelfstc/session.h>
#include "vmar_entrofstc/modelfstc.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"line %d\n",__LINE__);return 1;}}while(0)
int main(int argc,char **argv) {
 CHECK(argc==2);mf_session *s=NULL;CHECK(mf_session_open(argv[1],&s)==MF_OK);
 double t[]={0,1},x[]={10,10};const char *ids[]={"V"};ef_report r;
 CHECK(ef_mf_trajectory(mf_session_compiled(s),ids,1,t,2,x,2,&r)==EF_OK && r.mean==0);
 mf_session_close(s);puts("ModelFSTC Entro adapter PASS");return 0;
}
