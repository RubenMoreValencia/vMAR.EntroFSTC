#include "vmar_entrofstc/entropy.h"
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
static ef_status sum(const double *z,size_t n,double *scale,double *s) {
 if(!z||!n) return EF_ARGUMENT;
 double m=0;
 for(size_t i=0;i<n;i++) { if(!isfinite(z[i])||z[i]<0) return EF_DOMAIN; m=fmax(m,z[i]); }
 if(m==0) return EF_DOMAIN;
 double v=0; for(size_t i=0;i<n;i++) v+=z[i]/m;
 *scale=m;*s=v;return EF_OK;
}
ef_status ef_shannon(const double *z,size_t n,double *h,double *hn) {
 if(!h||!hn) return EF_ARGUMENT;
 double m,s;ef_status st=sum(z,n,&m,&s);if(st) return st;
 double v=0;for(size_t i=0;i<n;i++) { double p=(z[i]/m)/s;if(p>0) v-=p*log(p); }
 *h=v;*hn=n>1?v/log((double)n):0;return EF_OK;
}
ef_status ef_kl(const double *z,const double *q,size_t n,double *out) {
 if(!out) return EF_ARGUMENT;
 double m,s,mq,sq;ef_status st=sum(z,n,&m,&s);if(st) return st;
 st=sum(q,n,&mq,&sq);if(st) return st;
 double v=0;
 for(size_t i=0;i<n;i++) if(z[i]>0) {
  if(q[i]==0) { *out=INFINITY;return EF_INFINITE; }
  double p=(z[i]/m)/s;
  /* Log form preserves support when normalized q underflows. */
  double lp=log(z[i])-log(m)-log(s), lq=log(q[i])-log(mq)-log(sq);
  v+=p*(lp-lq);
 }
 *out=fmax(0,v);return EF_OK;
}
ef_status ef_hierarchy(const double *z,const size_t *g,size_t n,size_t groups,
 double *between,double *within) {
 if(!g||!between||!within||!groups||groups>SIZE_MAX/sizeof(double)) return EF_ARGUMENT;
 double m,s;ef_status st=sum(z,n,&m,&s);if(st) return st;
 double *v=calloc(groups,sizeof(double));if(!v) return EF_MEMORY;
 for(size_t i=0;i<n;i++) {
  if(g[i]>=groups) { free(v);return EF_ARGUMENT; }
  v[g[i]]+=(z[i]/m)/s;
 }
 double b=0,h=0;for(size_t j=0;j<groups;j++) if(v[j]>0) b-=v[j]*log(v[j]);
 for(size_t i=0;i<n;i++) {
  double p=(z[i]/m)/s;
  if(p>0) h-=p*log(p/v[g[i]]);
 }
 free(v);*between=b;*within=h;return EF_OK;
}
static int times_ok(const double *t,size_t n) {
 if(!t||n<2||!isfinite(t[0])) return 0;
 for(size_t i=1;i<n;i++) if(!isfinite(t[i])||!(t[i]>t[i-1])||!isfinite(t[i]-t[i-1])) return 0;
 return isfinite(t[n-1]-t[0]);
}
ef_status ef_trajectory(const double *t,size_t steps,const double *z,size_t len,
 size_t n,ef_report *out) {
 if(!out||!z||!n||steps>SIZE_MAX/n||len<steps*n||!times_ok(t,steps)) return EF_ARGUMENT;
 double hs=0,ns=0,prev=0,pn=0,mn=INFINITY,h=0,hn=0;
 for(size_t i=0;i<steps;i++) {
  ef_status st=ef_shannon(z+i*n,n,&h,&hn);if(st) return st;
  mn=fmin(mn,hn);
  if(i) { double dt=t[i]-t[i-1];hs+=dt*(.5*prev+.5*h);ns+=dt*(.5*pn+.5*hn); }
  prev=h;pn=hn;
 }
 double duration=t[steps-1]-t[0];
 if(!isfinite(hs)||!isfinite(ns)) return EF_DOMAIN;
 *out=(ef_report){hs/duration,ns/duration,hn,mn};return EF_OK;
}
ef_status ef_integrate_rate(const double *t,const double *r,size_t n,double *out) {
 if(!out||!r||!times_ok(t,n)) return EF_ARGUMENT;
 double v=0;
 for(size_t i=0;i<n;i++) {
  if(!isfinite(r[i])||r[i]<0) return EF_DOMAIN;
  if(i) v+=(t[i]-t[i-1])*(.5*r[i-1]+.5*r[i]);
 }
 if(!isfinite(v)) return EF_DOMAIN;
 *out=v;return EF_OK;
}
ef_status ef_production(const double *j,const double *x,size_t n,double *out) {
 if(!j||!x||!n||!out) return EF_ARGUMENT;
 double v=0;
 for(size_t i=0;i<n;i++) { if(!isfinite(j[i])||!isfinite(x[i])) return EF_DOMAIN;v+=j[i]*x[i]; }
 if(!isfinite(v)||v<0) return EF_DOMAIN;
 *out=v;return EF_OK;
}
