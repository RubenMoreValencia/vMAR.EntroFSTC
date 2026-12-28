# Oráculos independientes en R.
shannon_oraculo <- function(z) {
  stopifnot(length(z)>0,all(is.finite(z)),all(z>=0),sum(z)>0)
  p <- z/sum(z)
  h <- -sum(p[p>0]*log(p[p>0]))
  c(H=h,Hn=if(length(z)>1) h/log(length(z)) else 0)
}
kl_oraculo <- function(z,q) {
  stopifnot(length(z)==length(q),all(z>=0),all(q>=0),sum(z)>0,sum(q)>0)
  p<-z/sum(z);r<-q/sum(q)
  if(any(p>0 & r==0)) return(Inf)
  sum(p[p>0]*log(p[p>0]/r[p>0]))
}
