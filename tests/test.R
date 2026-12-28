args <- commandArgs(trailingOnly=TRUE)
source(file.path(args[2],"reference/R/oraculo.R"),encoding="UTF-8")
source(file.path(args[2],"bindings/R/usar.R"),encoding="UTF-8")
for(z in list(c(1,1),c(0,2),c(1,2,7))) {
 stopifnot(max(abs(entro_nativo(args[1],z)-shannon_oraculo(z)))<1e-12)
}
stopifnot(is.infinite(kl_oraculo(c(1,0),c(0,1))))
cat("EntroFSTC R oracle PASS\n")
