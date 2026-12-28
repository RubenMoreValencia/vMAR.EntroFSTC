entro_nativo <- function(library_path,z) {
  dll <- dyn.load(library_path)
  on.exit(dyn.unload(dll[["path"]]))
  a <- .C("ef_r_shannon",as.double(z),as.integer(length(z)),h=double(1),
          hn=double(1),status=integer(1),PACKAGE=dll[["name"]])
  if(a$status!=0) stop("Estado nativo ",a$status)
  c(H=a$h,Hn=a$hn)
}
