# Export metadata and sum counts over approved biological units.
args <- commandArgs(trailingOnly=TRUE)
src <- args[1]
out <- args[2]
dir.create(out, recursive=TRUE,showWarnings=FALSE)
suppressMessages(library(Matrix))
suppressMessages(library(SeuratObject))
x <- readRDS(src)
stopifnot(inherits(x,'Seurat'), 'RNA' %in% names(x@assays))
md <- x@meta.data
stopifnot(!anyDuplicated(rownames(md)))
print(c(class(x),nrow(md)))
print(names(md))
fields <- grep('orig.ident|sex|sample|hash|genotype|multiplex|timepoint|tissue|class|donor|group|library|batch|animal|gender',names(md),value=TRUE,ignore.case=TRUE)
for (f in fields) print(list(f,length(unique(md[[f]])),head(as.character(unique(md[[f]])),6)))
write.csv(unique(md[,fields,drop=FALSE]),file.path(out,'metadata_combinations.csv'),row.names=FALSE)
d <- x@assays[['RNA']]
mat <- if ('counts' %in% slotNames(d)) d@counts else LayerData(d,layer='counts')
stopifnot(is(mat,'sparseMatrix'),identical(colnames(mat),rownames(md)),nrow(mat)>0,ncol(mat)>0,!anyDuplicated(rownames(mat)))
message('Dimensions ',paste(dim(mat),collapse=' x '))
writeLines(rownames(mat),file.path(out,'features.txt'))
if (length(args)<3) quit(status=0)
mapping <- read.csv(args[3],check.names=FALSE,colClasses="character",na.strings=NULL)
stopifnot(length(unique(mapping$field))==1, !anyDuplicated(mapping$key))
pos <- match(as.character(md[[mapping$field[1]]]),mapping$key)
stopifnot(!anyNA(pos))
sample <- mapping$sample[pos]
for (ii in seq(1L,length(mat@x),by=1000000L)) {
  r <- mat@x[ii:min(ii+999999L,length(mat@x))]
  stopifnot(all(is.finite(r)),all(r>=0),all(r==floor(r)))
}
for (i in 1:2) {
  if(i==2 && !('final_annotation_class' %in% names(md)))next
  pop <- if(i==1) rep('ALL',nrow(md)) else as.character(md$final_annotation_class)
  valid <- which(!is.na(pop) & nzchar(pop))
  a <- paste(sample[valid],pop[valid],sep='::')
  u <- unique(a)
  m <- sparseMatrix(i=valid,j=match(a,u),x=1,dims=c(nrow(md),length(u)))
  y <- as.matrix(mat %*% m)
  stopifnot(sum(y)==sum(Matrix::colSums(mat)[valid]))
  write.csv(data.frame(sample=sample[valid][match(u,a)],population=pop[valid][match(u,a)],n=tabulate(match(a,u))),file.path(out,paste0('units',i,'.csv')),row.names=FALSE)
  f <- file(file.path(out,paste0('counts',i,'.bin')),open='wb')
  writeBin(as.double(y),f,endian='little')
  close(f)
  print(c(i,ncol(y),sum(y)))
}
capture.output(sessionInfo(),file=file.path(out,'r_session.txt'))
