suppressPackageStartupMessages({library(Matrix);library(SeuratObject);library(jsonlite)})
arg <- commandArgs(trailingOnly=TRUE)
out <- arg[2]
dir.create(out,showWarnings=FALSE,recursive=TRUE)
tm <- proc.time()[3]
progress <- function(s,n=0,t=16){
  print(c(s,n,t,proc.time()[3]-tm))
  write_json(list(stage=s,completed=n,total=t,elapsed=unname(proc.time()[3]-tm)),
             file.path(out,"step.json"),auto_unbox=TRUE)
}
saveTable <- function(x,n) write.csv(x,file.path(out,paste0(n,".csv")),row.names=FALSE)
expected <- read.csv("source_support.csv",colClasses=c("integer","character","character","integer"))
pools <- unique(expected$library)
batch <- setNames(expected$batch,expected$library)
targets <- setdiff(unique(expected$guide),"Control2")
stopifnot(length(targets)==36,length(pools)==11)
simulation <- identical(arg[1],"synthetic")
if(simulation){
  set.seed(70)
  md <- expand.grid(library=pools,gRNA=c(targets[1:4],"Control2"),celltype_cl_coarse2=c("a","b"),rep=1:15,stringsAsFactors=FALSE)
  rownames(md)<-paste0("cell",seq_len(nrow(md)))
  x <- as(matrix(sample(0:3,100*nrow(md),replace=TRUE),100,nrow(md)), "dgCMatrix")
  dimnames(x)<-list(paste0("gene",1:100),rownames(md))
}else{
  progress("loading")
  all<-read.delim("metadata.tsv",colClasses="character",quote="",na.strings="NA",check.names=FALSE)
  a<-all[!is.na(all$gRNA),]
  stopifnot(nrow(all)==71861L,nrow(a)==49754L)
  selected<-scan(file.path(arg[1],"indices.txt"),integer(),quiet=TRUE)
  md<-a[selected,]
  stopifnot(nrow(md)==33563,all(md$induced=="TRUE"),sum(md$gRNA=="Control2")==1323)
  rownames(md)<-md$cell
  genes<-readLines(file.path(arg[1],"genes.txt"))
  p<-readBin(file.path(arg[1],"p.bin"),"integer",nrow(md)+1L,endian="little")
  stopifnot(length(p)==nrow(md)+1L,length(genes)==33850L,all(diff(p)==as.integer(md$nFeature_RNA)))
  i<-readBin(file.path(arg[1],"i.bin"),"integer",tail(p,1L),endian="little")
  v<-readBin(file.path(arg[1],"x.bin"),"numeric",tail(p,1L),endian="little")
  x<-new("dgCMatrix",i=i,p=p,x=v,Dim=c(length(genes),nrow(md)),Dimnames=list(genes,rownames(md)))
  stopifnot(validObject(x),all(Matrix::colSums(x)==as.numeric(md$nCount_RNA)))
  rm(i,p,v,a,all);invisible(gc())

}
progress("checking labels")
resolve <- function(candidates) {
  present<-intersect(candidates,names(md))
  if(!length(present))stop(paste("Required column missing",paste(candidates,collapse="/")))
  present[1]
}
guide_col<-resolve(c("gRNA","grna","guide"))
lib_col<-resolve(c("library","Library","orig.ident"))
class_col<-resolve(c("celltype","celltype_cl_coarse2"))
rawlib<-as.character(md[[lib_col]])
guide<-as.character(md[[guide_col]])
guide[!is.na(guide)&guide=="Control"]<-"Control2"
classval<-as.character(md[[class_col]])
lib<-sub("^.*?(?<![0-9])([0-9]{6})(?![0-9]).*$","\\1",rawlib,perl=TRUE)
saveTable(as.data.frame(table(rawlib,guide,useNA="ifany")),"library_guide")
saveTable(as.data.frame(table(rawlib,classval,useNA="ifany")),"library_class")
saveTable(data.frame(guide_col,lib_col,class_col,features=nrow(x),cells=ncol(x),synthetic=simulation),"schema_fields")
stopifnot(length(targets)==36)
if(!all(pools%in%lib)){
  bycell<-sub("^.*?(?<![0-9])([0-9]{6})(?![0-9]).*$","\\1",rownames(md),perl=TRUE)
  if(all(pools%in%bycell))lib<-bycell
}
idx<-which(lib%in%pools & guide%in%c(targets,"Control2"))
if(!length(idx))stop("No matching pool-guide identities in supplied metadata")
a<-data.frame(library=lib[idx],guide=guide[idx],n=1L)
counts<-aggregate(n~library+guide,a,sum)
support<-merge(expected,counts,by=c("library","guide"),all.x=TRUE)
support$n[is.na(support$n)]<-0
saveTable(support,"source_comparison")
if(!simulation)stopifnot(all(support$n==support$study_n))
if(sum(support$n>0 & support$guide=="Control2")<2)stop("Insufficient Control2 libraries")
keep<-!(rownames(x)%in%targets | grepl("^MT-",rownames(x),ignore.case=TRUE))
saveTable(data.frame(feature=rownames(x),keep=keep),"gene_axis")
x<-x[keep,idx,drop=FALSE]
invisible(gc())
if(any(x@x<0) || any(!is.finite(x@x)) || any(x@x!=round(x@x)))stop("RNA counts must be nonnegative finite integers")
depth<-Matrix::colSums(x)
valid<-which(depth>0)
x<-x[,valid,drop=FALSE]%*%Diagonal(x=10000/depth[valid])
x@x<-log1p(x@x)
invisible(gc())
d<-data.frame(lib=lib[idx][valid],g=guide[idx][valid],celltype=classval[idx][valid],
              bin=floor(log2(depth[valid])),stringsAsFactors=FALSE)
rm(md);invisible(gc())
progress("support")
item<-list();units<-list();support_rows<-list()
for(level in c("class","pooled")){
  ct<-if(level=="class")d$celltype else rep("ALL",nrow(d))
  for(pool in pools){
    for(cl in sort(unique(ct[!is.na(ct)&nzchar(ct)]))){
      j<-which(d$lib==pool & ct==cl)
      ctrl<-j[d$g[j]=="Control2"]
      q<-list()
      for(gene in targets){
        g<-j[d$g[j]==gene];o<-j[!d$g[j]%in%c("Control2",gene)]
        bins<-sort(unique(d$bin[g]))
        k<-vapply(bins,function(z) min(sum(d$bin[g]==z),sum(d$bin[ctrl]==z),sum(d$bin[o]==z)),integer(1))
        n<-sum(k)
        support_rows[[length(support_rows)+1L]]<-data.frame(level,pool,batch=unname(batch[pool]),cl,gene,
                                   treated=length(g),ntc=length(ctrl),other=length(o),matched=n)
        if(n>=8)q[[gene]]<-list(g=g,o=o,ctrl=ctrl,bins=bins[k>0],k=k[k>0],n=n)
      }
      if(length(q)>=3){
        item[[length(item)+1L]]<-q
        units[[length(units)+1L]]<-data.frame(level,pool,batch=unname(batch[pool]),cl,targets=length(q))
      }
    }
  }
}
ledger<-do.call(rbind,support_rows)
saveTable(ledger,"support")
if(!length(item))stop("No supported group under frozen rules")
groups<-do.call(rbind,units);groups$id<-seq_len(nrow(groups));saveTable(groups,"groups")
arms<-c("Other_depth","NTC_depth","Other_uniform","NTC_uniform","Other_all","NTC_all")
A<-length(arms)
E<-nrow(groups)
B<-E*A
draw_order<-function(z)z[sample.int(length(z))]
matched<-function(z,w)unlist(lapply(seq_along(w$k),function(i)head(z[d$bin[z]==w$bins[i]],w$k[i])),use.names=FALSE)
set.seed(20261230,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
records<-list()
for(repno in 1:16){
  weights<-list()
  for(i in seq_len(E)){
    samples<-item[[i]]
    # Accumulate repeated cell weights before sparse multiplication.
    ii<-sort(unique(unlist(lapply(samples,function(w)c(w$g,w$o,w$ctrl)),use.names=FALSE)))
    lookup<-integer(nrow(d));lookup[ii]<-seq_along(ii)
    wgt<-matrix(0,length(ii),A)
    for(w in samples){
      pos<-matched(draw_order(w$g),w)
      o<-draw_order(w$o);c0<-draw_order(w$ctrl)
      refs<-list(matched(o,w),matched(c0,w),head(o,w$n),head(c0,w$n),o,c0)
      stopifnot(length(pos)==w$n,all(lengths(refs)[1:4]==w$n))
      a<-lookup[pos];wgt[a,]<-wgt[a,,drop=FALSE]+1/w$n
      for(h in seq_len(A)){
        r<-lookup[refs[[h]]]
        wgt[r,h]<-wgt[r,h]-1/length(r)
      }
    }
    stopifnot(max(abs(colSums(wgt)))<1e-8)
    weights[[i]]<-list(rows=rep(ii,A),cols=rep((i-1L)*A+seq_len(A),each=length(ii)),v=as.vector(wgt)/length(samples))
  }
  W<-sparseMatrix(i=unlist(lapply(weights,"[[","rows")),j=unlist(lapply(weights,"[[","cols")),
                   x=unlist(lapply(weights,"[[","v")),dims=c(ncol(x),B))
  Z<-as.matrix(x%*%W)
  stopifnot(all(is.finite(Z)))
  for(by in c("pool","batch")){
    for(i in seq_len(E)){
      z<-groups[i,]
      fit<-which(groups$level==z$level & groups$cl==z$cl & groups[[by]]!=z[[by]])
      stopifnot(!i%in%fit,!(z$pool%in%groups$pool[fit]))
      obs<-Z[,(i-1)*A+seq_len(A),drop=FALSE]
      pred<-matrix(0,nrow(Z),A)
      if(length(fit)>=2){
        # Column offsets across the other libraries only.
        for(j in fit)pred<-pred+Z[,(j-1)*A+seq_len(A),drop=FALSE]/length(fit)
      }
      base<-colMeans(obs^2)
      loss<-outer(colMeans(pred^2),base,"+")-2*crossprod(pred,obs)/nrow(Z)
      stopifnot(max(abs(diag(loss)-colMeans((pred-obs)^2)))<1e-12)
      if(repno==1L)for(k in 1:A)stopifnot(max(abs(loss[k,]-colMeans((pred[,k]-obs)^2)))<1e-12)
      records[[length(records)+1L]]<-data.frame(repno,by,level=z$level,pool=z$pool,batch=z$batch,cl=z$cl,
                          n_train=length(fit),zero_fallback=length(fit)<2,train=rep(arms,A),evaluate=rep(arms,each=A),
                          model_mse=as.vector(loss),zero_mse=rep(base,each=A))
    }
  }
  progress("assessment",repno)
}
res<-do.call(rbind,records)
saveTable(res,"per_draw")
script_time<-unname(proc.time()[3]-tm)
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
write_json(list(synthetic=simulation,elapsed_s=script_time,retained_features=nrow(x),retained_cells=ncol(x),
           pools=length(unique(groups$pool)),group_count=nrow(groups),source_count_excess=sum(support$n>support$study_n)),
           file.path(out,"run.json"),auto_unbox=TRUE,pretty=TRUE)
progress("scored",16)
