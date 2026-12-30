argx<-commandArgs(trailingOnly=TRUE)
stopifnot(length(argx)==4)
old_scores<-normalizePath(argx[4])
original<-readLines('journal_identification/replay.R')
pos<-which(original=='rpath<-file.path(dest,"distance.bin")')
original[2]<-"input<-argx[1:3]"
eval(parse(text=original[1:(pos-1)]))
stopifnot(identical(readLines(file.path(dest,"coverage.csv")),readLines(file.path(old_scores,"coverage.csv"))))
rpath<-file.path(dest,"control.bin")
sink0<-file(rpath,"wb")
err<-0
for(repno in 1:16){
    eval(sample_expr)
    Y<-Z[,n+seq_len(n),drop=FALSE]
    dist3<-array(0,dim=c(n,K,3L,2L))
    for(obj in details){
        idx<-obj$idx;tr<-obj$tr
        if(!length(tr)||g$level[idx[1]]!="class")next
        yt<-Y[,tr,drop=FALSE]; yq<-Y[,idx,drop=FALSE]
        H<-crossprod(yt)/nrow(Y); Hx<-crossprod(yq,yt)/nrow(Y)
        for(mi in 1:2){
            A<-obj$F[[mi+1]][,tr,drop=FALSE]
            aa<-rowSums((A%*%H)*A)
            dist3[idx,,1,mi]<-outer(colMeans(yq^2),aa,'+')-2*(Hx%*%t(A))
            dist3[idx,,2,mi]<-matrix(aa,nrow=length(idx),ncol=K,byrow=TRUE)
            Av<-A-obj$F[[1]][,tr,drop=FALSE]
            base<-as.numeric(yt%*%obj$F[[1]][1,tr])
            Pv<-yt%*%t(Av); Qv<-yq-base
            pp<-sqrt(colSums(Pv^2)); qq<-sqrt(colSums(Qv^2))
            co<-crossprod(Qv,Pv)/outer(qq,pp)
            co[qq<=1e-12,]<-0
            co[,pp<=1e-12]<-0
            stopifnot(all(is.finite(co)),max(abs(co))<1+1.e-8)
            dist3[idx,,3,mi]<--co
            err<-max(err,max(abs(colMeans((Pv+base)^2)-aa)))
        }
    }
    stopifnot(all(is.finite(dist3)),err<1.e-10)
    writeBin(as.numeric(dist3),sink0,endian='little')
    progress("controls",repno)
}
close(sink0)
write_json(list(norm_error=err,elapsed=unname(proc.time()[3]-tm),draws=16,queries=n,labels=K),file.path(dest,"audit.json"),pretty=TRUE,auto_unbox=TRUE)
progress("complete",16)
