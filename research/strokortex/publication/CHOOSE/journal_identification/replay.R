# Execute exact original preparation and matched draws. Save query by candidate MSE in column-major order.
input<-commandArgs(trailingOnly=TRUE)
stopifnot(length(input)==3,file.exists(file.path(input[1],'x.bin')))
src<-normalizePath('addon/full_targets.R')
gold<-normalizePath('addon/extended_verified/target_replay')
root<-readLines(src,warn=FALSE)
before<-function(pattern){i<-grep(pattern,root,fixed=TRUE);stopifnot(length(i)==1);i}
root[1:2]<-c("# original preparation","arg0<-input")
st<-before("for(repno in seq_len(16)){")
en<-before("    for(a in 1:2){")
eval(parse(text=root[1:(st-1)]))
stopifnot(identical(readLines(file.path(gold,"coverage.csv")),readLines(file.path(dest,"coverage.csv"))))
sample_expr<-parse(text=root[(st+1):(en-1)])
panel<-sort(targets)
K<-length(panel)
stopifnot(K==36,nrow(x)==33801L,n==857)
writeLines(panel,file.path(dest,'panel.txt'))
idgroups<-split(seq_len(n),interaction(g$batch,g$level,g$cl,drop=TRUE))
details<-list()
for(idx in idgroups){
    z<-g[idx[1],]
    tr<-which(g$batch!=z$batch & g$level==z$level & g$cl==z$cl)
    own<-matrix(0,K,n); sup<-integer(K)
    for(ii in seq_along(panel)){
        j<-tr[g$target[tr]==panel[ii]]
        sup[ii]<-length(j)
        if(length(j)>=2)own[ii,j]<-1/length(j)
    }
    smat<-matrix(shared[idx[1],],nrow=K,ncol=n,byrow=TRUE)
    ff<-list(shared=smat,same_target=own,shared_residual=smat+own%*%ctr)
    for(name in names(ff)){
        stopifnot(all(ff[[name]][,which(g$batch==z$batch)]==0),max(abs(ff[[name]][match(g$target[idx],panel),,drop=FALSE]-methods[[name]][idx,,drop=FALSE]))<1e-12)
    }
    details[[length(details)+1]]<-list(idx=idx,tr=tr,F=ff,sup=sup)
}
supports<-matrix(0,n,K)
for(obj in details)supports[obj$idx,]<-matrix(obj$sup,nrow=length(obj$idx),ncol=K,byrow=TRUE)
colnames(supports)<-panel
saveTable(supports,'template_support')
rpath<-file.path(dest,"distance.bin")
sink0<-file(rpath,"wb")
err<-0
for(repno in 1:16){
    eval(sample_expr)
    for(a in 1:2){
        Y<-Z[,(a-1)*n+seq_len(n),drop=FALSE]
        zero<-colMeans(Y^2)
        dist3<-array(NA_real_,dim=c(n,K,3L))
        for(obj in details){
            idx<-obj$idx;tr<-obj$tr
            if(!length(tr)){
                dist3[idx,,]<-rep(zero[idx],K*3)
                next
            }
            yt<-Y[,tr,drop=FALSE]; yq<-Y[,idx,drop=FALSE]
            H<-crossprod(yt)/nrow(Y); Hx<-crossprod(yq,yt)/nrow(Y)
            for(mi in 1:3){
                A<-obj$F[[mi]][,tr,drop=FALSE]
                d0<-outer(zero[idx],rowSums((A%*%H)*A),'+')-2*(Hx%*%t(A))
                dist3[idx,,mi]<-d0
                q<-((repno-1)%%length(idx))+1L
                C<-unique(c(match(g$target[idx[q]],panel),1L+(repno*3L+mi)%%K))
                pred<-yt%*%t(A[C,,drop=FALSE])
                err<-max(err,max(abs(colMeans((pred-yq[,q])^2)-d0[q,C])))
            }
        }
        stopifnot(all(is.finite(dist3)),min(dist3)>-1e-12,err<1e-10)
        writeBin(as.numeric(dist3),sink0,endian='little')
        writeBin(zero,sink0,endian='little')
    }
    progress("identification replay",repno)
}
close(sink0)
write_json(list(max_direct_gap=err,elapsed=unname(proc.time()[3]-tm),draws=16,queries=n,labels=K),file.path(dest,"audit.json"),pretty=TRUE,auto_unbox=TRUE)
progress("complete",16)
