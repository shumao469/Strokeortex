# Supplemental target-level replay of the full CHOOSE sample and control arms.
arg0 <- commandArgs(trailingOnly=TRUE)
stopifnot(length(arg0)==3, !file.exists(arg0[2]))
old<-normalizePath("addon/choose_extension")
ref<-normalizePath(arg0[3])
out_abs<-normalizePath(dirname(arg0[2]))
dest<-file.path(out_abs,basename(arg0[2]))
sourcefile<-arg0[1]
is_fake<-identical(sourcefile,"synthetic")
stopifnot(is_fake || file.exists(file.path(sourcefile,"x.bin")))
setwd(old)
code<-readLines('analyse.R',warn=FALSE)
last<-match("records<-list()",code); stopifnot(!is.na(last))
code[grep("^out <- arg",code)]<-"out <- dest"
code[grep("^arg <- command",code)]<-"arg <- c(sourcefile,dest)"
eval(parse(text=code[1:last]))
stopifnot(length(pools)==11,is_fake || (ncol(x)>30000 && nrow(x)>20000),
          length(unique(groups$batch))==2, length(unique(groups$pool))<=11)
for (nm in c('groups','support','source_comparison','gene_axis')){
    f=paste0(nm,'.csv')
    stopifnot(identical(readLines(file.path(out,f)),readLines(file.path(ref,f))))
}
g<-do.call(rbind,lapply(seq_along(item),function(i){
  data.frame(groups[rep(i,length(item[[i]])),c("level","pool","batch","cl","id")],target=names(item[[i]]),
              pairs=sapply(item[[i]],function(w)w$n),stringsAsFactors=FALSE)
}))
stopifnot(nrow(g[g$level=="class",])>0L)
saveTable(g,'eligible')
n<-nrow(g)
I<-diag(n)
shared<-direct<-residp<-matrix(0,n,n)
ctr<-I
for(i in seq_len(n)){
    idx<-which(g$id==g$id[i]);ctr[i,idx]<-ctr[i,idx]-1/length(idx)
}
g$shared_n<-g$target_n<-0L
for(i in seq_len(n)){
    tr<-which(g$batch!=g$batch[i] & g$level==g$level[i] & g$cl==g$cl[i])
    p<-unique(g$pool[tr])
    g$shared_n[i]<-length(p)
    if(length(p)>=2)for(v in p){
        j<-tr[g$pool[tr]==v];shared[i,j]<-1/length(p)/length(j)
    }
    own<-tr[g$target[tr]==g$target[i]]
    stopifnot(!anyDuplicated(g$pool[own]))
    g$target_n[i]<-length(own)
    if(length(own)>=2)direct[i,own]<-1/length(own)
}
residp<-shared+direct%*%ctr
stopifnot(all(shared[outer(g$batch,g$batch,"==")]==0),all(direct[outer(g$batch,g$batch,"==")]==0),all(residp[outer(g$batch,g$batch,"==")]==0))
saveTable(g,'coverage')
byid<-split(seq_len(n),g$id)
M<-matrix(0,n,length(item))
for(idx in byid)M[idx,g$id[idx[1]]]<-1/length(idx)
methods<-list(shared=shared,same_target=direct,shared_residual=residp)
arms<-c('Other_depth','NTC_depth')
saved<-list()
basecheck<-list()
maxerr<-0.
for(repno in seq_len(16)){
    ijv<-list()
    k<-0L
    for(i in seq_len(E)){
        for(w in item[[i]]){
            k<-k+1L
            pos<-matched(draw_order(w$g),w)
            o<-draw_order(w$o);c0<-draw_order(w$ctrl)
            z<-matched(o,w);nc<-matched(c0,w)
            stopifnot(length(z)==w$n,length(pos)==w$n,length(nc)==w$n,!anyDuplicated(nc),!length(intersect(pos,nc)),
                      identical(d$bin[pos],d$bin[nc]),identical(d$bin[pos],d$bin[z]),
                      all(d$lib[nc]==g$pool[k]),all(d$g[nc]=="Control2"),all(d$g[pos]==g$target[k]))
            ijv[[k]]<-list(i=c(pos,z,pos,nc),j=rep(c(k,k+n),each=w$n*2),v=rep(rep(c(1,-1)/w$n,each=w$n),2))
        }
    }
    stopifnot(k==n)
    W<-sparseMatrix(i=unlist(lapply(ijv,"[[","i")),j=unlist(lapply(ijv,"[[","j")),x=unlist(lapply(ijv,"[[","v")),dims=c(ncol(x),2*n))
    Z<-as.matrix(x%*%W)
    for(a in 1:2){
        y<-Z[,(a-1)*n+seq_len(n),drop=FALSE]
        avg<-y%*%M;avgpred<-y%*%(t(shared)%*%M)
        basecheck[[length(basecheck)+1L]]<-data.frame(repno=repno,arm=arms[a],groups,zero=colMeans(avg^2),model=colMeans((avg-avgpred)^2))
        H<-crossprod(y)/nrow(y)
        for(name in names(methods)){
            F<-methods[[name]]
            loss<-F%*%H
            dis<-outer(rowSums(loss*F),diag(H),"+")-2*loss
            pw<-top<-numeric(n)
            for(idx in byid){
                d0<-dis[idx,idx,drop=FALSE]
                gaps<-d0-diag(d0)
                pw[idx]<-(rowSums(gaps>1e-12)+.5*(rowSums(abs(gaps)<=1e-12)-1))/(length(idx)-1)
                top[idx]<-as.integer(rowSums(gaps>1e-12)==length(idx)-1)
            }
            if(name=="shared")stopifnot(abs(mean(pw)-.5)<1e-11)
            # Independent direct checks on all MSEs plus every candidate for one query in each stratum per draw.
            pred<-as.matrix(y%*%Matrix(t(F),sparse=TRUE))
            maxerr<-max(maxerr,max(abs(diag(dis)-colMeans((pred-y)^2))))
            for(idx in byid){
                ii=idx[(repno-1)%%length(idx)+1]
                maxerr<-max(maxerr,max(abs(dis[ii,idx]-colMeans((y[,idx,drop=FALSE]-pred[,ii])^2))))
            }
            saved[[length(saved)+1L]]<-data.frame(repno=repno,arm=arms[a],method=name,g,zero=diag(H),model=diag(dis),pairwise=pw,top1=top)
        }
    }
    progress("target replay",repno)
}
orig<-read.csv(file.path(ref,"per_draw.csv"),colClasses=c(pool="character"))
orig<-subset(orig,by=="batch" & train==evaluate & train%in%arms)
replay<-do.call(rbind,basecheck)
j<-merge(orig,replay,by.x=c('repno','train','level','cl','pool'),by.y=c('repno','arm','level','cl','pool'))
gap<-max(abs(j$zero-j$zero_mse),abs(j$model-j$model_mse))
stopifnot(nrow(j)==nrow(orig),nrow(orig)==nrow(groups)*16*2,gap<1e-10,maxerr<1e-10)
saveTable(do.call(rbind,saved),"target_draws")
saveTable(replay,"replayed_shared")
write_json(list(elapsed_s=unname(proc.time()[3]-tm),max_squared_error_gap=maxerr,primary_replay_gap=gap,
                replayed=nrow(orig),total_target_units=n,rows=n*16*6,source=if(is_fake)"synthetic" else "CHOOSE_full_dataset_srt.rds",source_batch=c(1,2)),
                file.path(out,"verified.json"),pretty=TRUE,auto_unbox=TRUE)
progress("verified",16)
