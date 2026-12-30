"""Same-target, pooled, and nested-scale reference forecasts on 32,285 genes."""
import numpy as np
N=32285
A=np.array([0.,.05,.1,.25,.5,1.])
def groups(ids,labels):
    return [ids[labels[ids]==key] for key in sorted(set(labels[ids]))]
def coeff(ok):
    cnt=ok.sum(0)
    return np.divide(ok,np.maximum(cnt,1))*(cnt>=2)
def direct(x,ok):
    return np.einsum('ij,ijk->jk',coeff(ok),x)
def calibrate(x,ok,labels):
    losses=[];ids=np.arange(len(x))
    for held in groups(ids,labels):
        train=np.setdiff1d(ids,held)
        assert not set(labels[held])&set(labels[train])
        pred=direct(x[train],ok[train])
        vv=np.einsum('ij,ij->i',pred,pred)
        batch=[]
        for i in held:
            q=ok[i]
            if not q.any():continue
            truth=x[i];cross=np.einsum('ij,ij->i',truth,pred)
            yy=np.einsum('ij,ij->i',truth,truth)
            batch.append((yy[q].mean()-2*A*cross[q].mean()+A*A*vv[q].mean())/(N-1))
        if batch:losses.append(np.mean(batch,0))
    if not losses:return 0.,[]
    curve=np.mean(losses,0)
    return float(A[np.argmin(curve)]),curve.tolist()
def predict(x,ok,labels,own):
    template=direct(x,ok)
    active=ok.sum(0)>=2
    shared=np.tile(template[active].mean(0),(12,1)) if active.any() else np.zeros_like(template)
    scale,curve=calibrate(x,ok,labels)
    p=np.stack([np.zeros_like(template),template,shared,np.roll(template,-1,axis=0),template*scale])
    p[:,np.arange(12),own]=0.
    return p,scale,curve,ok.sum(0)
