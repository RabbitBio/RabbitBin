"""Sparse bin prediction with shrunk block covariances and real-fragment validation.

Global measurement covariance is learned from independent halves. Bin covariance
is estimated separately; whole-parent validation excludes parents from bin fits.
No reference assignments enter feature transforms, calibration or prediction.
"""
import time
import numpy as np
from scipy.special import logsumexp
from models import compact,nearest,merge_bins


def transform(data):
    x,fragments=data['x'],data['fragments']
    blocks=[];halves=[];dimensions=[]
    for begin,end in ((0,32),(32,x.shape[1])):
        values=x[:,begin:end].astype(np.float64)
        part=fragments[:,:,begin:end].astype(np.float64)
        # Bound covariance work for many samples. This is a uniform dimension
        # budget; low-sample datasets retain all independent coverage samples.
        if values.shape[1]>32:
            center=values[:int(data['nlong'])].mean(axis=0)
            _,basis=np.linalg.eigh(np.cov(values[:int(data['nlong'])].T))
            basis=basis[:,-32:]
            values=(values-center)@basis;part=(part-center)@basis
        delta=(part[:,0]-part[:,1])/np.sqrt(2500*(1/data['fragment_lengths']).sum(axis=1))[:,None]
        # Row-wise clipping preserves covariance structure while limiting a
        # small number of spikes/chimeric parents. No pseudo labels needed.
        scale=np.maximum(np.std(delta,axis=0),1e-8)
        radius=np.sum((delta/scale)**2,axis=1)
        threshold=np.quantile(radius,.95)
        delta*=np.minimum(1,np.sqrt(threshold/np.maximum(radius,1e-8)))[:,None]
        noise=delta.T@delta/max(len(delta),1)
        noise=.9*noise+.1*np.diag(np.diag(noise))
        eigen,basis=np.linalg.eigh(noise)
        whitening=basis/np.sqrt(np.maximum(eigen,np.max(eigen)*1e-4))
        blocks.append((values@whitening).astype(np.float32))
        halves.append((part@whitening).astype(np.float32))
        dimensions.append(values.shape[1])
    return blocks,halves,dimensions


def parameters(blocks,lengths,labels,k):
    sizes=np.bincount(labels[labels>=0],minlength=k)
    models=[]
    for x in blocks:
        d=x.shape[1]
        means=np.zeros((k,d),np.float32)
        vectors=np.repeat(np.eye(d,dtype=np.float32)[None],k,axis=0)
        eigenvalues=np.ones((k,d),np.float32)
        order=np.argsort(labels,kind='stable')
        bounds=np.r_[0,np.flatnonzero(np.diff(labels[order]))+1,len(labels)]
        for left,right in zip(bounds[:-1],bounds[1:]):
            ids=order[left:right];lab=labels[ids[0]]
            if lab<0: continue
            w=np.minimum(lengths[ids]/2500,20)
            w/=w.sum()
            mean=w@x[ids]
            residual=x[ids]-mean
            covariance=(residual.T*w)@residual
            effective=1/np.sum(w*w)
            shrink=(d+1)/(effective+d+1)
            covariance=(1-shrink)*covariance+shrink*np.diag(np.diag(covariance))
            # Remove expected measurement variance before adding the query's
            # own length-dependent uncertainty at prediction time.
            covariance-=np.eye(d)*(w@(2500/lengths[ids]))
            eigen,basis=np.linalg.eigh(covariance)
            means[lab]=mean
            vectors[lab]=basis
            eigenvalues[lab]=np.maximum(eigen,.02)*(1+1/max(effective,1))
        models.append((means,vectors,eigenvalues))
    return models,sizes


def score(blocks,lengths,candidates,models,student=False):
    result=np.full(candidates.shape,-np.inf,np.float32)
    rows,cols=np.nonzero(candidates>=0)
    if not len(rows): return result
    bins=candidates[rows,cols]
    order=np.argsort(bins,kind='stable')
    boundaries=np.r_[0,np.flatnonzero(np.diff(bins[order]))+1,len(order)]
    for left,right in zip(boundaries[:-1],boundaries[1:]):
        ids=order[left:right];r,c=rows[ids],cols[ids];lab=bins[ids[0]]
        total=np.zeros(len(ids),np.float64)
        for x,(mean,basis,eigen) in zip(blocks,models):
            d=x.shape[1]
            residual=(x[r]-mean[lab])@basis[lab]
            variance=eigen[lab]+2500/lengths[r,None]
            distance=np.sum(residual**2/variance,axis=1)
            determinant=np.log(variance).sum(axis=1)
            if student:
                value=-.5*(determinant+(d+4)*np.log1p(distance/2)+d*np.log(.5))
            else:
                value=-.5*(determinant+distance)
            total+=16*value/d
        result[r,c]=total
    return result


def fit_block(data,config):
    start=time.monotonic()
    if config.get('merge'):
        initial,merge_detail=merge_bins(data,dict(markers=True,merge_distance=1.,floor=20000))
    else:
        initial=data[config.get('initial','split')].copy();merge_detail={}
    if config.get('core_min_bp'):initial[data['lengths']<config['core_min_bp']]=-1
    labels=compact(initial,data['lengths'],config.get('floor',200000))
    k=int(labels.max())+1
    blocks,halves,dimensions=transform(data)
    # Fixed parent-held-out fold: excludes the entire parent from both mean and
    # covariance fitting. Pooled measurement transform still uses all halves.
    parents=data['parents']
    valid=(labels[parents]>=0)&(parents%5==0)
    validation=parents[valid]
    held=labels.copy();held[validation]=-1
    cv,counts=parameters(blocks,data['lengths'],held,k)
    enough=counts[labels[validation]]>=4
    validation=validation[enough]
    cv_halves=[h[valid][enough].reshape(-1,h.shape[2]) for h in halves]
    flengths=data['fragment_lengths'][valid][enough].ravel()
    own=np.repeat(labels[validation],2)[:,None]
    calibration=score(cv_halves,flengths,own,cv,config.get('student',False))[:,0]
    cutoff=float(np.quantile(calibration,.01)) if len(calibration) else -np.inf
    model,counts=parameters(blocks,data['lengths'],labels,k)
    candidate=[labels[:,None]]
    active=np.flatnonzero(counts)
    for x,(mean,_,_) in zip(blocks,model):
        candidate.append(active[nearest(x,mean[active],6)])
    c=np.concatenate(candidate,axis=1)
    c.sort(axis=1);c[:,1:][c[:,1:]==c[:,:-1]]=-1
    scores=score(blocks,data['lengths'],c,model,config.get('student',False))
    column=scores.argmax(axis=1);rows=np.arange(len(labels))
    best=c[rows,column];posterior=np.exp(scores[rows,column]-logsumexp(scores,axis=1))
    reject=(scores[rows,column]<cutoff)|(posterior<.9)
    best[reject]=-1;best[labels>=0]=labels[labels>=0]
    return best,dict(wall_s=time.monotonic()-start,dimensions=dimensions,calibration_parents=len(validation),
                     calibration_score_p01=cutoff,merge=merge_detail,
                     note='Bin fits exclude validation parents; pooled feature/noise transform is not cross-fitted.')
