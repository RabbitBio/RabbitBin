"""Nonlinear classical calibration of real-fragment contig-to-bin evidence."""
import time
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from models import compact,hard_responsibilities,fit_parameters,candidates,score_candidates,merge_bins


def pair_features(x,lengths,mean,variance,noise,occupancy):
    # x: queries x dimensions; mean/variance: queries x candidates x dimensions.
    difference=x[:,None]-mean
    total=variance+noise*2500/lengths[:,None,None]
    standardized=difference*difference/np.maximum(total,1e-10)
    columns=[]
    for begin,end in ((0,32),(32,x.shape[1])):
        z=standardized[:,:,begin:end]
        columns.extend([z.mean(axis=2),np.max(z,axis=2),np.mean(np.log(total[:,:,begin:end]),axis=2),
                        np.mean(difference[:,:,begin:end]**2,axis=2)])
    cov=x[:,32:]
    query=cov-cov.mean(axis=1,keepdims=True)
    core=mean[:,:,32:]-mean[:,:,32:].mean(axis=2,keepdims=True)
    correlation=np.sum(query[:,None]*core,axis=2)/np.maximum(np.linalg.norm(query,axis=1)[:,None]*np.linalg.norm(core,axis=2),1e-8)
    columns.extend([correlation,np.mean(cov,axis=1)[:,None]+np.zeros(mean.shape[:2]),
                    mean[:,:,32:].mean(axis=2),np.log1p(occupancy),
                    np.log(lengths)[:,None]+np.zeros(mean.shape[:2])])
    return np.stack(columns,axis=2).astype(np.float32)


def fit_discriminative(data,config):
    start=time.monotonic()
    if config.get('merge'):
        seed_labels,merge_details=merge_bins(data,dict(markers=True,merge_distance=1.,floor=20000))
    else:
        seed_labels=data['split']
        merge_details=None
    lengths,x=data['lengths'],data['x']
    labels=compact(seed_labels,lengths,200000)
    r=hard_responsibilities(labels)
    mean,variance,mass,occupancy=fit_parameters(x,lengths,r,data['noise'])
    weight=np.minimum(lengths/2500,20)
    all_parents=data['parents']
    selected=np.flatnonzero((labels[all_parents]>=0)&(occupancy[np.maximum(labels[all_parents],0)]>=4))
    if len(selected)>20000: selected=np.random.default_rng(42).choice(selected,20000,replace=False)
    parents=all_parents[selected]
    own=np.repeat(labels[parents],2)
    queries=data['fragments'][selected].reshape(-1,x.shape[1])
    qlengths=data['fragment_lengths'][selected].ravel()
    parent=np.repeat(parents,2)
    remaining=np.maximum(mass[own]-weight[parent],1e-5)
    loo_mean=(mean[own]*mass[own,None]-x[parent]*weight[parent,None])/remaining[:,None]
    # Remove the parent from first and second moments, not only from centroid.
    squares=np.asarray(r.T@(np.square(x)*weight[:,None]))
    loo_variance=np.maximum((squares[own]-np.square(x[parent])*weight[parent,None])/remaining[:,None]-loo_mean**2,data['noise']*.05)
    positive=pair_features(queries,qlengths,loo_mean[:,None],loo_variance[:,None],data['noise'],occupancy[own,None])[:,0]
    c=candidates(queries,mean,np.full(len(queries),-1,np.int32),occupancy=occupancy)
    scores=score_candidates(queries,qlengths,c,mean,variance,data['noise'],balanced=True)
    scores[c==own[:,None]]=-np.inf
    best=np.argsort(scores,axis=1)[:,-2:]
    negids=np.take_along_axis(c,best,axis=1)
    if np.any(negids<0): raise ValueError('insufficient negative candidate bins')
    negative=pair_features(queries,qlengths,mean[negids],variance[negids],data['noise'],occupancy[negids])
    features=np.concatenate((positive[:,None],negative),axis=1).reshape(-1,positive.shape[1])
    targets=np.tile([1,0,0],len(queries))
    # All fragments and candidate pairs of a parent stay in the same fold.
    held=np.repeat((parent%5)==0,3)
    clf=HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=15,max_depth=5,
                                      l2_regularization=1.,learning_rate=.08,random_state=42,early_stopping=False)
    clf.fit(features[~held],targets[~held])
    validation=clf.predict_proba(features[held])[:,1]
    negative_scores=validation[targets[held]==0]
    threshold=float(np.quantile(negative_scores,1-config.get('fpr',.01)))
    validation_recall=float(np.mean(validation[targets[held]==1]>=threshold))
    # Existing bins remain intact; only unassigned contigs are recruited.
    unassigned=np.flatnonzero(labels<0)
    changed=0
    for begin in range(0,len(unassigned),4096):
        ids=unassigned[begin:begin+4096]
        c=candidates(x[ids],mean,np.full(len(ids),-1,np.int32),occupancy=occupancy)
        centers=mean[np.maximum(c,0)]
        variances=variance[np.maximum(c,0)]
        f=pair_features(x[ids],lengths[ids],centers,variances,data['noise'],occupancy[np.maximum(c,0)])
        probability=clf.predict_proba(f.reshape(-1,f.shape[2]))[:,1].reshape(c.shape)
        probability[c<0]=-1
        winner=probability.argmax(axis=1)
        best=probability[np.arange(len(ids)),winner]
        ordered=np.sort(probability,axis=1)
        accepted=(best>=threshold)&((best-ordered[:,-2])>=config.get('margin',.05))
        labels[ids[accepted]]=c[np.arange(len(ids))[accepted],winner[accepted]]
        changed+=int(accepted.sum())
    return labels,dict(wall_s=time.monotonic()-start,parents=len(parents),training_pairs=int((~held).sum()),
                        pseudo_negative_threshold=threshold,held_parent_recall=validation_recall,recruited=changed,
                        merge=merge_details,note='Other-core negatives are pseudo labels and can contain same-genome fragments; FPR is not biological contamination.')
