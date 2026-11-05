"""Local marker-guided recursive joint-feature mixture refinement."""
import time
import numpy as np
from sklearn.mixture import GaussianMixture
from sklearn.decomposition import PCA
from data import RESULTS,read_labels
from ensemble import quality
from models import compact


def recursive_refine(dataset,data,config):
    start=time.monotonic()
    if config.get('source','baseline')=='baseline': labels=data['baseline'].copy()
    else: labels=read_labels(RESULTS/dataset/'models'/(config['source']+'.members.tsv'),data['names'])
    labels=compact(labels,data['lengths'])
    order=np.argsort(labels,kind='stable')
    boundaries=np.r_[0,np.flatnonzero(np.diff(labels[order]))+1,len(labels)]
    queue=[(order[a:b],0) for a,b in zip(boundaries[:-1],boundaries[1:]) if labels[order[a]]>=0]
    accepted=[]
    details=[]
    noise_scale=np.sqrt(np.maximum(data['noise'],1e-8))
    while queue:
        ids,depth=queue.pop()
        counts=data['markers'][ids].sum(axis=0)
        original=quality(counts)
        duplicates=np.flatnonzero(counts>1)
        long=ids[data['lengths'][ids]>=2500]
        if depth>=2 or len(long)<16 or len(duplicates)<3 or original[2]<.05:
            accepted.append(ids)
            continue
        train=data['x'][long]/noise_scale
        center=train.mean(axis=0)
        projection=PCA(n_components=min(20,len(long)//4,train.shape[1]),svd_solver='full')
        z=projection.fit_transform(train-center)
        zscale=np.maximum(z.std(axis=0),.1)
        z=(z/zscale).astype(np.float64)
        query=projection.transform(data['x'][ids]/noise_scale-center)/zscale
        best=None
        for k in range(2,min(5,len(long)//8)+1):
            # Copies of the same single-copy marker supply distinct initial
            # centers where available; they are never CAMI species labels.
            mapping=np.sum(data['markers'][long]>0,axis=0)
            eligible=np.flatnonzero(mapping==k)
            initial=None
            if len(eligible):
                marker=eligible[np.argmax(np.sum(data['markers'][long][:,eligible],axis=0))]
                initial=z[data['markers'][long,marker]>0]
            model=GaussianMixture(n_components=k,covariance_type=config.get('covariance','full'),
                                  reg_covar=.05,max_iter=40,n_init=1,random_state=42,means_init=initial)
            model.fit(z)
            probability=model.predict_proba(query)
            membership=probability.argmax(axis=1)
            children=[ids[membership==i] for i in range(k)]
            children=[child for child in children if data['lengths'][child].sum()>=200000]
            if len(children)<2: continue
            scores=[quality(data['markers'][child].sum(axis=0)) for child in children]
            qsum=sum(score for score,recall,contamination in scores if recall>=.2)
            if qsum<=original[0]+.1: continue
            if best is None or qsum>best[0]: best=(qsum,children,k)
        if best is None:
            accepted.append(ids)
        else:
            details.append({'depth':depth,'before_contigs':len(ids),'k':best[2],'score_before':original[0],'score_after':best[0]})
            for child in best[1]: queue.append((child,depth+1))
    output=np.full(len(labels),-1,np.int32)
    for i,ids in enumerate(accepted): output[ids]=i
    return output,dict(wall_s=time.monotonic()-start,splits=details)
