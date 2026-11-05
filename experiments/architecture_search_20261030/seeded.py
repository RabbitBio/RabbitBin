"""Marker-constrained initialization, independent of the Fisher-LPA partition."""
import time
import numpy as np
from data import RESULTS
from ensemble import quality
from models import nearest, fit_sparse


def seed_partition(data, coverage_weight=.5):
    n=int(data['nlong'])
    ids=np.flatnonzero((data['markers'][:n].sum(axis=1)>0)&(data['lengths'][:n]>=2500))
    x=data['x'][ids]
    lengths=data['lengths'][ids]
    markers=data['markers'][ids].copy()
    cscale=np.maximum(x[:,:32].std(axis=0),1e-4)
    dscale=np.maximum(x[:,32:].std(axis=0),1e-4)
    neighbor=np.concatenate((nearest(x[:,:32]/cscale,x[:,:32]/cscale,16),
                             nearest(x[:,32:]/dscale,x[:,32:]/dscale,16)),axis=1)
    source=np.repeat(np.arange(len(ids)),neighbor.shape[1])
    target=neighbor.ravel()
    take=source<target
    code=np.unique(source[take].astype(np.int64)*len(ids)+target[take])
    source,target=code//len(ids),code%len(ids)
    # Same calibrated measurement differences, but SCG copies prevent unions.
    variance=data['noise']*(2500/lengths[source,None]+2500/lengths[target,None])
    standardized=np.square(x[source]-x[target])/np.maximum(variance,1e-8)
    distance=(1-coverage_weight)*standardized[:,:32].mean(axis=1)+coverage_weight*standardized[:,32:].mean(axis=1)
    conflict=np.any((markers[source]>0)&(markers[target]>0),axis=1)
    distance[conflict]=np.inf
    uf=np.arange(len(ids))
    centroid=x.copy()
    mass=lengths.astype(np.float32).copy()
    def root(i):
        while uf[i]!=i:
            uf[i]=uf[uf[i]]
            i=uf[i]
        return i
    merges=0
    for pos in np.argsort(distance):
        if distance[pos]>6: break
        i,j=root(source[pos]),root(target[pos])
        if i==j or np.any((markers[i]>0)&(markers[j]>0)): continue
        # Bound chaining using group profiles with a minimum sampling variance.
        variance=data['noise']*(2500/max(mass[i],2500)+2500/max(mass[j],2500)+.5)
        delta=(centroid[i]-centroid[j])**2/np.maximum(variance,1e-8)
        d=(1-coverage_weight)*delta[:32].mean()+coverage_weight*delta[32:].mean()
        if d>6: continue
        total=mass[i]+mass[j]
        centroid[i]=(centroid[i]*mass[i]+centroid[j]*mass[j])/total
        mass[i]=total
        markers[i]+=markers[j]
        uf[j]=i
        merges+=1
    labels=np.full(len(data['names']),-1,np.int32)
    mapping={}
    scores=[]
    for local,global_id in enumerate(ids):
        parent=root(local)
        if parent not in mapping:
            mapping[parent]=len(mapping)
            scores.append(quality(markers[parent])[0])
        labels[global_id]=mapping[parent]
    return labels,dict(seed_contigs=len(ids),seed_components=len(mapping),merges=merges,
                       seed_quality_sum=float(sum(scores)),coverage_weight=coverage_weight)


def fit_seeded(data,config):
    start=time.monotonic()
    alternatives=[]
    for weight in ([.25,.5,.75] if config.get('auto_weight') else [config.get('coverage_weight',.5)]):
        labels,details=seed_partition(data,weight)
        alternatives.append((labels,details))
    # Quality-based model selection uses only marker observations, not CAMI gold.
    labels,details=max(alternatives,key=lambda pair:pair[1]['seed_quality_sum'])
    transformed=dict(data,seed_labels=labels)
    params=dict(initial='seed_labels',floor=10000,iterations=6,balanced=True,markers=True,
                reject=True,preserve=False,anchors=False,min_p=.9)
    labels,mixture=fit_sparse(transformed,params)
    return labels,dict(seeds=details,seed_alternatives=[item[1] for item in alternatives],
                       mixture=mixture,wall_s=time.monotonic()-start)
