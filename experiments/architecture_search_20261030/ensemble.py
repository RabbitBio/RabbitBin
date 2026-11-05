"""Marker-scored candidate-bin selection, without reference genome labels."""
import heapq
import time
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from data import RESULTS, read_labels


def quality(counts):
    scores=[]
    for begin,end in ((0,55),(16,120)):
        c=counts[begin:end]
        unique=np.count_nonzero(c>0)
        recall=unique/(end-begin)
        duplicate=np.maximum(c-1,0).sum()
        contamination=duplicate/max(unique,1)
        score=recall-.5*np.count_nonzero(c>1)/max(unique,1)-.5*duplicate/(end-begin)
        scores.append((score,recall,contamination))
    return max(scores)


def vote_candidates(candidates,partitions,lengths,short_fraction):
    """Reconcile matched long cores, with one vote per input partition.

    Agreement among related methods is a stability heuristic, not an estimate
    of biological correctness. Reference genomes are never consulted.
    """
    tables=[]
    for labels in partitions:
        groups={}
        order=np.argsort(labels,kind='stable')
        boundaries=np.r_[0,np.flatnonzero(np.diff(labels[order]))+1,len(labels)]
        for left,right in zip(boundaries[:-1],boundaries[1:]):
            ids=order[left:right]
            if labels[ids[0]]>=0:groups[int(labels[ids[0]])]=ids
        valid=labels>=0
        size=np.bincount(labels[valid],weights=lengths[valid]*(lengths[valid]>=2500),minlength=int(labels.max())+1)
        tables.append((labels,groups,size))
    extra=[]
    for original in candidates:
        core=original[lengths[original]>=2500]
        core_bp=lengths[core].sum()
        if not core_bp:continue
        matched=[]
        for labels,groups,size in tables:
            valid=labels[core]>=0
            if not valid.any():continue
            overlap=np.bincount(labels[core[valid]],weights=lengths[core[valid]],minlength=len(size))
            dice=2*overlap/np.maximum(core_bp+size,1)
            best=int(dice.argmax())
            if dice[best]>=.8:matched.append(groups[best])
        if len(matched)<3:continue
        ids,votes=np.unique(np.concatenate(matched),return_counts=True)
        threshold=np.where(lengths[ids]>=2500,max(2,int(np.ceil(.5*len(matched)))),
                           max(2,int(np.ceil(short_fraction*len(matched)))))
        ids=ids[votes>=threshold]
        if lengths[ids].sum()>=200000:extra.append(ids)
    return extra


def select_bins(dataset,data,config):
    start=time.monotonic()
    candidates=[]
    provenance=[]
    partitions=[]
    for method in config['pool']:
        if method=='baseline':
            labels=data['baseline']
        else:
            path=RESULTS/dataset/'models'/(method+'.members.tsv')
            if not path.exists():
                raise ValueError('missing candidate source '+str(path))
            labels=read_labels(path,data['names'])
        partitions.append(labels)
        order=np.argsort(labels,kind='stable')
        boundaries=np.r_[0,np.flatnonzero(np.diff(labels[order]))+1,len(labels)]
        for left,right in zip(boundaries[:-1],boundaries[1:]):
            ids=order[left:right]
            if labels[ids[0]]<0 or data['lengths'][ids].sum()<200000: continue
            candidates.append(ids)
            provenance.append(method)
    if config.get('vote_fraction'):
        extra=vote_candidates(candidates,partitions,data['lengths'],config['vote_fraction'])
        candidates.extend(extra)
        provenance.extend(['reconciled_votes']*len(extra))
    n=len(data['names'])
    counts=np.stack([data['markers'][ids].sum(axis=0) for ids in candidates]).astype(np.int32)
    sizes=np.array([data['lengths'][ids].sum() for ids in candidates],np.int64)
    original_size=sizes.copy()
    owners=csr_matrix((np.ones(sum(map(len,candidates)),np.uint8),
                      (np.concatenate(candidates),np.repeat(np.arange(len(candidates)),[len(c) for c in candidates]))),
                     shape=(n,len(candidates)))
    agreement=np.ones(len(candidates),np.float32)
    if config.get('consensus'):
        # Match the long-contig core, so legitimate new short recruitment is
        # not penalized merely for being absent from other partitions.
        core_weight=data['lengths'].astype(np.float64)*(data['lengths']>=2500)
        core_sizes=np.asarray(owners.T@core_weight).ravel()
        agreement.fill(0)
        for partition in partitions:
            valid=np.flatnonzero(partition>=0)
            k=int(partition.max())+1
            assignment=csr_matrix((core_weight[valid],(valid,partition[valid])),shape=(n,k))
            total=np.asarray(assignment.sum(axis=0)).ravel()
            intersection=(owners.T@assignment).tocoo()
            dice=2*intersection.data/np.maximum(core_sizes[intersection.row]+total[intersection.col],1)
            best=np.zeros(len(candidates),np.float32)
            np.maximum.at(best,intersection.row,dice.astype(np.float32))
            agreement+=best/len(partitions)
    version=np.zeros(len(candidates),np.int64)
    assigned=np.full(n,-1,np.int32)
    queue=[]
    accepted=[]
    def priority(i):
        score,recall,contamination=quality(counts[i])
        score-=config.get('consensus',0)*(1-agreement[i])
        # Fixed biological proxy; CAMI HQ is not used by this selector.
        high=int(recall>.9 and contamination<.05 and agreement[i]>=.5)
        return (-high,-score,-recall,-sizes[i],i,int(version[i]))
    for i in range(len(candidates)): heapq.heappush(queue,priority(i))
    while queue:
        *_,i,v=heapq.heappop(queue)
        if v!=version[i] or sizes[i]<200000: continue
        score,recall,contamination=quality(counts[i])
        if recall<.2 or score<=0: continue
        ids=candidates[i]
        ids=ids[assigned[ids]<0]
        if not len(ids): continue
        if config.get('whole_only') and sizes[i]!=original_size[i]: continue
        label=len(accepted)
        assigned[ids]=label
        accepted.append({'source':provenance[i],'score':score,'marker_recall':recall,
                         'marker_contamination':contamination,'bp':int(sizes[i]),'core_agreement':float(agreement[i])})
        # Update marker counts and bp of every candidate touched by this choice.
        affected=owners[ids]
        removed_marker=affected.T@data['markers'][ids]
        removed_bp=np.asarray(affected.T@data['lengths'][ids]).ravel().astype(np.int64)
        changed=np.flatnonzero(removed_bp)
        counts[changed]-=removed_marker[changed]
        sizes[changed]-=removed_bp[changed]
        version[changed]+=1
        for j in changed:
            if sizes[j]>=200000: heapq.heappush(queue,priority(j))
    return assigned,dict(wall_s=time.monotonic()-start,candidate_bins=len(candidates),accepted=accepted,
                        note='Marker-derived selection only; generation costs of every candidate must be counted.')
