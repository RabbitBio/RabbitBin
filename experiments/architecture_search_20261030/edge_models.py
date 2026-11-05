"""MetaCAT composition evidence on RabbitBin edges and independent candidates."""
import importlib.util
import struct
import subprocess
import time
from pathlib import Path
import faiss
import numpy as np
from scipy.stats import rankdata
from data import HERE,WORKSPACE,RESULTS,composition,cache_read,read_labels
from models import fit_sparse


def composition_probability(lengths,frequency,source,target):
    spec=importlib.util.spec_from_file_location('reference_kmer_model',WORKSPACE/'MetaCAT/MetaCAT/kmer_frequency_model.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    result=np.empty(len(source),np.float32)
    loglength=np.log10(np.clip(lengths,200,102000)).astype(np.float32)
    powers=np.stack([loglength**p for p in range(1,7)])
    for begin in range(0,len(source),32768):
        end=min(begin+32768,len(source))
        i,j=source[begin:end],target[begin:end]
        parameters=np.repeat(module.bias,end-begin,axis=1)
        for p in range(6):
            terms=np.stack((np.minimum(powers[p,i],powers[p,j]),np.maximum(powers[p,i],powers[p,j]),powers[p,i]*powers[p,j]))
            parameters+=module.coef[p]@terms
        distance=np.linalg.norm(frequency[i]-frequency[j],axis=1)
        logit=distance*parameters[0]+parameters[1]
        result[begin:end]=np.exp(-np.logaddexp(0,logit))
    return result


def graph_model(dataset,data,config):
    start=time.monotonic()
    directory=RESULTS/dataset
    with (directory/'retained.rbedge').open('rb') as f:
        magic,n,e=struct.unpack('<8sQQ',f.read(24))
        assert magic==b'RBEDGE1\0' and n==int(data['nlong'])
        edges=np.fromfile(f,dtype=[('i','<u4'),('j','<u4'),('w','<f4')],count=e)
    source,target,weight=edges['i'].copy(),edges['j'].copy(),edges['w'].copy()
    original=e
    if config.get('supplement'):
        cache=cache_read(directory/'features.cache')
        raw=cache['depth'][:n]
        ranks=rankdata(raw,axis=1).astype(np.float32)
        ranks-=ranks.mean(axis=1,keepdims=True)
        ranks/=np.maximum(np.linalg.norm(ranks,axis=1,keepdims=True),1e-8)
        index=faiss.IndexHNSWFlat(ranks.shape[1],24)
        index.hnsw.efConstruction=80
        index.hnsw.efSearch=64
        # Deterministic construction; query search can use the caller's threads.
        prior=faiss.omp_get_max_threads();faiss.omp_set_num_threads(1)
        index.add(np.ascontiguousarray(ranks))
        faiss.omp_set_num_threads(prior)
        _,neighbor=index.search(np.ascontiguousarray(ranks),25)
        a=np.repeat(np.arange(n),25);b=neighbor.ravel()
        valid=(a!=b)&(b>=0)
        code=np.unique(np.minimum(a[valid],b[valid]).astype(np.int64)*n+np.maximum(a[valid],b[valid]))
        a,b=code//n,code%n
        normalized=raw/np.maximum(raw.mean(axis=0),1e-8)
        w=np.empty(len(a),np.float32)
        for begin in range(0,len(a),16384):
            end=min(begin+16384,len(a))
            i,j=a[begin:end],b[begin:end]
            correlation=np.sum(ranks[i]*ranks[j],axis=1)
            numerator=np.minimum(normalized[i],normalized[j]).sum(axis=1)
            denominator=np.maximum(normalized[i],normalized[j]).sum(axis=1)
            w[begin:end]=np.minimum(correlation,numerator/np.maximum(denominator,1e-8))
        valid=w>.7153318629591614
        source=np.r_[source,a[valid]].astype(np.uint32)
        target=np.r_[target,b[valid]].astype(np.uint32)
        weight=np.r_[weight,w[valid]]
    comp=np.square(composition(directory/'composition',data['names'][:n],data['lengths'][:n]))
    probability=composition_probability(data['lengths'][:n],comp,source,target)
    mode=config.get('fusion','gate')
    if mode=='gate':
        weight[probability<.8]=0
    elif mode=='geometric':
        weight=np.sqrt(weight*probability)
        weight[weight<.7153318629591614]=0
    elif mode=='product':
        weight*=probability
        weight[weight<.7153318629591614]=0
    else: raise ValueError(mode)
    valid=weight>0
    source,target,weight=source[valid],target[valid],np.minimum(weight[valid],.999999)
    key=np.minimum(source,target).astype(np.int64)*n+np.maximum(source,target)
    order=np.argsort(key)
    key,weight=key[order],weight[order]
    starts=np.r_[0,np.flatnonzero(np.diff(key))+1]
    weight=np.maximum.reduceat(weight,starts)
    key=key[starts]
    graph=directory/'models'/(config['name']+'.rbedge')
    output=np.empty(len(key),dtype=[('i','<u4'),('j','<u4'),('w','<f4')])
    output['i'],output['j'],output['w']=key//n,key%n,weight
    with graph.open('wb') as f:
        f.write(struct.pack('<8sQQ',b'RBEDGE1\0',n,len(output)));output.tofile(f)
    Path(str(graph)+'.nodes.tsv').write_bytes((directory/'retained.rbedge.nodes.tsv').read_bytes())
    prefix=directory/'models'/(config['name']+'.tail')
    command=[str(HERE.parents[1]/'build/src/rabbitbin'),'bin','--load-cache',str(directory/'features.cache'),
             '--research-graph-input',str(graph),'--output',str(prefix),'--threads','64','--seed','42',
             '--min-bin-size','200000','--no-bin-fasta']
    if config.get('calibrated'): command+=['--no-recruit']
    with Path(str(prefix)+'.log').open('w') as log:
        subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
    labels=read_labels(str(prefix)+'.members.tsv',data['names'])
    details={}
    if config.get('calibrated'):
        labels,details=fit_sparse(dict(data,edge=labels),dict(initial='edge',recruit_only=True,iterations=1,balanced=True,reject=True))
    return labels,dict(wall_s=time.monotonic()-start,original_edges=original,final_edges=len(key),recruitment=details,
                       note='Reference length-dependent model uses canonical 4-mer frequencies, never PMH scores as its input.')
