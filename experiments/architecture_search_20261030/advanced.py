"""Additional fixed comparisons: full-covariance mixture and nonlinear feedback."""
import importlib.util
import time
import numpy as np
from scipy.special import logsumexp
from sklearn.cluster import MiniBatchKMeans
from data import WORKSPACE
from models import compact, fit_sparse


def upstream_mixture(data, config):
    start = time.monotonic()
    path = WORKSPACE/'MetaCAT/MetaCAT/swdpgmm_cpu.py'
    spec = importlib.util.spec_from_file_location('reference_swdpgmm',path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    labels = compact(data['split'],data['lengths'],200000)
    x = data['x'].copy()
    if config.get('compact'):
        cov = x[:,32:]
        center = cov.mean(axis=0)
        values,vectors = np.linalg.eigh(np.cov(cov.T))
        cov = (cov-center) @ vectors[:,-min(24,cov.shape[1]):]
        x = np.concatenate((x[:,:32],cov),axis=1).astype(np.float32)
    if config.get('independent'):
        # Estimate K from observed SCG multiplicities, never from CAMI truth.
        multiplicity = np.sum(data['markers'][:int(data['nlong'])] > 0,axis=0)
        k = max(2,int(np.median(multiplicity[multiplicity>0])))
        model = MiniBatchKMeans(n_clusters=k,random_state=42,batch_size=4096,n_init=1,max_iter=30)
        labels = model.fit_predict(x).astype(np.int32)
    # Official implementation requires descending length order.
    order = np.argsort(-data['lengths'].astype(np.int64),kind='stable')
    model = module.SWDPGMM(minW=2,maxIterations=config.get('iterations',6),batchSize=4096)
    result = model.main(x[order],(data['lengths'][order]/1000).astype(np.float32),labels[order]+1)
    output = np.empty(len(labels),np.int32)
    output[order] = result
    return output,dict(wall_s=time.monotonic()-start,components=int(model.k),dimensions=x.shape[1],
                       upstream=str(path),init='SCG-count MiniBatchKMeans' if config.get('independent') else 'RabbitBin split cores')


class TinyEncoder:
    """CPU deterministic autoencoder; deliberately not a VAE reproduction."""
    def __init__(self, d, hidden=64, latent=32, seed=42):
        rng=np.random.default_rng(seed)
        self.p={
            'w1':(rng.normal(size=(d,hidden))/np.sqrt(d)).astype(np.float32),'b1':np.zeros(hidden,np.float32),
            'w2':(rng.normal(size=(hidden,latent))/np.sqrt(hidden)).astype(np.float32),'b2':np.zeros(latent,np.float32),
            'w3':(rng.normal(size=(latent,d))/np.sqrt(latent)).astype(np.float32),'b3':np.zeros(d,np.float32)}
        self.m={k:np.zeros_like(v) for k,v in self.p.items()}
        self.v={k:np.zeros_like(v) for k,v in self.p.items()}
        self.step=0

    def forward(self,x):
        h=np.tanh(x@self.p['w1']+self.p['b1'])
        z=h@self.p['w2']+self.p['b2']
        reconstruction=z@self.p['w3']+self.p['b3']
        return h,z,reconstruction

    def gradient(self,x,target,extra=None):
        h,z,reconstruction=self.forward(x)
        residual=(reconstruction-target)/(len(x)*x.shape[1])
        dz=residual@self.p['w3'].T
        if extra is not None: dz+=extra
        dh=(dz@self.p['w2'].T)*(1-h*h)
        grads={'w1':x.T@dh,'b1':dh.sum(axis=0),'w2':h.T@dz,'b2':dz.sum(axis=0),
               'w3':z.T@residual,'b3':residual.sum(axis=0)}
        return grads,float(np.mean((reconstruction-target)**2)/2)

    def update(self,grads,lr=.001):
        self.step+=1
        for k,g in grads.items():
            g=np.clip(g,-1,1)
            self.m[k]=.9*self.m[k]+.1*g
            self.v[k]=.999*self.v[k]+.001*g*g
            self.p[k]-=lr*(self.m[k]/(1-.9**self.step))/(np.sqrt(self.v[k]/(1-.999**self.step))+1e-8)

    def encode(self,x):
        return self.forward(x)[1]


def dec_gradient(z, centers, frequency):
    # Student-t alpha=1 with DEC q^2/f target, treated as a stopped target.
    distance=np.maximum(np.sum(z*z,axis=1)[:,None]+np.sum(centers*centers,axis=1)-2*z@centers.T,0)
    inverse=1/(1+distance)
    q=inverse/inverse.sum(axis=1,keepdims=True)
    p=q*q/np.maximum(frequency,1e-5)
    p/=p.sum(axis=1,keepdims=True)
    coefficient=2*(p-q)*inverse/len(z)
    gradient=z*coefficient.sum(axis=1,keepdims=True)-coefficient@centers
    center_gradient=centers*coefficient.sum(axis=0)[:,None]-coefficient.T@z
    loss=float(np.mean(np.sum(p*(np.log(p+1e-20)-np.log(q+1e-20)),axis=1)))
    return gradient.astype(np.float32),center_gradient.astype(np.float32),q,loss


def neural_model(data,config):
    start=time.monotonic()
    n=int(data['nlong'])
    x=data['x'].copy()
    center=x[:n].mean(axis=0)
    scale=np.maximum(x[:n].std(axis=0),np.sqrt(data['noise']))
    x=np.clip((x-center)/scale,-8,8)
    fragments=np.clip((data['fragments']-center)/scale,-8,8)
    rng=np.random.default_rng(42)
    indices=np.arange(len(fragments))
    if len(indices)>40000: indices=rng.choice(indices,40000,replace=False)
    model=TinyEncoder(x.shape[1])
    history=[]
    # Denoising reconstruction uses independent measured halves of one parent.
    # Symmetric directions avoid copying the parent's coverage into a fragment.
    for epoch in range(12):
        rng.shuffle(indices)
        losses=[]
        for begin in range(0,len(indices),1024):
            chosen=indices[begin:begin+1024]
            half=epoch%2
            grads,loss=model.gradient(fragments[chosen,half],fragments[chosen,1-half])
            model.update(grads)
            losses.append(loss)
        history.append({'phase':'pretrain','epoch':epoch+1,'loss':float(np.mean(losses))})
    labels=compact(data['split'],data['lengths'],200000)
    if config.get('feedback'):
        z=model.encode(x)
        good=labels>=0
        k=int(labels.max())+1
        weights=data['lengths'][good]/2500
        mass=np.bincount(labels[good],weights=weights,minlength=k)
        centers=np.zeros((k,z.shape[1]),np.float32)
        np.add.at(centers,labels[good],z[good]*weights[:,None])
        centers/=np.maximum(mass[:,None],1)
        train=np.flatnonzero((labels>=0)&(data['lengths']>=2500))
        if len(train)>40000: train=rng.choice(train,40000,replace=False)
        for epoch in range(6):
            frequency=np.zeros(k,np.float32)
            for begin in range(0,len(train),2048):
                _,_,q,_=dec_gradient(model.encode(x[train[begin:begin+2048]]),centers,np.ones(k,np.float32))
                frequency+=q.sum(axis=0)
            rng.shuffle(train)
            losses=[]
            for begin in range(0,len(train),1024):
                rows=train[begin:begin+1024]
                gradient,cgradient,_,loss=dec_gradient(model.encode(x[rows]),centers,frequency)
                grads,_=model.gradient(x[rows],x[rows],gradient)
                model.update(grads,lr=.0005)
                if config.get('move_centers'): centers-=.01*cgradient
                losses.append(loss)
            history.append({'phase':'DEC','epoch':epoch+1,'loss':float(np.mean(losses))})
    embedded=model.encode(x)
    fragment_embedding=model.encode(fragments.reshape(-1,x.shape[1])).reshape(-1,2,32)
    # Keep original coverage as an explicit block; the encoder is a nonlinear
    # joint composition block, not a claim of independent observations.
    transformed=dict(data)
    transformed['x']=np.concatenate((embedded,data['x'][:,32:]),axis=1)
    transformed['fragments']=np.concatenate((fragment_embedding,data['fragments'][:,:,32:]),axis=2)
    difference=np.square(fragment_embedding[:,0]-fragment_embedding[:,1])
    scaled=difference/(2500*np.sum(1/data['fragment_lengths'],axis=1)[:,None])
    noise=np.mean(np.minimum(scaled,np.quantile(scaled,.95,axis=0)),axis=0)
    transformed['noise']=np.r_[np.maximum(noise,1e-6),data['noise'][32:]]
    labels,details=fit_sparse(transformed,dict(iterations=6,balanced=True,anchors=True))
    details.update(training=history,wall_with_training_s=time.monotonic()-start,
                   note='Small CPU denoising autoencoder + optional DEC-inspired stopped targets; not official DecBin/VAE reproduction.')
    return labels,details
