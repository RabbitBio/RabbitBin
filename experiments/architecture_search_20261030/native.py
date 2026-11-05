"""Uniform native-graph controls and their calibrated recruitment variants."""
import os
import subprocess
import time
from pathlib import Path
from data import HERE,RESULTS,read_labels
from models import fit_sparse


def run_native(dataset,data,config):
    start=time.monotonic()
    prefix=RESULTS/dataset/'models'/(config['name']+'.native')
    command=[str(HERE.parents[1]/'build/src/rabbitbin'),'bin','--load-cache',str(RESULTS/dataset/'features.cache'),
             '--output',str(prefix),'--threads','64','--seed','42','--min-bin-size','200000','--no-bin-fasta']
    if config.get('edge'): command+=['--min-edge-score',str(config['edge'])]
    if config.get('split'): command+=['--split-silhouette',str(config['split'])]
    if config.get('calibrated'): command+=['--no-recruit']
    environment=dict(os.environ)
    environment['RABBIT_EDGE_POWER']=str(config.get('power',1.))
    with Path(str(prefix)+'.log').open('w') as log:
        subprocess.run(command,env=environment,stdout=log,stderr=subprocess.STDOUT,check=True)
    labels=read_labels(str(prefix)+'.members.tsv',data['names'])
    details={}
    if config.get('calibrated'):
        labels,details=fit_sparse(dict(data,native=labels),dict(initial='native',recruit_only=True,iterations=1,balanced=True,reject=True))
    return labels,dict(wall_s=time.monotonic()-start,refinement=details)
