"""Offline quality diagnostic with cached partitions; not end-to-end timing."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import faiss
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'architecture_search_20261030'))
from data import RESULTS,read_labels,write_labels
from models import merge_bins
from kernels import select_bins
from evaluate_selected import gold_read,evaluate

POOL=['baseline','recruit_calibrated','mixture_preserve','merge_marker','native_edge80',
      'native_edge90','native_power2','native_split50','native_edge80_calibrated','native_edge90_calibrated']

p=argparse.ArgumentParser()
p.add_argument('dataset')
p.add_argument('markers',type=Path)
p.add_argument('output',type=Path)
args=p.parse_args()
directory=RESULTS/args.dataset
with np.load(directory/'model_inputs.npz') as a:data=dict(a)
old=data['markers']
new=np.zeros_like(old)
lookup={name:i for i,name in enumerate(data['names'])}
with args.markers.open() as f:
    for line in f:
        fields=line.rstrip().split('\t')
        index=lookup.get(fields[0])
        if index is not None:new[index,list(map(int,fields[1:]))]=1
partitions={name:data['baseline'] if name=='baseline' else read_labels(directory/'models'/(name+'.members.tsv'),data['names']) for name in POOL}
data['markers']=new
faiss.omp_set_num_threads(8)
with threadpool_limits(limits=8):
    merge,detail=merge_bins(data,dict(merge_distance=1.,floor=20000,markers=True))
    # Match the original write/read label remapping and output-size gate.
    merge_file=Path(str(args.output)+'.merge.tsv')
    merge_file.parent.mkdir(parents=True,exist_ok=True)
    write_labels(merge_file,data['names'],data['lengths'],merge)
    partitions['merge_marker']=read_labels(merge_file,data['names'])
    labels,detail=select_bins(data,partitions)
write_labels(args.output,data['names'],data['lengths'],labels)
# Truth is used only after membership has been finalized and written.
truth,sizes=gold_read(Path('/home/bigssd/zt/runs/cami2_benchmark')/args.dataset/'prep/gold_len.binning')
report=evaluate(args.output,truth,sizes)
report.update(dataset=args.dataset,old_markers=int(old.sum()),new_markers=int(new.sum()),
              marker_intersection=int(np.count_nonzero(old & new)),
              cached_diagnostic_only=True,marker_path=str(args.markers))
Path(str(args.output)+'.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report),flush=True)
