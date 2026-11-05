#!/usr/bin/env python3
"""Reproduce selected partitions and verify default C++ outputs from frozen caches."""
import hashlib
import json
import subprocess
import time
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from data import HERE,RESULTS,write_labels
from ensemble import select_bins
from run import CONFIGS


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    records=[]
    for dataset in ('marine','plant_associated','strain_madness'):
        directory=RESULTS/dataset
        output=directory/'verification';output.mkdir(exist_ok=True)
        prefix=output/'current_default'
        binary=HERE.parents[1]/'build/src/rabbitbin'
        with prefix.with_suffix('.log').open('w') as log:
            subprocess.run([str(binary),'bin','--load-cache',str(directory/'features.cache'),
                '--output',str(prefix),'--threads','64','--seed','42','--min-bin-size','200000','--no-bin-fasta'],
                stdout=log,stderr=subprocess.STDOUT,check=True)
        actual=Path(str(prefix)+'.members.tsv');expected=directory/'baseline.members.tsv'
        assert actual.read_bytes()==expected.read_bytes(),dataset+' default changed'
        records.append(dict(dataset=dataset,method='current_default',byte_identical=True,
                            members_sha256=sha(actual),binary_sha256=sha(binary)))
        with np.load(directory/'model_inputs.npz') as arrays:data={k:arrays[k] for k in arrays.files}
        for method in ('ensemble_multiresolution','ensemble_consensus'):
            start=time.monotonic()
            with threadpool_limits(limits=4):labels,detail=select_bins(dataset,data,CONFIGS[method])
            actual=output/(method+'.members.tsv');expected=directory/'models'/(method+'.members.tsv')
            write_labels(actual,data['names'],data['lengths'],labels)
            assert actual.read_bytes()==expected.read_bytes(),dataset+' '+method+' changed'
            sources={source:sha(directory/('baseline.members.tsv' if source=='baseline' else 'models/'+source+'.members.tsv'))
                     for source in CONFIGS[method]['pool']}
            records.append(dict(dataset=dataset,method=method,byte_identical=True,wall_s=time.monotonic()-start,
                members_sha256=sha(actual),candidate_source_hashes=sources,
                note='Selection replay only. Cached candidate generation and preprocessing costs excluded.'))
        print(dataset,'default parity and selected-partition replay passed',flush=True)
    (HERE/'verification.json').write_text(json.dumps(records,indent=2)+'\n')


if __name__=='__main__':main()
