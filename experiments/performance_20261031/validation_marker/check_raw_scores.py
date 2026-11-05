#!/usr/bin/env python3
"""Isolated score regression; input candidate streams are NOT performance inputs.

Run once with --backend stock and once with --backend scores --compare STOCK.pkl.
The stream is marker_seed --stream's RBHITS01 output. No timing from this script
is an end-to-end result. A fresh process is required for each backend.
"""
import argparse
import concurrent.futures
import ctypes
import hashlib
import json
from pathlib import Path
import pickle
import struct
import sys
import time

HERE=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--backend',choices=['stock','scores','full'],required=True)
p.add_argument('--stream',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
p.add_argument('--compare',type=Path)
p.add_argument('--threads',type=int,default=16)
args=p.parse_args()
sys.path.insert(0,str(HERE))
if args.backend!='stock':
    from hmm_backend import pyhmmer,_set_score_only
else:
    import pyhmmer
from markers import METACAT,profile_database
hmms,thresholds,_=profile_database(METACAT/'markers.gz')
amino=pyhmmer.easel.Alphabet.amino()
blocks=[{} for _ in hmms]
with args.stream.open('rb') as stream:
    assert stream.read(8)==b'RBHITS01'
    while True:
        n=struct.unpack('<Q',stream.read(8))[0]
        if not n:break
        raw=stream.read(n);assert len(raw)==n
        lines=raw.splitlines();assert len(lines)%2==0
        for i in range(0,len(lines),2):
            profile,name=lines[i][1:].split(b':',1)
            blocks[int(profile)].setdefault(lines[i+1],name.decode())

def run(profile):
    if args.backend!='stock':_set_score_only(args.backend=='scores')
    cutoff=thresholds[hmms[profile].accession]
    block=pyhmmer.easel.DigitalSequenceBlock(amino,[
        pyhmmer.easel.TextSequence(name=name,sequence=sequence.decode()).digitize(amino)
        for sequence,name in blocks[profile].items()])
    pipeline=pyhmmer.plan7.Pipeline(amino,T=cutoff,incT=cutoff,Z=1)
    result={}
    for begin in range(0,len(block),128):
        pipeline.clear();pipeline.T=cutoff;pipeline.incT=cutoff;pipeline.Z=1
        for hit in pipeline.search_hmm(hmms[profile],block[begin:begin+128]):
            result[hit.name]=(hit.score,hit.pre_score,hit.sum_score,bool(hit.reported),bool(hit.included))
    return result

start=time.monotonic()
with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as pool:
    results=list(pool.map(run,range(len(hmms))))
summary=dict(backend=args.backend,diagnostic_seconds=time.monotonic()-start,
             candidates=sum(map(len,blocks)),hits=sum(map(len,results)),profiles=len(hmms),
             stream=str(args.stream),score_fields=['score','pre_score','sum_score','reported','included'])
if args.compare:
    # Only locally produced regression results should be passed to --compare.
    expected=pickle.loads(args.compare.read_bytes())
    assert len(expected)==len(results)
    difference_count=sum(a.get(name)!=b.get(name)
                         for a,b in zip(expected,results) for name in a.keys()|b.keys())
    summary['difference_count']=difference_count
    assert not difference_count,summary
args.output.with_suffix('.pkl').write_bytes(pickle.dumps(results))
args.output.with_suffix('.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary))
