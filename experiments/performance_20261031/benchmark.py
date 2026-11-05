#!/usr/bin/env python3
"""Sequential benchmark, cold input by default; truth is outside the timer.

Dataset names configure file locations in this driver, never algorithm choices.
Each timed command starts run_pipeline.py with a new output directory.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--data-root',default=Path('/home/bigssd/zt/cami2'),type=Path)
    parser.add_argument('--bam-root',default=Path('/home/bigssd/zt/CAMI2_remap_bams'),type=Path)
    parser.add_argument('--gold-root',default=Path('/home/bigssd/zt/runs/cami2_benchmark'),type=Path)
    parser.add_argument('--datasets',nargs='+',default=['marine','plant_associated','strain_madness'],
                        choices=['marine','plant_associated','strain_madness'])
    parser.add_argument('--repeats',default=1,type=int)
    parser.add_argument('--cache-modes',nargs='+',choices=['cold','warm'],default=['cold'],
                        help='cold is the acceptance condition; warm is an optional diagnostic')
    parser.add_argument('--threads',default=64,type=int)
    args=parser.parse_args()
    if args.repeats<1:parser.error('repeats must be positive')
    args.output=args.output.resolve()
    args.output.mkdir(parents=True,exist_ok=False)
    # The external evaluator is idle during timing; avoid creating a large
    # BLAS pool just by importing it. The timed runner sets its own budgets.
    for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[name]='1'
    sys.path.insert(0,str(HERE.parent/'architecture_search_20261030'))
    from evaluate_selected import gold_read,evaluate
    rows=[]
    for dataset in args.datasets:
        assembly=args.data_root/dataset/f'CAMI2_{dataset}_GoldStandardAssembly.fasta'
        bams=args.bam_root/dataset/'bam.list'
        gold=args.gold_root/dataset/'prep/gold_len.binning'
        for repeat in range(1,args.repeats+1):
            completed=[]
            for cache in args.cache_modes:
                name=f'{dataset}_{cache}_{repeat}'
                directory=args.output/name
                measurement=args.output/(name+'.measure.json')
                command=[sys.executable,HERE/'measure.py','--output',measurement]
                if cache=='cold':command+=['--evict-inputs',assembly,bams]
                command+=['--',sys.executable,HERE/'run_pipeline.py','--assembly',assembly,
                          '--bam-list',bams,'--output',directory,'--threads',args.threads]
                print('START',name,flush=True)
                with (args.output/(name+'.log')).open('w') as log:
                    subprocess.run(list(map(str,command)),stdout=log,stderr=subprocess.STDOUT,check=True)
                metric=json.loads(measurement.read_text())
                completed.append((directory,cache,metric))
                print(name,'wall_s',round(metric['wall_s'],3),
                      'peak_tree_rss_mib',round(metric['peak_tree_rss_mib'],1),flush=True)
            # Evaluation and its inputs are outside the pipeline and its timer.
            truth,sizes=gold_read(gold)
            for directory,cache,metric in completed:
                quality=evaluate(directory/'final.members.tsv',truth,sizes)
                (directory/'evaluation.json').write_text(json.dumps(quality,indent=2)+'\n')
                run=json.loads((directory/'run.json').read_text())
                row=dict(dataset=dataset,repeat=repeat,input_cache=cache,wall_s=metric['wall_s'],
                         cpu_s=metric['cpu_s'],peak_tree_rss_mib=metric['peak_tree_rss_mib'],
                         input_block_operations=metric['input_block_operations'],quality=quality,
                         stages_s=run['stages_s'],run=str(directory/'run.json'),
                         measurement=str(args.output/(directory.name+'.measure.json')),
                         gold_sha256=hashlib.sha256(gold.read_bytes()).hexdigest())
                rows.append(row)
                print(dataset,cache,'HQ',quality['hq_bins'],'SHA',quality['membership_sha256'],flush=True)
            (args.output/'results.json').write_text(json.dumps(rows,indent=2)+'\n')


if __name__=='__main__':main()
