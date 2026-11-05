#!/usr/bin/env python3
"""Independent reporting ONLY: never imported by fitting or candidate selection."""
import csv
import hashlib
import json
from collections import Counter,defaultdict
from pathlib import Path
from data import HERE,RESULTS,WORKSPACE

METHODS=('baseline','recruit_calibrated','merge_marker_recruit','recursive_repaired',
         'ensemble_multiresolution','ensemble_consensus','ensemble_consensus_all','consensus_all_recruit')


def gold_read(path):
    truth={};sizes=Counter()
    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith(('@','#')):continue
            name,genome,_,length=line.rstrip().split('\t')[:4]
            if name in truth:raise ValueError('duplicate truth contig')
            truth[name]=(genome,int(length));sizes[genome]+=int(length)
    return truth,sizes


def evaluate(path,truth,sizes,metacat=False):
    bins=defaultdict(Counter);seen=set()
    with path.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            name=row['Sequence ID' if metacat else 'SequenceName']
            label=row['Cluster ID' if metacat else 'BinNum']
            if name in seen:raise ValueError('duplicate predicted contig')
            seen.add(name)
            genome,length=truth[name]
            bins[label][genome]+=length
    bins={label:counts for label,counts in bins.items() if sum(counts.values())>=200000}
    total=sum(sizes.values());assigned=0;correct=0;hq=0;hq_genomes=set();best=Counter()
    for counts in bins.values():
        genome,tp=max(counts.items(),key=lambda x:(x[1],x[0]))
        bp=sum(counts.values());assigned+=bp;correct+=tp
        if tp/bp>.95 and tp/sizes[genome]>.9:
            hq+=1;hq_genomes.add(genome)
        for genome,bp in counts.items():best[genome]=max(best[genome],bp)
    return dict(bins=len(bins),hq_bins=hq,hq_genomes=len(hq_genomes),
                weighted_precision=correct/assigned if assigned else 0.,
                micro_recall=correct/total,best_bin_weighted_recall=sum(best.values())/total,
                macro_completeness=sum(best[g]/bp for g,bp in sizes.items())/len(sizes),
                assigned_fraction=assigned/total,assigned_bp=assigned,gold_bp=total,
                membership_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),membership_path=str(path))


def main():
    rows=[]
    for dataset in ('marine','plant_associated','strain_madness'):
        gold=Path('/home/bigssd/zt/runs/cami2_benchmark')/dataset/'prep/gold_len.binning'
        truth,sizes=gold_read(gold)
        for method in (*METHODS,'MetaCAT_v1.0.6'):
            path=(WORKSPACE/'MetaCAT/benchmark_cami2/runs_from_bam'/dataset/'metacat.mapping' if method.startswith('MetaCAT')
                  else RESULTS/dataset/('baseline.members.tsv' if method=='baseline' else 'models/'+method+'.members.tsv'))
            result=evaluate(path,truth,sizes,method.startswith('MetaCAT'))
            result.update(dataset=dataset,method=method,gold_sha256=hashlib.sha256(gold.read_bytes()).hexdigest())
            rows.append(result)
            print(dataset,method,result['hq_bins'],result['hq_genomes'],round(result['weighted_precision'],4),round(result['micro_recall'],4),flush=True)
    output=dict(protocol='Gold bp, HQ comp>90%, purity>95%, output>=200kb; all gold contigs in denominator.',
        definitions={'weighted_precision':'sum bin dominant-genome bp / assigned bp',
                     'micro_recall':'sum bin dominant-genome bp / all gold bp; fragmentation insensitive',
                     'best_bin_weighted_recall':'sum over genomes of maximum bp in a single evaluated bin / all gold bp',
                     'macro_completeness':'mean over all gold genomes of maximum bp in any evaluated bin / genome gold bp'},
        rows=rows)
    (HERE/'selected_metrics.json').write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':main()
