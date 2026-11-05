#!/usr/bin/env python3
"""Collect every experiment, including failures and exploratory timing."""
import csv
import json
import re
from pathlib import Path
from data import HERE,RESULTS
from run import CONFIGS


def parse(path):
    text=path.read_text()
    patterns={
        'hq':r'HQ \(comp>0.90,pur>0.95\): (\d+)',
        'mq':r'MQ \(comp>0.70,pur>0.90\): (\d+)',
        'bins':r'predicted bins\s*:\s*(\d+)',
        'weighted_precision':r'weighted purity \(bp\)\s*:\s*([\d.]+)',
        'macro_completeness':r'avg completeness/genome:\s*([\d.]+)',
    }
    return {k:float(re.search(pattern,text).group(1)) if k in ('weighted_precision','macro_completeness') else int(re.search(pattern,text).group(1)) for k,pattern in patterns.items()}


def main():
    records=[]
    for dataset in ('marine','plant_associated','strain_madness'):
        for method in ('baseline',*CONFIGS):
            prefix=RESULTS/dataset/('baseline' if method=='baseline' else 'models/'+method)
            amber=Path(str(prefix)+'.amber')
            row={'dataset':dataset,'method':method,'status':'pending'}
            if amber.exists():
                row.update(parse(amber),status='complete')
                timing=Path(str(prefix)+'.time').read_text()
                row['wall_s']=float(re.search(r'wall_s=([\d.]+)',timing).group(1))
                row['peak_rss_mib']=int(re.search(r'peak_kb=(\d+)',timing).group(1))/1024
                row['timing_scope']='BAM-to-members' if method=='baseline' else 'cached mechanism; missing prerequisite costs'
            elif Path(str(prefix)+'.log').exists():
                row['status']='running_or_failed'
            records.append(row)
    fields=['dataset','method','status','hq','mq','bins','weighted_precision','macro_completeness','wall_s','peak_rss_mib','timing_scope']
    with (HERE/'results.tsv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t')
        writer.writeheader();writer.writerows(records)
    (HERE/'results.json').write_text(json.dumps(records,indent=2)+'\n')
    for dataset in ('marine','plant_associated','strain_madness'):
        done=[r for r in records if r['dataset']==dataset and r['status']=='complete']
        print(dataset,len(done),'completed; best exploratory HQ:',[(r['method'],r['hq']) for r in sorted(done,key=lambda r:-r['hq'])[:5]])


if __name__=='__main__': main()
