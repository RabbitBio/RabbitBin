"""Rebuild candidate graphs with a larger fixed neighbor budget."""
import subprocess
import time
from pathlib import Path
from data import HERE,RESULTS,read_labels
from models import fit_sparse


def wide_model(dataset,data,config):
    start=time.monotonic()
    directory=RESULTS/dataset
    base=directory/('wide'+str(config.get('edges',400)))
    rb=HERE.parents[1]/'build/src/rabbitbin'
    if not Path(str(base)+'.done').exists():
        command=[str(rb),'bin','--assembly',f'/home/bigssd/zt/cami2/{dataset}/CAMI2_{dataset}_GoldStandardAssembly.fasta',
                 '--bam-list',f'/home/bigssd/zt/CAMI2_remap_bams/{dataset}/bam.list','--output',str(base),
                 '--save-cache',str(base)+'.cache','--max-edges',str(config.get('edges',400)),
                 '--threads','64','--seed','42','--min-bin-size','200000','--no-bin-fasta']
        with Path(str(base)+'.log').open('w') as log:
            subprocess.run(['/usr/bin/time','-f','wall_s=%e peak_kb=%M','-o',str(base)+'.time',*command],
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        Path(str(base)+'.done').write_text('fresh BAM, fixed neighbor budget\n')
    if config.get('calibrated'):
        prefix=directory/'models'/(config['name']+'.core')
        command=[str(rb),'bin','--load-cache',str(base)+'.cache','--output',str(prefix),'--no-recruit',
                 '--threads','64','--seed','42','--min-bin-size','200000','--no-bin-fasta']
        with Path(str(prefix)+'.log').open('w') as log:
            subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
        initial=read_labels(str(prefix)+'.members.tsv',data['names'])
        labels,details=fit_sparse(dict(data,wide=initial),dict(initial='wide',iterations=1,recruit_only=True,balanced=True,reject=True))
    else:
        labels=read_labels(str(base)+'.members.tsv',data['names']);details={}
    return labels,dict(wall_s=time.monotonic()-start,graph_build_timing=str(base)+'.time',refinement=details)
