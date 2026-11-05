#!/usr/bin/env python3
"""Extract measured 1 kb+ halves from BAM; verify ordinary bins are unchanged."""
import subprocess
import sys
from pathlib import Path
from data import HERE,RESULTS,WORKSPACE,prepare


for dataset in sys.argv[1:] or ('marine','plant_associated','strain_madness'):
    directory=RESULTS/dataset
    prefix=directory/'short_halves'
    assembly=Path('/home/bigssd/zt/cami2')/dataset/f'CAMI2_{dataset}_GoldStandardAssembly.fasta'
    if not Path(str(prefix)+'.done').exists():
        rb=HERE.parents[1]/'build/src/rabbitbin'
        command=[str(rb),'bin','--assembly',str(assembly),'--bam-list',
                 f'/home/bigssd/zt/CAMI2_remap_bams/{dataset}/bam.list','--output',str(directory/'fragment_export'),
                 '--threads','64','--seed','42','--min-bin-size','200000','--no-bin-fasta',
                 '--sketch-m','500','--max-edges','200','--dual-depth','5',
                 '--export-fragment-depth',str(prefix),'--fragment-min-length','1000']
        if not Path(str(prefix)+'.depth.f32').exists():
            with (directory/'short_halves.extract.log').open('w') as log:
                subprocess.run(['/usr/bin/time','-f','wall_s=%e peak_kb=%M','-o',str(prefix)+'.extract.time',*command],
                               stdout=log,stderr=subprocess.STDOUT,check=True)
        assert (directory/'fragment_export.members.tsv').read_bytes()==(directory/'baseline.members.tsv').read_bytes()
        k4=HERE/'bin/k4_features'
        with (directory/'short_halves.composition.log').open('w') as log:
            subprocess.run(['/usr/bin/time','-f','wall_s=%e peak_kb=%M','-o',str(prefix)+'.composition.time',
                            str(k4),str(assembly),str(prefix),'1000','64','--halves'],
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        Path(str(prefix)+'.done').write_text('Measured halves; ordinary membership identical to frozen current baseline.\n')
    prepare(dataset,16,prefix,'_short')
    print(dataset,'short-fragment inputs prepared',flush=True)
