#!/usr/bin/env python3
"""Measure a Prodigal + parallel HMM alternative; do not assume cached markers free."""
import concurrent.futures
import gzip
import json
import shutil
import subprocess
import sys
import time
import types
from pathlib import Path
from data import WORKSPACE,RESULTS,HERE

# Load only the HMM/marker helpers, avoiding the CLI package initializer and its
# unrelated plotting dependencies. The upstream files remain unchanged.
package=types.ModuleType('_metacat_marker_reference')
package.__path__=[str(WORKSPACE/'MetaCAT/MetaCAT')]
sys.modules[package.__name__]=package
from _metacat_marker_reference.hmm import dump_database,get_valid_hits
from _metacat_marker_reference.marker import nProfiles,markerHash


def run(dataset,threads=64):
    start=time.monotonic()
    directory=RESULTS/dataset/'fast_markers'
    directory.mkdir(exist_ok=True)
    assembly=Path('/home/bigssd/zt/cami2')/dataset/f'CAMI2_{dataset}_GoldStandardAssembly.fasta'
    chunks=[directory/f'chunk_{i}.fa' for i in range(threads)]
    handles=[p.open('w') for p in chunks]
    index=-1
    # Input FASTA was already assembled; gene prediction is independently run
    # in metagenomic mode for each contig. No genomic truth is consulted.
    with assembly.open() as f:
        for line in f:
            if line.startswith('>'): index=(index+1)%threads
            handles[index].write(line)
    for f in handles:f.close()
    split_done=time.monotonic()
    prodigal=Path('/home/user_home/zt/miniconda3/pkgs/prodigal-2.6.3-h577a1d6_11/bin/prodigal')
    def predict(path):
        protein=path.with_suffix('.faa')
        with path.with_suffix('.predict.log').open('w') as log:
            subprocess.run([str(prodigal),'-p','meta','-q','-i',str(path),'-a',str(protein),'-o','/dev/null'],
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        return protein
    with concurrent.futures.ThreadPoolExecutor(max_workers=threads) as pool:
        proteins=list(pool.map(predict,chunks))
    predicted=time.monotonic()
    (directory/'prediction_timing.json').write_text(json.dumps(dict(split_s=split_done-start,predict_s=predicted-split_done)))
    thresholds,databases=dump_database(str(WORKSPACE/'MetaCAT/MetaCAT/markers.gz'),nProfiles,directory)
    assert len(databases)==1
    hmmsearch=HERE/'bin/hmmsearch-linux-x86_64'
    if not hmmsearch.exists():
        shutil.copy2(WORKSPACE/'MetaCAT/MetaCAT/hmmsearch-linux-x86_64',hmmsearch)
        hmmsearch.chmod(0o755)
    def search(protein):
        output=protein.with_suffix('.hits')
        with protein.with_suffix('.search.log').open('w') as log:
            subprocess.run([str(hmmsearch),'--cpu','0','--noali','--notextw','--tblout',str(output),databases[0],str(protein)],
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        return output
    with concurrent.futures.ThreadPoolExecutor(max_workers=threads) as pool:
        hits=list(pool.map(search,proteins))
    searched=time.monotonic()
    markers={}
    for path in hits:
        best={}
        for gene,profile,score in get_valid_hits(thresholds,str(path)):
            if gene not in best or score>best[gene][1]:best[gene]=(profile,score)
        for gene,(profile,score) in best.items():
            contig=gene.rsplit('_',1)[0]
            markers.setdefault(contig,set()).add(markerHash[profile])
    output=directory/'markers.tsv'
    with output.open('w') as f:
        for name in sorted(markers):f.write(name+'\t'+'\t'.join(map(str,sorted(markers[name])))+'\n')
    detail=dict(dataset=dataset,threads=threads,split_s=split_done-start,predict_s=predicted-split_done,
                search_s=searched-predicted,total_wall_s=time.monotonic()-start,marker_contigs=len(markers),
                note='Prodigal replaces FragGeneScan: marker identities must be validated through binning; timings include prediction/search.')
    (directory/'timing.json').write_text(json.dumps(detail,indent=2)+'\n')
    print(json.dumps(detail),flush=True)


if __name__=='__main__':
    for dataset in sys.argv[1:] or ('marine','plant_associated','strain_madness'):run(dataset)
