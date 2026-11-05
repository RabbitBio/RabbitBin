"""Diagnostic only: compare complete old/new candidate streams, never timing."""
from pathlib import Path
import hashlib,json,os,subprocess,struct
root=Path('/home/bigssd/zt/runs/rabbitbin_performance_20261103/marker_exact')
here=Path('/home/user_home/zt/Binning/RabbitBin/experiments/performance_20261031')
out=root/'candidate_regression_v2';out.mkdir(exist_ok=False)
rows=[]
for dataset in ('marine','plant_associated','strain_madness'):
    assembly=Path('/home/bigssd/zt/cami2')/dataset/f'CAMI2_{dataset}_GoldStandardAssembly.fasta'
    # Prior reference seeds are intentionally allowed for this isolated
    # regression, not for an acceptance performance measurement.
    seeds=root/'final'/f'{dataset}_cold_1'/'markers.tsv.seeds'
    results={}
    for name,binary in [('before',root/'source_before/marker_seed'),('after',here/'bin/marker_seed')]:
        prefix=out/f'{dataset}_{name}'
        command=[str(binary),str(assembly),str(seeds),str(prefix),'1000','8','2','--stream']
        with prefix.with_suffix('.log').open('w') as log:
            proc=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=log,env=dict(os.environ,OMP_WAIT_POLICY='PASSIVE',GOMP_SPINCOUNT='0',MALLOC_ARENA_MAX='8'))
            digest=hashlib.sha256();size=0
            assert proc.stdout.read(8)==b'RBHITS01'
            while True:
                n=struct.unpack('<Q',proc.stdout.read(8))[0]
                if not n:break
                block=proc.stdout.read(n);assert len(block)==n
                digest.update(block);size+=len(block)
            # The trailer contains timings and the newly added index-size
            # metric. Compare all candidate bytes, not this runtime metadata.
            screen_report=json.loads(proc.stdout.read())
            assert proc.wait()==0
        results[name]=dict(command=command,binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                           stream_sha256=digest.hexdigest(),stream_bytes=size,
                           candidate_regions=screen_report['candidate_regions'],
                           names_sha256=hashlib.sha256(Path(str(prefix)+'.names.tsv').read_bytes()).hexdigest())
    assert all(results['before'][k]==results['after'][k] for k in ('stream_sha256','stream_bytes','names_sha256','candidate_regions')),results
    rows.append(dict(dataset=dataset,exact=True,results=results));print(dataset,'exact',flush=True)
report=dict(stream_hash_scope='all candidate payload bytes, excluding timing/report trailer and chunk framing',protocol='isolated old/new seed-screen regression; prior generated seeds are used only here; not a runtime measurement',rows=rows)
(here/'validation_marker/candidate-regression.json').write_text(json.dumps(report,indent=2)+'\n')
