"""Interchange round trips, unassigned/isolated nodes and malformed input rejection."""
import csv
import os
from pathlib import Path
import random
import struct
import subprocess
import sys


def main():
    binary = str(Path(sys.argv[1]).resolve())
    work = Path(sys.argv[2]).resolve()
    work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(72)
    sequence = ''.join(rng.choice('ACGT') for _ in range(3200))
    names = [f'c{i}' for i in range(12)]
    fasta, depth = work/'assembly.fa', work/'depth.tsv'
    fasta.write_text(''.join(f'>{name}\n{sequence}\n' for name in names))
    depth.write_text('contigName\tcontigLen\ttotalAvgDepth\ts0\ts0-var\ts1\ts1-var\ts2\ts2-var\n'+
                     ''.join(f'{name}\t3200\t20\t10\t0\t20\t0\t30\t0\n' for name in names))
    environment = {k:v for k,v in os.environ.items() if not k.startswith(('RABBIT_','RB_','OMP_'))}
    environment['RABBIT_PMH_BASE'] = '0'
    base = [binary,'bin','--assembly',str(fasta),'--depth',str(depth),'--threads','4','--seed','42',
            '--min-bin-size','1','--no-split','--no-recruit','--no-singleton-rescue','--no-bin-fasta']
    def run(name, extra=(), error=None):
        prefix = work/name
        result = subprocess.run(base+['--output',str(prefix)]+list(map(str,extra)),
                                env=environment,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=30)
        (work/(name+'.log')).write_text(result.stdout)
        if error is None:
            assert result.returncode == 0, result.stdout
        else:
            assert result.returncode != 0 and error in result.stdout, result.stdout
        return prefix

    def members(prefix):
        with Path(str(prefix)+'.members.tsv').open() as f:
            groups = {}
            for row in csv.DictReader(f,delimiter='\t'):
                groups.setdefault(row['BinNum'],set()).add(row['SequenceName'])
        return {frozenset(v) for v in groups.values()}

    ordinary = run('ordinary')
    graph = work/'export.edges'
    exported = run('exported',['--research-graph',graph])
    blob = graph.read_bytes()
    magic,n,e = struct.unpack('<8sQQ',blob[:24])
    assert magic == b'RBEDGE1\0' and n == len(names) and e > 2
    edges = list(struct.iter_unpack('<IIf',blob[24:]))
    assert len(edges) == e and edges == sorted(edges)
    imported = run('imported',['--research-graph-input',graph])
    assert members(ordinary) == members(exported) == members(imported)
    rows = list(csv.DictReader(Path(str(graph)+'.nodes.tsv').open(),delimiter='\t'))
    assert len(rows) == n
    node_text = Path(str(graph)+'.nodes.tsv').read_text()

    invalid = work/'invalid.edges'
    invalid_nodes = Path(str(invalid)+'.nodes.tsv')
    bad_blobs = {
        'magic': b'BADMAGIC'+blob[8:],
        'count': struct.pack('<8sQQ',magic,n+1,e)+blob[24:],
        'truncated': blob[:-1],
        'trailing': blob+b'x',
        'duplicate': blob[:36]+blob[24:36]+blob[48:],
        'unordered': blob[:24]+blob[36:48]+blob[24:36]+blob[48:],
        'nan': blob[:32]+struct.pack('<f',float('nan'))+blob[36:],
        'zero_weight': blob[:32]+struct.pack('<f',0.)+blob[36:],
        'unit_weight': blob[:32]+struct.pack('<f',1.)+blob[36:],
        'self_edge': blob[:24]+struct.pack('<IIf',0,0,.9)+blob[36:],
        'endpoint': blob[:24]+struct.pack('<IIf',0,n,.9)+blob[36:],
    }
    for name,bad in bad_blobs.items():
        invalid.write_bytes(bad); invalid_nodes.write_text(node_text)
        run(name,['--research-graph-input',invalid],error='invalid research graph')
    invalid.write_bytes(blob)
    for name,bad in [('node_header',node_text.replace('index','wrong',1)),
                     ('node_name',node_text.replace(rows[0]['contig'],'wrong',1)),
                     ('node_length',node_text.replace('3200','3201',1)),
                     ('node_trailing',node_text+'extra\n')]:
        invalid_nodes.write_text(bad)
        run(name,['--research-graph-input',invalid],error='invalid research graph')

    # Random disconnected graphs, singleton isolates, cycles and ties exercise
    # component-local sweeps against the original global Gauss-Seidel sweep.
    component_graph = work/'components.edges'
    Path(str(component_graph)+'.nodes.tsv').write_text(node_text)
    for trial in range(8):
        width = (2, 3, 4, 6, 12, 3, 4, 6)[trial]
        edge_list = [(i,j,rng.choice((.3,.6,.8,.9,.999999)))
                     for i in range(n) for j in range(i+1,n)
                     if i//width == j//width and rng.random() < .75]
        component_graph.write_bytes(struct.pack('<8sQQ',magic,n,len(edge_list))+
                                    b''.join(struct.pack('<IIf',*e) for e in edge_list))
        for score in ('fisher','tail','logsum','sum','mean','max'):
            environment['RABBIT_LPA_SCORE'] = score
            parallel = run(f'component_{trial}_{score}', ['--research-graph-input',component_graph])
            environment['RABBIT_LPA_SERIAL_COMPONENTS'] = '1'
            serial = run(f'serial_{trial}_{score}', ['--research-graph-input',component_graph])
            del environment['RABBIT_LPA_SERIAL_COMPONENTS']
            assert Path(str(parallel)+'.members.tsv').read_bytes() == Path(str(serial)+'.members.tsv').read_bytes(), (trial,score)
    del environment['RABBIT_LPA_SCORE']
    print('48 random graph/score cases match serial component sweeps byte for byte')

    # Empty graph plus explicit labels must retain assigned isolated contigs.
    invalid.write_bytes(struct.pack('<8sQQ',magic,n,0)); invalid_nodes.write_text(node_text)
    labels = work/'labels.tsv'
    label_values = [999999999999 if i < 5 else 7 if i < 10 else -1 for i in range(n)]
    text = ''.join(f'{i}\t{row["contig"]}\t{value}\n' for i,(row,value) in enumerate(zip(rows,label_values)))
    labels.write_text(text)
    labeled = run('labeled',['--research-graph-input',invalid,'--research-labels',labels])
    expected = {frozenset(row['contig'] for row in rows[:5]),frozenset(row['contig'] for row in rows[5:10])}
    assert members(labeled) == expected
    for name,bad in [('label_name',text.replace(rows[0]['contig'],'wrong',1)),
                     ('label_missing','\n'.join(text.splitlines()[:-1])+'\n'),
                     ('label_extra',text+'extra\n'),('label_index','1'+text[1:])]:
        labels.write_text(bad)
        run(name,['--research-labels',labels],error='invalid research labels')
    labels.write_text(text)
    run('confidence',['--research-labels',labels,'--confidence'],error='do not support')
    print('Graph/label round trips, isolated nodes and 20 malformed-input cases passed')


if __name__ == '__main__': main()
