import ctypes
import json
import struct
import subprocess
import time
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from data import HERE, RESULTS, read_labels
from models import compact


def graph_read(dataset, data):
    directory = RESULTS/dataset
    graph = directory/'retained.rbedge'
    if not graph.exists():
        rb = HERE.parents[1]/'build/src/rabbitbin'
        with (directory/'graph_export.log').open('w') as log:
            subprocess.run([str(rb), 'bin', '--load-cache', str(directory/'features.cache'),
                            '--output', str(directory/'graph_export'), '--research-graph', str(graph),
                            '--threads','64','--seed','42','--no-bin-fasta'], stdout=log, stderr=subprocess.STDOUT, check=True)
    with graph.open('rb') as f:
        magic, n, e = struct.unpack('<8sQQ', f.read(24))
        if magic != b'RBEDGE1\0' or n != int(data['nlong']):
            raise ValueError('graph header mismatch')
        edges = np.fromfile(f, dtype=[('i','<u4'),('j','<u4'),('w','<f4')], count=e)
        if len(edges) != e or f.read(1):
            raise ValueError('graph size mismatch')
    with Path(str(graph)+'.nodes.tsv').open() as f:
        next(f)
        for i, line in enumerate(f):
            index, name, length = line.rstrip().split('\t')
            assert int(index) == i and name == data['names'][i] and int(length) == data['lengths'][i]
    a = coo_matrix((np.r_[edges['w'],edges['w']], (np.r_[edges['i'],edges['j']],np.r_[edges['j'],edges['i']])), shape=(n,n)).tocsr()
    return a


def run_propagation(dataset, data, config, threads):
    start = time.monotonic()
    a = graph_read(dataset, data)
    n = a.shape[0]
    initial = compact(data['initial'][:n], data['lengths'][:n], 20000)
    if config.get('anchor') == 'long':
        anchor = ((initial >= 0) & (data['lengths'][:n] >= 10000)).astype(np.uint8)
    elif config.get('anchor') == 'marker':
        anchor = ((initial >= 0) & (data['markers'][:n].sum(axis=1) > 0)).astype(np.uint8)
    else:
        anchor = np.zeros(n, np.uint8)
    library = ctypes.CDLL(str(HERE/'bin/soft_propagation.so'))
    p = np.ctypeslib.ndpointer
    library.propagate.argtypes = [ctypes.c_int]*5 + [p(np.int64,flags='C_CONTIGUOUS'),p(np.int32,flags='C_CONTIGUOUS'),
        p(np.float32,flags='C_CONTIGUOUS'),p(np.int32,flags='C_CONTIGUOUS'),p(np.uint8,flags='C_CONTIGUOUS'),
        ctypes.c_float,ctypes.c_float,p(np.int32,flags='C_CONTIGUOUS'),p(np.float32,flags='C_CONTIGUOUS')]
    library.propagate.restype = ctypes.c_int
    output, confidence = np.empty(n,np.int32), np.empty(n,np.float32)
    iterations = library.propagate(n,int(initial.max())+1,config.get('width',4),30,threads,
                                  a.indptr.astype(np.int64),a.indices.astype(np.int32),a.data.astype(np.float32),
                                  initial,anchor,config.get('restart',0.),config.get('min_p',.8),output,confidence)
    if iterations < 0:
        raise ValueError('propagation failed '+str(iterations))
    directory = RESULTS/dataset/'models'
    labels_path = directory/(config['name']+'.labels.tsv')
    with labels_path.open('w') as f:
        for i, (name,label) in enumerate(zip(data['names'][:n],output)):
            f.write(f'{i}\t{name}\t{label}\n')
    prefix = directory/(config['name']+'.tail')
    rb = HERE.parents[1]/'build/src/rabbitbin'
    with Path(str(prefix)+'.log').open('w') as log:
        subprocess.run([str(rb),'bin','--load-cache',str(RESULTS/dataset/'features.cache'),
                        '--research-labels',str(labels_path),'--output',str(prefix),
                        '--threads','64','--seed','42','--min-bin-size','200000','--no-bin-fasta'],
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    labels = read_labels(str(prefix)+'.members.tsv',data['names'])
    return labels, dict(iterations=iterations, anchors=int(anchor.sum()), long_assigned=int((output>=0).sum()),
                        wall_s=time.monotonic()-start, includes_legacy_tail=True)
