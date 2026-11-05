"""Label-free research input preparation; no reference assignments are read."""
import csv
import json
import struct
import time
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parents[2]
RESULTS = Path('/home/bigssd/zt/runs/rabbitbin_architecture_20261030')
OLD = WORKSPACE / 'RabbitBin_stage_audit/experiments'


def cache_read(path):
    with Path(path).open('rb', buffering=0) as f:
        def pod(fmt):
            return struct.unpack('<'+fmt, f.read(struct.calcsize('<'+fmt)))
        def vector(dtype):
            n, = pod('Q')
            x = np.fromfile(f, dtype=dtype, count=n)
            if len(x) != n:
                raise ValueError('truncated cache')
            return x
        def strings():
            n, = pod('Q')
            return [f.read(pod('I')[0]).decode() for _ in range(n)]
        def matrix():
            n, d = pod('QQ')
            return np.fromfile(f, '<f4', n*d).reshape(n, d)
        if f.read(8) != b'RBCACHE1' or pod('III') != (4, 4, 8):
            raise ValueError('requires cache v4, float32, size_t64')
        n, ns, dims, samples = pod('QQQQ')
        pod('QQQddQQB')
        names, short = strings(), strings()
        lengths, short_lengths = vector('<u8'), vector('<u8')
        ranks, short_depth = matrix(), matrix()
        means, raw, norm = vector('<f4'), vector('<f4'), vector('<f8')
        source, target, pmh = vector('<u4'), vector('<u4'), vector('<f4')
    depth = means if means.size else raw
    assert depth.size == n*dims and len(short) == ns
    return dict(names=np.array(names+short), lengths=np.r_[lengths, short_lengths], nlong=int(n),
                samples=int(samples), depth=np.concatenate((depth.reshape(n, dims), short_depth)),
                source=source, target=target, pmh=pmh)


def read_table(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def composition(prefix, names, lengths):
    rows = read_table(str(prefix)+'.nodes.tsv')
    lookup = {r['contig']: (i, int(r['length_bp'])) for i, r in enumerate(rows)}
    indices = []
    for name, length in zip(names, lengths):
        i, actual = lookup[name]
        if int(length) != actual:
            raise ValueError('composition length mismatch: '+name)
        indices.append(i)
    x = np.memmap(str(prefix)+'.f32', dtype='<f4', mode='r', shape=(len(rows), 136))
    x = np.array(x[indices], dtype=np.float32)
    x /= np.maximum(x.sum(axis=1, keepdims=True), 1.)
    return np.sqrt(x)


def read_labels(path, names):
    lookup = {name: i for i, name in enumerate(names)}
    labels = np.full(len(names), -1, np.int32)
    mapping = {}
    with Path(path).open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            label = mapping.setdefault(row['BinNum'], len(mapping))
            index = lookup[row['SequenceName']]
            if labels[index] != -1:
                raise ValueError('duplicate predicted contig')
            labels[index] = label
    return labels


def write_labels(path, names, lengths, labels, min_bp=200000):
    good = labels >= 0
    sizes = np.bincount(labels[good], weights=lengths[good], minlength=int(labels.max())+1)
    with Path(path).open('w') as f:
        f.write('BinNum\tSequenceName\n')
        for name, label in zip(names, labels):
            if label >= 0 and sizes[label] >= min_bp:
                f.write(f'{label+1}\t{name}\n')


def prepare(dataset, threads=16, fragment_prefix=None, suffix=''):
    start = time.monotonic()
    directory = RESULTS/dataset
    saved = directory/('model_inputs'+suffix+'.npz')
    if saved.exists():
        return
    cache = cache_read(directory/'features.cache')
    names, lengths = cache['names'], cache['lengths']
    n = cache['nlong']
    comp = composition(directory/'composition', names, lengths)
    center = comp[:n].mean(axis=0)
    with threadpool_limits(limits=threads):
        covariance = np.cov(comp[:n].T)
        values, vectors = eigh(covariance)
        projection = vectors[:, -32:].astype(np.float32)
        comp = (comp-center) @ projection
    coverage = cache['depth'][:, :cache['samples']]
    coverage_scale = np.maximum(coverage[:n].mean(axis=0), 0.01)
    coverage = np.log1p(coverage/coverage_scale)
    x = np.concatenate((comp, coverage), axis=1).astype(np.float32)
    # True non-overlapping fragments: depth was counted from BAM CIGAR overlap,
    # not copied from the full parent contig. Only input measurements are used.
    prefix = Path(fragment_prefix) if fragment_prefix is not None else OLD/'self_joint/results'/dataset/'halves'
    rows = read_table(str(prefix)+'.depth.nodes.tsv')
    lookup = {name: i for i, name in enumerate(names[:n])}
    keep, parents, fragment_names, fragment_lengths = [], [], [], []
    for i, row in enumerate(rows):
        if row['contig'] not in lookup:
            continue
        parent = lookup[row['contig']]
        assert int(row['length_bp']) == lengths[parent]
        keep.append(i)
        parents.append(parent)
        for half in range(2):
            fragment_names.append(row['contig']+'/fragment'+str(half))
            fragment_lengths.append(int(row['right_bp' if half else 'left_bp']))
    d = cache['depth'].shape[1]
    depth = np.memmap(str(prefix)+'.depth.f32', dtype='<f4', mode='r', shape=(len(rows), 2, d))
    frag_cov = np.log1p(np.array(depth[keep, :, :cache['samples']]).reshape(-1, cache['samples'])/coverage_scale)
    with threadpool_limits(limits=threads):
        frag_comp = (composition(prefix, fragment_names, fragment_lengths)-center) @ projection
    fragments = np.concatenate((frag_comp, frag_cov), axis=1).reshape(-1, 2, x.shape[1]).astype(np.float32)
    fragment_lengths = np.array(fragment_lengths).reshape(-1, 2)
    # E[(X_left-X_right)^2] = noise_2500 * 2500*(1/L_left+1/L_right).
    # Winsorization limits chimeric parents, repeated sequence and depth spikes.
    delta2 = np.square(fragments[:, 0]-fragments[:, 1])
    scaled = delta2/(2500*np.sum(1/fragment_lengths, axis=1)[:, None])
    noise = np.mean(np.minimum(scaled, np.quantile(scaled, .95, axis=0)), axis=0)
    noise = np.maximum(noise, np.var(x[:n], axis=0)*1e-4).astype(np.float32)
    markers = np.zeros((len(names), 120), dtype=np.int16)
    marker_path = WORKSPACE/'RabbitBin_metacat_experiment/experiments/metacat_borrow'/dataset/'metacat_marker_map.tsv'
    all_lookup = {name: i for i, name in enumerate(names)}
    with marker_path.open() as f:
        for line in f:
            fields = line.rstrip().split('\t')
            index = all_lookup.get(fields[0])
            if index is not None:
                for marker in fields[1:]:
                    markers[index, int(marker)] += 1
    np.savez(saved, names=names, lengths=lengths, nlong=n, samples=cache['samples'], x=x, noise=noise,
             fragments=fragments, fragment_lengths=fragment_lengths, parents=np.array(parents, dtype=np.int32),
             comp_center=center, comp_projection=projection, coverage_scale=coverage_scale,
             initial=read_labels(directory/'initial.members.tsv', names),
             split=read_labels(directory/'split.members.tsv', names),
             baseline=read_labels(directory/'baseline.members.tsv', names), markers=markers)
    details = dict(dataset=dataset, nlong=n, nshort=len(names)-n, dimensions=x.shape[1], composition_dims=32,
                   independent_coverage_samples=cache['samples'], noise_parents=len(parents),
                   noise_estimator='winsorized true half differences with inverse-length variance scaling',
                   prepare_wall_s=time.monotonic()-start,
                   inputs_include_gold=False, marker_cost_included=False,
                   fragment_source=str(prefix), fragment_min_bp=int(fragment_lengths.min()),
                   fragment_median_bp=float(np.median(fragment_lengths)),
                   note='Cached mechanism inputs; production timing must include fragment and marker extraction.')
    (directory/('model_inputs'+suffix+'.json')).write_text(json.dumps(details, indent=2)+'\n')
    print(json.dumps(details), flush=True)


if __name__ == '__main__':
    import sys
    for dataset in sys.argv[1:] or ('marine','plant_associated','strain_madness'):
        prepare(dataset)
