#!/usr/bin/env python3
"""Compare independently generated CheckM2/RabbitBin runs, without tolerances.

Usage: python checkm2_compare.py REFERENCE_OUTPUT RABBITBIN_OUTPUT
Use --allmodels --dbg_cos --dbg_vectors in both runs to check every predictor.
Bin row order and vector dtypes may differ; values and protein sequences may not.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd


def fasta(path):
    result, name, seq = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    result[name] = ''.join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        result[name] = ''.join(seq)
    return result


def vectors(path):
    files = sorted(path.glob('feature_vectors_*.pkl'))
    if not files:
        raise AssertionError('Missing feature vectors: ' + str(path))
    return pd.concat([pd.read_pickle(f) for f in files]).set_index('Name').sort_index()


def hits(path):
    result = {}
    for f in path.glob('diamond_output/DIAMOND_RESULTS*.tsv'):
        for line in f.open():
            key, annotation = line.split('\t')[:2]
            if key in result:
                raise AssertionError('Duplicate DIAMOND query ' + key)
            result[key] = annotation.rstrip('\n')
    return result


def compare(reference, native):
    frames = [pd.read_csv(p / 'quality_report.tsv', sep='\t', keep_default_na=False,
                          float_precision='round_trip').set_index('Name').sort_index()
              for p in (reference, native)]
    pd.testing.assert_frame_equal(*frames, check_dtype=False, check_exact=True)
    aa, bb = vectors(reference), vectors(native)
    pd.testing.assert_frame_equal(aa, bb, check_dtype=False, check_exact=True)
    ref_hits, native_hits = hits(reference), hits(native)
    if ref_hits != native_hits:
        keys = set(ref_hits) | set(native_hits)
        changed = [k for k in keys if ref_hits.get(k) != native_hits.get(k)]
        raise AssertionError('{} DIAMOND annotations differ, e.g. {}'.format(len(changed), changed[:5]))
    raw_files = sorted(p.name for p in (reference / 'diamond_output').glob('DIAMOND_RESULTS*.tsv'))
    assert raw_files == sorted(p.name for p in (native / 'diamond_output').glob('DIAMOND_RESULTS*.tsv'))
    batch_digests = {}
    for name in raw_files:
        hashes = []
        for root in (reference, native):
            digest = hashlib.sha256()
            with (root / 'diamond_output' / name).open('rb') as stream:
                for block in iter(lambda: stream.read(1 << 20), b''):
                    digest.update(block)
            hashes.append(digest.hexdigest())
        assert hashes[0] == hashes[1], 'Raw DIAMOND alignments differ: ' + name
        batch_digests[name] = hashes[0]
    proteins = 0
    for p in (reference / 'protein_files').glob('*.faa'):
        a, b = fasta(p), fasta(native / 'protein_files' / p.name)
        if a != b:
            raise AssertionError('Protein sequences differ: ' + p.name)
        proteins += len(a)
    # Query ordinals affect DIAMOND's heuristics. Verify the exact bytes of
    # reference query batches, not just the set of input proteins.
    protein_order = [reference / 'protein_files' / name for name in os.listdir(reference / 'protein_files')
                     if name.endswith('.faa') and (reference / 'protein_files' / name).stat().st_size]
    queries = [Path(p) for p in (native / 'queries.tsv').read_text().splitlines()]
    assert len(queries) == (len(protein_order) + 249) // 250
    for i, query in enumerate(queries):
        expected = hashlib.sha256()
        for file in protein_order[i * 250:(i + 1) * 250]:
            for name, sequence in fasta(file).items():
                expected.update(('>' + file.stem + 'Ω' + name + '\n' + sequence + '\n').encode())
        actual = hashlib.sha256(query.read_bytes()).hexdigest()
        assert actual == expected.hexdigest(), 'Query byte order differs: ' + str(query)
    result = {'bins': len(frames[0]), 'report_columns': list(frames[0]),
              'feature_columns': len(aa.columns), 'feature_values': int(aa.size),
              'proteins': proteins, 'diamond_annotations': len(ref_hits),
              'all_report_values_exact': True, 'all_feature_values_exact': True,
              'all_proteins_exact': True, 'all_annotations_exact': True,
              'all_query_batches_byte_identical': True, 'diamond_batch_sha256': batch_digests}
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('reference', type=Path)
    p.add_argument('native', type=Path)
    p.add_argument('--json', type=Path)
    args = p.parse_args()
    result = compare(args.reference, args.native)
    print(json.dumps(result, indent=2))
    if args.json:
        args.json.write_text(json.dumps(result, indent=2) + '\n')
