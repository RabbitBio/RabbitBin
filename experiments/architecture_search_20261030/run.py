#!/usr/bin/env python3
"""Run fixed architecture ablations. Gold is read only by a separate evaluator."""
import argparse
import hashlib
import json
import os
import re
import subprocess
import time
from pathlib import Path

import numpy as np
import faiss
from threadpoolctl import threadpool_limits

from data import HERE, RESULTS, read_labels, write_labels, prepare
from models import fit_sparse, merge_bins

CONFIGS = {
    'recruit_gaussian': dict(recruit_only=True, iterations=1),
    'recruit_balanced': dict(recruit_only=True, iterations=1, balanced=True),
    'recruit_calibrated': dict(recruit_only=True, iterations=1, balanced=True, reject=True),
    'recruit_constant_noise': dict(recruit_only=True, iterations=1, balanced=True, length_noise=False),
    'recruit_global_noise': dict(recruit_only=True, iterations=1, balanced=True, noise=False),
    'reassign_once': dict(iterations=1, balanced=True),
    'mixture_soft': dict(iterations=6, balanced=True),
    'mixture_hard': dict(iterations=6, balanced=True, soft=False),
    'mixture_anchors': dict(iterations=6, balanced=True, anchors=True),
    'mixture_marker': dict(iterations=6, balanced=True, markers=True),
    'mixture_proto': dict(iterations=6, balanced=True, floor=20000),
    'mixture_preserve': dict(iterations=6, balanced=True, preserve=True, reject=True),
    'mixture_unbalanced': dict(iterations=6),
    'mixture_warm': dict(iterations=6, balanced=True, temperature=3., min_p=.7),
    'merge_strict': dict(algorithm='merge', merge_distance=.5, floor=20000),
    'merge_relaxed': dict(algorithm='merge', merge_distance=1., floor=20000),
    'merge_marker': dict(algorithm='merge', merge_distance=1., floor=20000, markers=True),
    'merge_mixture': dict(algorithm='merge_mixture', merge_distance=.5, floor=20000,
                          iterations=6, balanced=True, preserve=True),
    'propagate_hard': dict(algorithm='propagation', width=1, min_p=0.),
    'propagate_soft': dict(algorithm='propagation', width=4, min_p=.8),
    'propagate_hard_anchors': dict(algorithm='propagation', width=1, min_p=0., anchor='long'),
    'propagate_soft_anchors': dict(algorithm='propagation', width=4, min_p=.8, anchor='long'),
    'propagate_soft_restart': dict(algorithm='propagation', width=4, min_p=.8, restart=.1),
    'propagate_soft_marker': dict(algorithm='propagation', width=4, min_p=.8, anchor='marker'),
    'swdpgmm_full': dict(algorithm='upstream', iterations=6),
    'swdpgmm_compact': dict(algorithm='upstream', iterations=6, compact=True),
    'swdpgmm_independent': dict(algorithm='upstream', iterations=6, compact=True, independent=True),
    'encoder_fixed': dict(algorithm='neural'),
    'encoder_dec_frozen': dict(algorithm='neural', feedback=True),
    'encoder_dec_centers': dict(algorithm='neural', feedback=True, move_centers=True),
    'merge_marker_recruit': dict(algorithm='merge_mixture', merge_distance=1., floor=20000,
                                markers=True,recruit_only=True,iterations=1,balanced=True,reject=True),
    'merge_marker_refine': dict(algorithm='merge_mixture', merge_distance=1., floor=20000,
                               markers=True,iterations=6,balanced=True,anchors=True,reject=True),
    'mixture_joint_candidates': dict(iterations=6,balanced=True,anchors=True,candidates='joint'),
    'ensemble_small': dict(algorithm='ensemble', pool=['baseline','recruit_calibrated','mixture_preserve','merge_marker']),
    'ensemble_small_whole': dict(algorithm='ensemble', whole_only=True,
                                pool=['baseline','recruit_calibrated','mixture_preserve','merge_marker']),
    'ensemble_broad': dict(algorithm='ensemble', pool=['baseline','recruit_calibrated','recruit_global_noise',
                          'mixture_preserve','mixture_anchors','mixture_proto','merge_marker','propagate_soft_marker']),
    'seeded_balanced': dict(algorithm='seeded',coverage_weight=.5),
    'seeded_coverage': dict(algorithm='seeded',coverage_weight=.75),
    'seeded_auto': dict(algorithm='seeded',auto_weight=True),
    'ensemble_repaired': dict(algorithm='ensemble',pool=['baseline','recruit_calibrated','mixture_preserve',
                             'merge_marker_recruit','merge_marker_refine','mixture_anchors']),
    'discriminative_strict': dict(algorithm='discriminative',fpr=.01),
    'discriminative_relaxed': dict(algorithm='discriminative',fpr=.05),
    'discriminative_merged': dict(algorithm='discriminative',fpr=.01,merge=True),
    'short_recruit': dict(recruit_only=True,iterations=1,balanced=True,reject=True,short_fragments=True),
    'short_conditional': dict(recruit_only=True,iterations=1,balanced=True,reject=True,conditional_reject=True,short_fragments=True),
    'short_merge_marker': dict(algorithm='merge_mixture',merge_distance=1.,floor=20000,markers=True,
                              recruit_only=True,iterations=1,balanced=True,reject=True,conditional_reject=True,short_fragments=True),
    'short_discriminative': dict(algorithm='discriminative',fpr=.01,short_fragments=True),
    'recursive_baseline': dict(algorithm='recursive',source='baseline'),
    'recursive_repaired': dict(algorithm='recursive',source='merge_marker_recruit'),
    'recursive_diagonal': dict(algorithm='recursive',source='merge_marker_recruit',covariance='diag'),
    'native_edge80': dict(algorithm='native',edge=80),
    'native_edge90': dict(algorithm='native',edge=90),
    'native_power2': dict(algorithm='native',power=2),
    'native_split50': dict(algorithm='native',split=.5),
    'native_edge80_calibrated': dict(algorithm='native',edge=80,calibrated=True),
    'native_edge90_calibrated': dict(algorithm='native',edge=90,calibrated=True),
    'ensemble_multiresolution': dict(algorithm='ensemble',pool=['baseline','recruit_calibrated','mixture_preserve',
                                    'merge_marker','native_edge80','native_edge90','native_power2','native_split50',
                                    'native_edge80_calibrated','native_edge90_calibrated']),
    'edge_composition_gate': dict(algorithm='edge',fusion='gate'),
    'edge_composition_joint': dict(algorithm='edge',fusion='geometric'),
    'edge_composition_calibrated': dict(algorithm='edge',fusion='geometric',calibrated=True),
    'edge_coverage_supplement': dict(algorithm='edge',fusion='gate',supplement=True),
    'edge_supplement_calibrated': dict(algorithm='edge',fusion='gate',supplement=True,calibrated=True),
    'wide400': dict(algorithm='wide',edges=400),
    'wide400_calibrated': dict(algorithm='wide',edges=400,calibrated=True),
}

CONFIGS['ensemble_all_mechanisms']=dict(algorithm='ensemble',pool=['baseline']+[
    name for name,c in CONFIGS.items() if c.get('algorithm')!='ensemble' and not name.startswith('wide')])
CONFIGS['ensemble_consensus']=dict(CONFIGS['ensemble_multiresolution'],consensus=.2,whole_only=True)
CONFIGS['ensemble_consensus_all']=dict(CONFIGS['ensemble_all_mechanisms'],consensus=.2,whole_only=True)

# Separate hypotheses: robust predictive tails, then repair a consensus core.
# These additions are deliberately after the frozen all-mechanism pool above.
CONFIGS['recruit_student']=dict(recruit_only=True,iterations=1,balanced=True,reject=True,student_df=4.)
CONFIGS['merge_student']=dict(CONFIGS['merge_marker_recruit'],student_df=4.)
CONFIGS['consensus_recruit']=dict(recruit_only=True,iterations=1,balanced=True,reject=True,
                                 initial_source='ensemble_consensus',core_min_bp=2500,floor=20000)
CONFIGS['consensus_student']=dict(CONFIGS['consensus_recruit'],student_df=4.)
CONFIGS['consensus_all_recruit']=dict(CONFIGS['consensus_recruit'],initial_source='ensemble_consensus_all')
CONFIGS['block_gaussian']=dict(algorithm='block')
CONFIGS['block_student']=dict(algorithm='block',student=True)
CONFIGS['block_merged']=dict(algorithm='block',merge=True,floor=20000)
CONFIGS['ensemble_recent']=dict(algorithm='ensemble',pool=CONFIGS['ensemble_multiresolution']['pool']+[
    'block_gaussian','block_merged','recruit_student','merge_student','recursive_repaired','short_recruit'])
CONFIGS['ensemble_vote_half']=dict(CONFIGS['ensemble_recent'],vote_fraction=.5)
CONFIGS['ensemble_vote_quarter']=dict(CONFIGS['ensemble_recent'],vote_fraction=.25)
CONFIGS['recruit_matched_loo']=dict(CONFIGS['recruit_calibrated'],matched_loo_variance=True)
CONFIGS['merge_matched_loo']=dict(CONFIGS['merge_marker_recruit'],matched_loo_variance=True)


def fit(dataset, method, threads):
    directory = RESULTS/dataset
    output = directory/'models'/method
    output.parent.mkdir(exist_ok=True)
    config = dict(CONFIGS[method])
    start = time.monotonic()
    input_path=directory/('model_inputs_short.npz' if config.get('short_fragments') else 'model_inputs.npz')
    with np.load(input_path) as arrays:
        data = {key: arrays[key] for key in arrays.files}
    if config.get('initial_source'):
        data['external_initial'] = read_labels(directory/'models'/(config['initial_source']+'.members.tsv'),data['names'])
        config['initial'] = 'external_initial'
    faiss.omp_set_num_threads(threads)
    with threadpool_limits(limits=threads):
        if config.get('algorithm') == 'block':
            from block_model import fit_block
            labels,details=fit_block(data,config)
        elif config.get('algorithm') == 'wide':
            from wide import wide_model
            labels,details=wide_model(dataset,data,dict(config,name=method))
        elif config.get('algorithm') == 'edge':
            from edge_models import graph_model
            labels,details=graph_model(dataset,data,dict(config,name=method))
        elif config.get('algorithm') == 'native':
            from native import run_native
            labels,details=run_native(dataset,data,dict(config,name=method))
        elif config.get('algorithm') == 'recursive':
            from recursive import recursive_refine
            labels, details = recursive_refine(dataset,data,config)
        elif config.get('algorithm') == 'discriminative':
            from discriminative import fit_discriminative
            labels, details = fit_discriminative(data,config)
        elif config.get('algorithm') == 'seeded':
            from seeded import fit_seeded
            labels, details = fit_seeded(data,config)
        elif config.get('algorithm') == 'ensemble':
            from ensemble import select_bins
            labels, details = select_bins(dataset, data, config)
        elif config.get('algorithm') == 'upstream':
            from advanced import upstream_mixture
            labels, details = upstream_mixture(data, config)
        elif config.get('algorithm') == 'neural':
            from advanced import neural_model
            labels, details = neural_model(data, config)
        elif config.get('algorithm') == 'propagation':
            from propagation import run_propagation
            labels, details = run_propagation(dataset, data, dict(config, name=method), threads)
        elif config.get('algorithm', '').startswith('merge'):
            labels, details = merge_bins(data, config)
            if config['algorithm'] == 'merge_mixture':
                data['merged'] = labels
                config['initial'] = 'merged'
                labels, mixture_details = fit_sparse(data, config)
                details['mixture'] = mixture_details
        else:
            labels, details = fit_sparse(data, config)
    write_labels(str(output)+'.members.tsv', data['names'], data['lengths'], labels)
    details.update(method=method, config=config, dataset=dataset, total_wall_s=time.monotonic()-start,
                   gold_used=False, end_to_end=False,threads=threads,
                   input_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),
                   source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in HERE.glob('*.py')})
    Path(str(output)+'.json').write_text(json.dumps(details, indent=2)+'\n')
    print(json.dumps(details), flush=True)


def batch(args):
    # Freeze the full configuration matrix before any reference-based evaluation.
    (HERE/'configurations.json').write_text(json.dumps(CONFIGS, indent=2)+'\n')
    for dataset in args.datasets:
        prepare(dataset, args.threads)
        for method in args.methods:
            output = RESULTS/dataset/'models'/method
            output.parent.mkdir(exist_ok=True)
            if not Path(str(output)+'.json').exists():
                with Path(str(output)+'.log').open('w') as log:
                    command = ['/usr/bin/time', '-f', 'wall_s=%e peak_kb=%M', '-o', str(output)+'.time',
                               os.sys.executable, str(Path(__file__).resolve()), '--fit', '--datasets', dataset,
                               '--methods', method, '--threads', str(args.threads)]
                    completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
                if completed.returncode:
                    print(dataset, method, 'FAILED', completed.returncode, flush=True)
                    continue
            with Path(str(output)+'.amber').open('w') as log:
                command = [str(HERE/'bin/rabbitbin-baseline'), 'amber', '--gold',
                           f'/home/bigssd/zt/runs/cami2_benchmark/{dataset}/prep/gold_len.binning',
                           '--members', str(output)+'.members.tsv', '--min-bin-size', '200000', '--threads', '16', '--quiet']
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
            text = Path(str(output)+'.amber').read_text()
            predicted = int(re.search(r'predicted bins\s*:\s*(\d+)', text).group(1))
            with Path(str(output)+'.members.tsv').open() as f:
                assert f.readline().strip() == 'BinNum\tSequenceName', 'Unexpected evaluator column order'
                actual_bins = {line.split('\t')[0] for line in f}
            assert predicted == len(actual_bins), 'Evaluator did not ingest every output bin'
            print(dataset, method, next(line for line in text.splitlines() if line.startswith('HQ')),
                  Path(str(output)+'.time').read_text().strip(), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--datasets', nargs='+', default=['marine','plant_associated','strain_madness'])
    parser.add_argument('--methods', nargs='+', choices=CONFIGS, default=list(CONFIGS))
    parser.add_argument('--threads', type=int, default=16)
    parser.add_argument('--fit', action='store_true')
    args = parser.parse_args()
    if args.fit:
        fit(args.datasets[0], args.methods[0], args.threads)
    else:
        batch(args)
