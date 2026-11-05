#!/usr/bin/env python3
"""Freeze current end-to-end baselines and independent research inputs."""
import hashlib
import json
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parents[2]
OUT = Path('/home/bigssd/zt/runs/rabbitbin_architecture_20261030')
RB = HERE / 'bin/rabbitbin-baseline'
K4 = HERE / 'bin/k4_features'
DATASETS = ('marine', 'plant_associated', 'strain_madness')


def run(command, prefix):
    prefix = Path(prefix)
    with prefix.with_suffix('.log').open('w') as log:
        subprocess.run(['/usr/bin/time', '-f', 'wall_s=%e peak_kb=%M', '-o', str(prefix) + '.time',
                        *map(str, command)], stdout=log, stderr=subprocess.STDOUT, check=True)


def main():
    for dataset in DATASETS:
        directory = OUT / dataset
        directory.mkdir(parents=True, exist_ok=True)
        assembly = Path('/home/bigssd/zt/cami2') / dataset / f'CAMI2_{dataset}_GoldStandardAssembly.fasta'
        bams = Path('/home/bigssd/zt/CAMI2_remap_bams') / dataset / 'bam.list'
        gold = Path('/home/bigssd/zt/runs/cami2_benchmark') / dataset / 'prep/gold_len.binning'
        common = [RB, 'bin', '--threads', '64', '--seed', '42', '--min-bin-size', '200000', '--no-bin-fasta']
        prefix = directory / 'baseline'
        if not prefix.with_suffix('.amber').exists():
            run([*common, '--assembly', assembly, '--bam-list', bams, '--output', prefix,
                 '--sketch-m', '500', '--max-edges', '200', '--dual-depth', '5'], prefix)
            with prefix.with_suffix('.amber').open('w') as output:
                subprocess.run([str(RB), 'amber', '--gold', str(gold), '--members', str(prefix)+'.members.tsv',
                                '--min-bin-size', '200000', '--threads', '64', '--quiet'],
                               stdout=output, stderr=subprocess.STDOUT, check=True)
        print(dataset, 'end-to-end baseline complete', flush=True)
        cache = directory / 'features.cache'
        if not cache.exists():
            run([*common, '--assembly', assembly, '--bam-list', bams, '--output', directory/'export',
                 '--sketch-m', '500', '--max-edges', '200', '--dual-depth', '5', '--save-cache', cache], directory/'export')
        assert (directory/'baseline.members.tsv').read_bytes() == (directory/'export.members.tsv').read_bytes()
        for label, extra in [('initial', ['--no-split', '--no-recruit']), ('split', ['--no-recruit'])]:
            prefix = directory / label
            if not prefix.with_suffix('.members.tsv').exists():
                run([RB, 'bin', '--load-cache', cache, '--output', prefix, '--threads', '64', '--seed', '42',
                     '--min-bin-size', '1', '--no-bin-fasta', *extra], prefix)
        if not (directory/'composition.nodes.tsv').exists():
            run([K4, assembly, directory/'composition', '1000', '64'], directory/'composition')
        identity = {name: {'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
                    for name, path in [('assembly', assembly), ('bam_list', bams), ('gold', gold), ('cache', cache)]}
        (directory/'identity.json').write_text(json.dumps(identity, indent=2)+'\n')
        print(dataset, 'research inputs complete', flush=True)


if __name__ == '__main__':
    main()
