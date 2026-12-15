#!/usr/bin/env python3
"""Build the optional exact CheckM2 helpers from pinned upstream checkouts."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile


PROJECT = Path(__file__).resolve().parents[1]
PATCHES = PROJECT / 'src/checkm2_helpers'
PRODIGAL = '004218fbeb2cf54fe12d88ec2eede6a27d70ebf7'
DIAMOND = 'add7f3bcb120704b8162b99d996fe9f5c110cec6'
RECIPE = {
    '0001-GoogleImport.patch': '3a7c527043965be9f8e71a2ebf121c4e0f20b557696363cf2d168b77ba7058d8',
    'score_nodes.patch': 'a5121e279abf2fa986c27c38c582d4658f0e5c25e80de60e327db02f03fff85c',
    'sd_motif_A.patch': '8b2d0566ddaf46cbc13cccb29225f211537152f1dc8f21b9f05e7a997723f2e4',
    'sd_motif_B.patch': '860d4ad8a76b64992709a4a776393be54904f7934da751ed3d9023cefc51d9bf',
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checkout(source, revision, output):
    # Materialize only pinned, tracked files, independent of local edits.
    subprocess.run(['git', 'clone', '--quiet', '--no-checkout', '--local', str(source), str(output)], check=True)
    subprocess.run(['git', 'checkout', '--quiet', '--detach', revision], cwd=output, check=True)


def patch(source, path):
    with path.open('rb') as stream:
        subprocess.run(['patch', '-p1', '--batch', '--forward', '--fuzz=0'], cwd=source, stdin=stream, check=True)


def build(args, temp):
    prodigal = temp / 'prodigal'
    diamond = temp / 'diamond'
    checkout(args.prodigal_source, PRODIGAL, prodigal)
    checkout(args.diamond_source, DIAMOND, diamond)
    for name, expected in RECIPE.items():
        file = args.prodigal_recipe / name
        if digest(file) != expected:
            raise ValueError('Unexpected Bioconda patch: ' + str(file))
        patch(prodigal, file)
    patch(prodigal, PATCHES / 'prodigal-2.6.3.patch')
    for name in ('prodigal_motifs.h', 'prodigal_predecessors.h'):
        shutil.copyfile(PATCHES / name, prodigal / name)
    cc = os.environ.get('CC', 'gcc')
    flags = ['-std=gnu11', '-fno-strict-aliasing', '-ffp-contract=off', '-DSUPPORT_GZIP_COMPRESSED']
    obj = temp / 'training.o'
    subprocess.run([cc, '-O1', *flags, '-c', 'training.c', '-o', str(obj)], cwd=prodigal, check=True)
    sources = [name + '.c' for name in ('bitmap', 'dprog', 'gene', 'main', 'metagenomic', 'node', 'sequence')]
    gene_binary = temp / 'prodigal-opt'
    subprocess.run([cc, '-O3', '-flto', '-march=x86-64', '-mtune=native', *flags, *sources, str(obj),
                    '-o', str(gene_binary), '-lm', '-lz'], cwd=prodigal, check=True)
    patch(diamond, PATCHES / 'diamond-2.1.11.patch')
    if 'sse4_1' in Path('/proc/cpuinfo').read_text().split():
        test = temp / 'score-test'
        subprocess.run([os.environ.get('CXX', 'c++'), '-O2', '-std=c++17', '-msse4.1', '-I', str(diamond / 'src'),
                        str(PROJECT / 'test/checkm2_single_score.cpp'), '-o', str(test)], check=True)
        subprocess.run([str(test)], check=True)
    dbuild = temp / 'diamond-build'
    subprocess.run(['cmake', '-S', str(diamond), '-B', str(dbuild), '-DCMAKE_BUILD_TYPE=Release',
                    '-DCMAKE_BUILD_MARCH=haswell', '-DCMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG -ffp-contract=off -mno-fma',
                    '-DWITH_AVX512=OFF'], check=True)
    subprocess.run(['cmake', '--build', str(dbuild), '--parallel', str(args.jobs)], check=True)
    required = {'avx2', 'bmi1', 'bmi2', 'f16c', 'movbe', 'popcnt'}
    flags = set(Path('/proc/cpuinfo').read_text().split())
    if required.issubset(flags) and flags.intersection({'abm', 'lzcnt'}):
        subprocess.run([str(dbuild / 'diamond'), 'test'], cwd=temp, check=True)
    return {'prodigal': gene_binary, 'diamond': dbuild / 'diamond'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prodigal-source', type=Path, required=True, help='local upstream Prodigal git checkout')
    parser.add_argument('--prodigal-recipe', type=Path, required=True, help='Bioconda 2.6.3 h577a1d6_11 info/recipe')
    parser.add_argument('--diamond-source', type=Path, required=True, help='local upstream DIAMOND git checkout')
    parser.add_argument('--output', type=Path, default=PROJECT / 'build/src/checkm2_helpers')
    parser.add_argument('-j', '--jobs', type=int, default=8)
    args = parser.parse_args()
    if platform.system() != 'Linux' or platform.machine() != 'x86_64' or args.jobs < 1:
        parser.error('requires Linux x86_64 and a positive job count')
    args.output.mkdir(parents=True, exist_ok=True)
    # Build and atomically publish on one filesystem. Existing processes keep
    # using their own content-addressed executables across an installation.
    with tempfile.TemporaryDirectory(dir=args.output.parent, prefix='.checkm2-build-') as scratch:
        temp = Path(scratch).resolve()
        helpers = {}
        for name, path in build(args, temp).items():
            helpers[name] = digest(path)
            path.replace(args.output / (name + '-' + helpers[name]))
            shutil.copyfile(temp / name / 'LICENSE', args.output / (name + '.LICENSE'))
        manifest = temp / 'manifest.json'
        manifest.write_text(json.dumps({'schema': 1, 'helpers': helpers,
                                        'upstream': {'prodigal': PRODIGAL, 'diamond': DIAMOND}}, indent=2) + '\n')
        manifest.replace(args.output / manifest.name)


if __name__ == '__main__':
    main()
