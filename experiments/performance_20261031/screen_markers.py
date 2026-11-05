"""Sequence-only marker screen followed by the original profile-score cutoffs.

The screen is an experimental acceleration: missed homologs are possible, so
quality must be assessed independently. No assembly-specific reference DB.
"""
import argparse
import concurrent.futures
import json
import os
from pathlib import Path
import subprocess
import time

import pyhmmer
from markers import METACAT, profile_database

DIAMOND = Path('/home/user_home/zt/miniconda3/pkgs/diamond-2.1.11-h5ca1c30_2/bin/diamond')


def command(args, log):
    env = dict(os.environ)
    env['LD_LIBRARY_PATH'] = '/home/user_home/zt/miniconda3/lib' + (
        ':' + env['LD_LIBRARY_PATH'] if env.get('LD_LIBRARY_PATH') else '')
    subprocess.run(list(map(str, args)), stdout=log, stderr=subprocess.STDOUT, env=env, check=True)


def run(assembly, output, threads, sensitivity='sensitive', features=None):
    start = time.monotonic()
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    prefix = str(output)
    if features is None:
        features = Path(prefix+'.features')
        subprocess.run([str(Path(__file__).parent/'bin/features'), str(assembly), str(features),
                        '1000', '2500', str(min(threads, 8)), '30000'], check=True)
    feature_names = []
    with Path(str(features)+'.nodes.tsv').open() as f:
        next(f)
        for line in f:
            feature_names.append(line.rstrip().split('\t')[1])
    hmms, thresholds, marker_hash = profile_database(METACAT/'markers.gz')
    reference = Path(prefix+'.consensus.faa')
    with reference.open('w') as f:
        for hmm in hmms:
            name = hmm.accession
            if isinstance(name, bytes): name = name.decode()
            f.write('>'+name+'\n'+hmm.consensus.upper()+'\n')
    with Path(prefix+'.screen.log').open('w') as log:
        command([DIAMOND, 'makedb', '--in', reference, '-d', prefix+'.db', '--threads', threads], log)
        prepared = time.monotonic()
        command([DIAMOND, 'blastx', '-d', prefix+'.db', '-q', str(features)+'.screen.fa', '-o', prefix+'.screen.tsv',
                 '--threads', threads, '--'+sensitivity, '--evalue', '100', '--max-target-seqs', '0',
                 '--max-hsps', '1', '--min-orf', '20', '--masking', '1', '--comp-based-stats', '0',
                 '--block-size', '.1', '--index-chunks', '1', '--outfmt', '6',
                 'qseqid', 'sseqid', 'qstart', 'qend', 'qframe', 'bitscore'], log)
    screened = time.monotonic()
    report = dict(reference_s=prepared-start, screen_s=screened-prepared,
                  threads=threads, sensitivity=sensitivity, gold_used=False)
    print(json.dumps(report), flush=True)
    locations = {}
    with Path(prefix+'.screen.tsv').open() as f:
        for line in f:
            name, profile, start_pos, end_pos, frame, score = line.rstrip().split('\t')
            row, offset = map(int, name.split('_'))
            locations.setdefault(feature_names[row], []).append((profile, int(start_pos)+offset,
                                                                 int(end_pos)+offset, int(frame)))
    amino = pyhmmer.easel.Alphabet.amino()
    dna = pyhmmer.easel.Alphabet.dna()
    code = pyhmmer.easel.GeneticCode(11)
    proteins, parent_names = [], []
    # Translate the entire stop-delimited ORF containing each screened hit.
    # This requires no gene caller and includes partial genes at contig edges.
    stop = {'TAA', 'TAG', 'TGA'}
    with pyhmmer.easel.SequenceFile(str(assembly), format='fasta') as source:
        for record in source:
            name = record.name.decode() if isinstance(record.name, bytes) else record.name
            if len(record) < 1000 or name not in locations:
                continue
            sequence = record.sequence.upper()
            reverse = None
            unique = set()
            for profile, left, right, frame in locations[name]:
                if frame > 0:
                    strand, pos = sequence, left-1
                else:
                    if reverse is None:
                        reverse = sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
                    strand, pos = reverse, len(sequence)-left
                begin = pos
                while begin >= 3 and strand[begin-3:begin] not in stop:
                    begin -= 3
                end = pos
                while end+3 <= len(strand) and strand[end:end+3] not in stop:
                    end += 3
                key = (frame > 0, begin, end)
                if key in unique or end <= begin:
                    continue
                unique.add(key)
                nucleotide = pyhmmer.easel.TextSequence(sequence=strand[begin:end]).digitize(dna)
                protein = nucleotide.translate(code)
                protein.name = str(len(proteins))
                proteins.append(protein)
                parent_names.append(name)
    translated = time.monotonic()
    block = pyhmmer.easel.DigitalSequenceBlock(amino, proteins)
    best = {}
    for hits in pyhmmer.hmmer.hmmsearch(hmms, block, cpus=threads):
        accession = hits.query.accession
        if isinstance(accession, bytes): accession = accession.decode()
        threshold = thresholds[accession]
        for hit in hits:
            score = round(hit.score, 1)
            if not hit.reported or score < threshold:
                continue
            identifier = int(hit.name)
            if identifier not in best or score > best[identifier][1]:
                best[identifier] = (marker_hash[accession], score)
    markers = {}
    for identifier, (marker, _) in best.items():
        markers.setdefault(parent_names[identifier], set()).add(marker)
    with output.open('w') as f:
        for name in sorted(markers):
            f.write(name+'\t'+'\t'.join(map(str, sorted(markers[name])))+'\n')
    report.update(translate_s=translated-screened, confirm_s=time.monotonic()-translated,
                  total_s=time.monotonic()-start, proteins=len(proteins),
                  screened_contigs=len(locations), marker_contigs=len(markers))
    Path(prefix+'.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report), flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--assembly', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    p.add_argument('--threads', default=64, type=int)
    p.add_argument('--sensitivity', default='sensitive', choices=['fast','mid-sensitive','sensitive','very-sensitive','ultra-sensitive'])
    p.add_argument('--features', type=Path)
    args = p.parse_args()
    run(args.assembly, args.output, args.threads, args.sensitivity, args.features)
