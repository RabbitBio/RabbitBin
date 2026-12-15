#!/usr/bin/env python3
"""Native preprocessing regression against the independent CheckM2 1.1.0 API.

Run with the CheckM2 environment's Python and the RabbitBin executable argument.
An optional second argument selects a candidate Prodigal for independent comparison.
Requires Prodigal; does not require the DIAMOND database or load ML models.
"""
import argparse
import csv
import gzip
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import numpy as np
from checkm2.defaultValues import DefaultValues
from checkm2.prodigal import ProdigalRunner
from checkm2.metadata import MetadataCalculator
from checkm2.sequenceClasses import SeqReader


def main():
    executable = str(Path(sys.argv[1]).resolve())
    os.environ['PATH'] = str(Path(sys.executable).parent) + os.pathsep + os.environ['PATH']
    if len(sys.argv) > 2:
        prodigal = str(Path(sys.argv[2]).resolve())
    else:
        driver = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'scripts/rabbitbin_checkm2.py'))
        settings = argparse.Namespace(native_exe=executable, prodigal=None, ttable=None)
        prodigal = driver['tuned_executable'](settings, 'prodigal', driver['executable'](None, 'prodigal'), None)
    with tempfile.TemporaryDirectory(prefix='rabbitbin-checkm2-test-') as temp:
        root = Path(temp)
        inputs, ref, native = root / 'input space', root / 'reference', root / 'native'
        inputs.mkdir(); ref.mkdir(); native.mkdir()
        source = Path(DefaultValues.TESTRUN_GENOMES) / 'TEST2.tst'
        # Exercise gzip, CRLF, multi-line sequences, normal training, and small-bin meta mode.
        records = SeqReader().read_nucleotide_sequences(source)
        first = next(iter(records.items()))
        cases = {
            'normal.fa': source.read_bytes(),
            'crlf.fa': source.read_bytes().replace(b'\n', b'\r\n'),
            'small.fa': ('>' + first[0] + '\n' + first[1][:50000] + '\n').encode(),
            'compressed.fa.gz': gzip.compress(source.read_bytes()),
            'no_final_newline.fa': source.read_bytes().rstrip(b'\n'),
            'no_final_newline.fa.gz': gzip.compress(source.read_bytes().rstrip(b'\n')),
        }
        rows = []
        expected = {}
        for filename, data in cases.items():
            path = inputs / filename
            path.write_bytes(data)
            name = path.stem
            # Reference uses shell interpolation: safe symlink for its command.
            safe = root / filename
            safe.symlink_to(path)
            metrics = ProdigalRunner(str(ref), str(safe)).run(str(safe))
            protein = ref / (name + '.faa')
            calc = MetadataCalculator(str(protein))
            _, aa, counts = calc.calculate_amino_acid_counts()
            metadata = counts + [calc.calculate_amino_acid_length()[1], calc.calculate_CDS()[1]]
            expected[name] = (metrics, metadata)
            rows.append(name + '\t' + str(path) + '\n')
        manifest = root / 'inputs.tsv'
        manifest.write_text(''.join(rows))
        command = [executable, '--checkm2-native', 'prepare', '--out', str(native),
                   '--threads', '4', '--manifest', str(manifest), '--prodigal', prodigal,
                   '--genes', '0', '--ttable', '0']
        subprocess.run(command, check=True)
        seen = set()
        with (native / 'metadata.tsv').open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                name = row['Name']; metrics, metadata = expected[name]
                assert name not in seen
                seen.add(name)
                # ProdigalRunner tuple order differs from the report's order.
                fields = ['Translation_Table_Used', 'Coding_Density', 'Contig_N50',
                          'Average_Gene_Length', 'Genome_Size', 'Total_Coding_Sequences',
                          'GC_Content', 'Total_Contigs', 'Max_Contig_Length']
                for key, value in zip(fields, metrics[1:]):
                    assert float(row[key]) == value, (name, key, row[key], value)
                for key, value in zip(list('ACDEFGHIKLMNPQRSTVWY') + ['AALength', 'CDS'], metadata):
                    assert float(row[key]) == value, (name, key)
                assert SeqReader().read_nucleotide_sequences(str(ref / (name + '.faa'))) == \
                       SeqReader().read_nucleotide_sequences(str(native / 'protein_files' / (name + '.faa')))
        assert seen == set(expected)
        # Failure must propagate rather than leaving a successful partial result.
        broken = command.copy()
        broken[broken.index('--out') + 1] = str(root / 'failed')
        broken[broken.index('--prodigal') + 1] = '/nonexistent/prodigal'
        assert subprocess.run(broken, stdout=subprocess.PIPE, stderr=subprocess.PIPE).returncode != 0
        print('PASS: 6 native/reference preprocessing cases and child-process failure propagation')


if __name__ == '__main__':
    main()
