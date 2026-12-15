#!/usr/bin/env python3
"""Check output ownership, argument validation and failure propagation."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import runpy
import subprocess
import sys
import tempfile


def check_helper_selection(root):
    if sys.platform != 'linux' or platform.machine() != 'x86_64':
        return
    api = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'scripts/rabbitbin_checkm2.py'))
    choose = api['tuned_executable']
    ref = root / 'reference-prodigal'
    ref.write_bytes(b'known reference fixture')
    api['REFERENCE_BINARIES']['prodigal'] = hashlib.sha256(ref.read_bytes()).hexdigest()
    args = argparse.Namespace(native_exe=str(root/'bin/rabbitbin'), prodigal=None, ttable=None)
    directory = root / 'libexec/rabbitbin/checkm2'
    directory.mkdir(parents=True)
    body = b'optimized helper fixture'
    checksum = hashlib.sha256(body).hexdigest()
    helper = directory / ('prodigal-' + checksum)
    helper.write_bytes(body)
    (directory / 'manifest.json').write_text(json.dumps({'schema': 1, 'helpers': {'prodigal': checksum}}))
    assert choose(args, 'prodigal', str(ref), None) == str(helper)
    previous = {'fingerprint': {'executables_sha256': {str(ref): api['REFERENCE_BINARIES']['prodigal']}}}
    assert choose(args, 'prodigal', str(ref), previous) == str(ref)
    args.prodigal = str(ref)
    assert choose(args, 'prodigal', str(ref), None) == str(ref)
    args.prodigal = None
    helper.write_bytes(b'damaged')
    try:
        choose(args, 'prodigal', str(ref), None)
    except ValueError as exc:
        assert 'damaged' in str(exc)
    else:
        raise AssertionError('Modified helper was accepted')
    ref.write_bytes(b'unrecognized upstream build')
    assert choose(args, 'prodigal', str(ref), None) == str(ref)


def main():
    binary = str(Path(sys.argv[1]).resolve())
    with tempfile.TemporaryDirectory(prefix='rabbitbin-checkm2-cli-') as temp:
        root = Path(temp)
        check_helper_selection(root)
        bins = root / 'input space'; bins.mkdir()
        fasta = bins / 'bin.fa'; fasta.write_text('>contig\n' + 'ACGT' * 100 + '\n')
        database = root / 'test.dmnd'; database.write_bytes(b'not used by preflight tests')
        common = [binary, '--checkm2', '--python', sys.executable, '-i', str(bins), '-x', 'fa',
                  '--database_path', str(database)]

        def reject(arguments, contains):
            p = subprocess.run(arguments, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               text=True, timeout=30)
            assert p.returncode != 0, p.stdout
            assert contains in p.stderr, p.stderr

        out = root / 'unowned'; out.mkdir()
        keep = out / 'keep'; keep.write_text('important existing output')
        reject(common + ['-o', str(out), '--force'], 'Output exists')
        assert keep.read_text() == 'important existing output'

        owned = root / 'owned'; owned.mkdir()
        (owned / 'rabbitbin_checkm2.json').write_text(json.dumps({'workflow': 'rabbitbin-checkm2-v1'}))
        source = owned / 'bin.fa'; source.write_text(fasta.read_text())
        reject([binary, '--checkm2', '--python', sys.executable, '-i', str(source),
                '-o', str(owned), '--database_path', str(database), '--force'], 'must not contain input')
        assert source.read_text() == fasta.read_text()

        link = root / 'link'
        link.symlink_to(owned, target_is_directory=True)
        reject(common + ['-o', str(link), '--force'], 'symlink')
        assert source.read_text() == fasta.read_text()

        # A symlink inside the input directory can also refer to the output.
        (bins / 'other.fa').symlink_to(source)
        reject(common + ['-o', str(owned), '--force'], 'must not contain input')
        (bins / 'other.fa').unlink()
        assert source.read_text() == fasta.read_text()

        reject(common + ['-o', str(root / 'invalid'), '-t', '0'], 'threads must be positive')
        assert not (root / 'invalid').exists()

        other = root / 'other'; other.mkdir()
        duplicate = other / 'bin.fa'; duplicate.write_text(fasta.read_text())
        reject([binary, '--checkm2', '--python', sys.executable, '-i', str(fasta), str(duplicate),
                '-o', str(root / 'duplicate')], 'Duplicate bin basename')

        failed = root / 'failed'
        reject(common + ['-o', str(failed), '--prodigal', '/bin/false'], 'Error')
        record = json.loads((failed / 'rabbitbin_checkm2.json').read_text())
        assert record['status'] == 'failed', record
        reject(common + ['-o', str(failed), '--resume'], 'successfully completed')
        assert not (failed / 'quality_report.tsv').exists()
        print('PASS: output ownership, input preservation, invalid threads, duplicate names and failed-stage status')


if __name__ == '__main__':
    main()
