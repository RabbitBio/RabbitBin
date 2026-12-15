"""Exercise the installed driver conventions and native features without CheckM2."""
from array import array
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile


def main():
    binary = Path(sys.argv[1]).resolve()
    driver = binary.parents[1] / 'share/rabbitbin/rabbitbin_checkm2.py'
    paths = runpy.run_path(str(driver))['annotation_paths']
    with tempfile.TemporaryDirectory(prefix='checkm2 features ') as tmp:
        out = Path(tmp)
        directory = out / 'diamond_output'
        directory.mkdir()
        assert paths(out, 1) == [directory / 'DIAMOND_RESULTS.tsv']
        assert paths(out, 2) == [directory / 'DIAMOND_RESULTS_0.tsv', directory / 'DIAMOND_RESULTS_1.tsv']
        # One bin has three hits for the same KO. The other has no hits.
        # Pathways count presence, while modules count copies and repeated KOs.
        metadata = list(range(22))
        row = '\t'.join(map(str, [0] * 9 + metadata))
        (out / 'metadata.tsv').write_text('header\nA\t' + row + '\nB\t' + row + '\n')
        schema = out / 'schema.tsv'
        schema.write_text('K\tK1\nK\tK2\nP\tpath\t2\t0,1\nM\tmodule\t4\t0,0,1\nC\tcategory\t1\t1\n')
        hits = paths(out, 1)[0]
        hits.write_text(''.join('AΩ{}\tref~K1\t0\n'.format(i) for i in range(3)), encoding='utf-8')
        annotations = out / 'annotations.tsv'
        annotations.write_text(str(hits) + '\n')
        command = [str(binary), '--checkm2-native', 'features', '--out', str(out),
                   '--schema', str(schema), '--annotations', str(annotations), '--threads', '2']
        subprocess.run(command, check=True)
        values = array('d', (out / 'features.f64').read_bytes()).tolist()
        assert values == metadata + [3, 0, 0.5, 1.5, 0] + metadata + [0] * 5
        schema.write_text('K\tK1\nP\tbad\t1\t999\n')
        bad = subprocess.run(command, stderr=subprocess.PIPE)
        assert bad.returncode == 1 and b'Invalid KO index' in bad.stderr


if __name__ == '__main__':
    main()
