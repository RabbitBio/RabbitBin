"""Regression tests for buffered FASTA parsing and streamed HMM confirmation."""

import json
import os
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent


class MarkerStreamTests(unittest.TestCase):
    def test_hmm_sequence_scores_and_thread_local_mode(self):
        # The private score and alignment paths share SIMD kernels. Also
        # run a separate process with the unmodified PyHMMER installation.
        code = """
import json,sys
from concurrent.futures import ThreadPoolExecutor
stock = sys.argv[1] == 'stock'
if stock:
    import pyhmmer
else:
    from hmm_backend import pyhmmer,search_scores,_set_score_only
from markers import profile_database
hmms,thresholds,_=profile_database()
amino=pyhmmer.easel.Alphabet.amino()
def check(p):
    hmm=hmms[p];protein=hmm.consensus.upper()
    texts=[protein,protein+'GGGGGGGG'+protein,
           ''.join('X' if i%13==0 else aa for i,aa in enumerate(protein)),
           protein[:30],'ACDEFGHIKLMNPQRSTVWY'*7,'']
    block=pyhmmer.easel.DigitalSequenceBlock(amino,[
        pyhmmer.easel.TextSequence(name=str(i),sequence=s).digitize(amino)
        for i,s in enumerate(texts)])
    cutoff=thresholds[hmm.accession]
    pipe=pyhmmer.plan7.Pipeline(amino,T=cutoff,incT=cutoff,Z=1)
    hits=pipe.search_hmm(hmm,block)
    expected=[(h.name,h.score,bool(h.reported)) for h in hits]
    if stock:
        return expected
    for hit in hits:
        for domain in hit.domains:
            assert domain.alignment.target_sequence is not None
    for full,strict in [(False,False),(False,True),(True,False),(False,False)]:
        pipe.clear()
        assert search_scores(pipe,hmm,block,full,strict)==expected, (p,full,strict)
        assert _set_score_only(0)==0
    return expected
with ThreadPoolExecutor(max_workers=4) as pool:
    print(json.dumps(list(pool.map(check,range(len(hmms))))))
if stock:
    sys.exit(0)
try:
    search_scores(None, None, None)
except AttributeError:
    assert _set_score_only(0)==0
else:
    raise AssertionError("expected the invalid pipeline to fail")
"""
        environment = dict(
            os.environ,
            PYTHONPATH=str(HERE),
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MALLOC_ARENA_MAX="2",
        )

        def results(mode):
            raw = subprocess.check_output(
                [sys.executable, "-c", code, mode], env=environment, timeout=120
            )
            return json.loads(raw)

        stock = results("stock")
        private = results("private")
        self.assertEqual(len(stock), len(private))
        for profile, (reference, observed) in enumerate(zip(stock, private)):
            with self.subTest(profile=profile):
                self.assertEqual(len(reference), len(observed))
                for (name, score, flag), (got_name, got_score, got_flag) in zip(
                    reference, observed
                ):
                    self.assertEqual((name, flag), (got_name, got_flag))
                    # Wheels may use different compiler flags. Compare the
                    # exact score consumed by marker assignment across builds.
                    self.assertEqual(round(score, 1), round(got_score, 1))

    def test_exact_seed_index_over_full_key_space(self):
        with tempfile.TemporaryDirectory() as temporary:
            binary = Path(temporary) / "index"
            subprocess.run(
                [
                    os.environ.get("CXX", "g++"),
                    "-O2",
                    "-std=c++17",
                    str(HERE / "test_marker_index.cpp"),
                    "-o",
                    str(binary),
                ],
                check=True,
            )
            subprocess.run([str(binary)], check=True, timeout=30)

    def test_fasta_lines_at_every_buffer_boundary(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "lines.cpp"
            binary = root / "lines"
            source.write_text("""#include "fasta_reader.h"
#include <iostream>
#include <cstdint>
int main(int argc,char**argv) {
 rb_fasta_lines(argv[1],[](const char*p,size_t n) {
  uint64_t count=n;std::cout.write((char*)&count,8);std::cout.write(p,n);
 },std::stoull(argv[2]));
}
""")
            subprocess.run(
                ["g++", "-O2", "-std=c++17", "-I", str(HERE), str(source), "-o", str(binary)],
                check=True,
            )
            cases = [
                b"",
                b"\n",
                b"\r\n\n",
                b">a description\r\nAACGT\r\n\n>b\tlabel\nN\rN\nCC",
                b">a\n" + b"A" * 137 + b"\r\n>b\nT\r",
                b">a\nATGC\n",
            ]
            for raw in cases:
                path = root / "assembly.fa"
                path.write_bytes(raw)
                lines = raw.split(b"\n")
                if lines[-1] == b"":
                    lines.pop()
                lines = [line[:-1] if line.endswith(b"\r") else line for line in lines]
                expected = b"".join(struct.pack("<Q", len(line)) + line for line in lines)
                for size in (1, 2, 3, 7, 16, 63):
                    result = subprocess.run(
                        [str(binary), str(path), str(size)], check=True, capture_output=True
                    )
                    self.assertEqual(result.stdout, expected, (raw, size))

    def test_serial_and_streamed_markers_with_duplicate_proteins(self):
        from markers import profile_database

        hmms, _, marker_hash = profile_database()
        hmm = hmms[63]
        codons = dict(
            zip(
                "ACDEFGHIKLMNPQRSTVWY",
                (
                    "GCT",
                    "TGT",
                    "GAT",
                    "GAA",
                    "TTT",
                    "GGT",
                    "CAT",
                    "ATT",
                    "AAA",
                    "CTG",
                    "ATG",
                    "AAT",
                    "CCT",
                    "CAA",
                    "CGT",
                    "TCT",
                    "ACT",
                    "GTT",
                    "TGG",
                    "TAT",
                ),
            )
        )
        protein = hmm.consensus.upper()
        coding = "TAA" + "".join(codons[residue] for residue in protein) + "TAA"
        reverse = coding.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        sequences = {
            "forward": coding,
            "duplicate": coding,
            "reverse": reverse,
            "ambiguous": "N" * 3000,
            "lowercase": coding.lower(),
            "frame2": "N" + coding,
            "frame3": "NN" + coding,
            "reverse2": ("N" + coding).translate(str.maketrans("ACGT", "TGCA"))[::-1],
            "reverse3": ("NN" + coding).translate(str.maketrans("ACGT", "TGCA"))[::-1],
            "iupac_ambiguous": "RYSWKMBDHV" * 300,
            "too_short": coding[:999],
        }
        # Force several independent tasks and repeat the same hits beyond
        # a packed 1024-word chunk boundary on both sides of ambiguous codons.
        for i in range(24):
            sequences[f"chunk{i}"] = "GCT" * 1023 + "NNN" + coding[3:] + "GCT" * 1150
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            assembly = root / "assembly.fa"
            assembly.write_text(
                "".join(
                    ">"
                    + name
                    + " description\r\n"
                    + "\r\n".join(seq[i : i + 61] for i in range(0, len(seq), 61))
                    + "\r\n"
                    for name, seq in sequences.items()
                )
            )
            outputs = []
            environment = dict(
                os.environ, OPENBLAS_NUM_THREADS="1", OMP_WAIT_POLICY="PASSIVE", GOMP_SPINCOUNT="0"
            )
            for mode in ("serial", "stream", "strict", "full_alignments", "legacy_seeds"):
                output = root / mode / "markers.tsv"
                command = [
                    sys.executable,
                    str(HERE / "seed_markers.py"),
                    "--assembly",
                    str(assembly),
                    "--output",
                    str(output),
                    "--threads",
                    "6",
                ]
                if mode == "serial":
                    command += ["--serial-hmm", "--fresh-hmm"]
                if mode == "strict":
                    command += [
                        "--strict-hmm",
                        "--hmm-work-limit",
                        "1",
                        "--load-file",
                        root / "load.txt",
                    ]
                if mode == "full_alignments":
                    command += ["--full-hmm-alignments"]
                if mode == "legacy_seeds":
                    # Old --seeds files contain one fixed threshold per HMM.
                    # A prohibitive value makes accidental reuse observable.
                    raw = (root / "serial" / "markers.tsv.seeds").read_bytes()
                    self.assertEqual(raw[:8], b"RBSEED03")
                    offset = 16 + 4 * len(hmms)
                    legacy = root / "legacy.seeds"
                    legacy.write_bytes(
                        b"RBSEED02"
                        + raw[8:offset]
                        + struct.pack("<f", 1e30) * len(hmms)
                        + raw[offset:]
                    )
                    command += ["--seeds", legacy]
                subprocess.run(
                    command, env=environment, capture_output=True, check=True, timeout=30
                )
                outputs.append(output.read_bytes())
                report = json.loads(Path(str(output) + ".json").read_text())
                self.assertGreater(report["unique_candidates"], 0)
                self.assertLess(report["unique_candidates"], report["candidate_regions"])
            self.assertEqual((root / "load.txt").read_text().strip(), "0")
            for output in outputs[1:]:
                self.assertEqual(outputs[0], output)
            observed = {
                line.split("\t")[0]: set(map(int, line.split("\t")[1:]))
                for line in outputs[0].decode().splitlines()
            }
            for name in (
                "forward",
                "duplicate",
                "reverse",
                "lowercase",
                "frame2",
                "frame3",
                "reverse2",
                "reverse3",
            ):
                self.assertIn(marker_hash[hmm.accession], observed[name])
            self.assertNotIn("ambiguous", observed)
            self.assertNotIn("iupac_ambiguous", observed)
            self.assertNotIn("too_short", observed)
            for i in range(24):
                self.assertIn(marker_hash[hmm.accession], observed[f"chunk{i}"])


if __name__ == "__main__":
    unittest.main()
