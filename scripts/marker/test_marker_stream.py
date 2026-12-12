"""Regression tests for buffered FASTA parsing and streamed HMM confirmation."""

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
        # A fresh process loads the owned backend before PyHMMER. Compare
        # against ordinary alignment-producing searches on the same library.
        code = """
from concurrent.futures import ThreadPoolExecutor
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
    for hit in hits:
        for domain in hit.domains:
            assert domain.alignment.target_sequence is not None
    for full,strict in [(False,False),(False,True),(True,False),(False,False)]:
        pipe.clear()
        assert search_scores(pipe,hmm,block,full,strict)==expected, (p,full,strict)
        assert _set_score_only(0)==0
with ThreadPoolExecutor(max_workers=4) as pool:
    list(pool.map(check,range(len(hmms))))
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
        subprocess.run([sys.executable, "-c", code], env=environment, check=True, timeout=120)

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
            for mode in ("serial", "stream", "strict", "full_alignments"):
                output = root / mode / "markers.tsv"
                command = [
                    sys.executable,
                    str(HERE / "seed_markers.py"),
                    "--assembly",
                    str(assembly),
                    "--output",
                    str(output),
                    "--threads",
                    "4",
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
                subprocess.run(
                    command, env=environment, capture_output=True, check=True, timeout=30
                )
                outputs.append(output.read_bytes())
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


if __name__ == "__main__":
    unittest.main()
