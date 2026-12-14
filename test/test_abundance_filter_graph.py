"""Verify identical graph edges and final bins with scalar and batched depth filters."""

import csv
import os
from pathlib import Path
import random
import subprocess
import sys

sys.dont_write_bytecode = True
from test_coverage_edges import write_bam


def main():
    binary = str(Path(sys.argv[1]).resolve())
    work = Path(sys.argv[2]).resolve()
    work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(741)
    # The production fused graph is selected above 25000 contigs. Include
    # ties, missing winners, a partial batch and a partial final tile.
    names = [f"contig_{i}" for i in range(25003)]
    sequence = "".join(rng.choice("ACGT") for _ in range(5200))
    other = "".join(rng.choice("ACGT") for _ in range(5200))
    fasta = work / "assembly.fa"
    with fasta.open("w") as stream:
        for i, name in enumerate(names):
            seq = sequence
            if i < 203 and i % 5 == 3:
                seq = "N" * len(sequence)
            if i < 203 and i % 5 == 4:
                seq = other
            stream.write(f">{name}\n{seq}\n")

    dims = 8
    patterns = [[rng.randrange(1, 10) for _ in range(dims)] for _ in range(5)]
    profiles = {}
    for i, name in enumerate(names):
        if i >= 203 or i % 17 == 0:
            values = [0] * dims
        elif i % 11 == 0:
            values = patterns[0]
        else:
            values = [x + rng.choice((-1, 0, 0, 1)) for x in patterns[i % 5]]
        profiles[name] = values
    bams = [work / f"sample-{s}.bam" for s in range(dims)]
    for sample, bam in enumerate(bams):
        write_bam(bam, sequence, sample, profiles)

    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("RABBIT_", "RB_", "OMP_"))}
    env.update(RABBIT_ABD_Q8="0", RABBIT_ABD_RANK8="0")
    outputs = []
    for label, flags in [
        ("scalar", {"RABBIT_NO_ABD_BATCH": "1"}),
        ("batch", {}),
        ("rank8", {"RABBIT_ABD_RANK8": "1", "RABBIT_JTILE": "128"}),
    ]:
        prefix = work / label
        dump = prefix.with_suffix(".edges.tsv")
        cmd = [binary, "bin", "--fasta", str(fasta), "--bam", *map(str, bams),
               "--output", str(prefix), "--seed", "42", "--threads", "4",
               "--max-edges", "7", "--min-bin-size", "20000",
               "--marker-cache-dir", str(work / "marker-cache")]
        result = subprocess.run(cmd, env=dict(env, RB_PAIR_DUMP=str(dump), **flags),
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                universal_newlines=True, timeout=120)
        prefix.with_suffix(".log").write_text(result.stdout)
        if result.returncode:
            raise AssertionError(f"{label}: {result.stdout}")
        if label == "batch" and "conservative batched dot" not in result.stdout:
            raise AssertionError("batch filter was not exercised")
        graph = sorted(dump.read_text().splitlines()[1:])
        if not graph:
            raise AssertionError(f"{label}: fixture produced no edges")
        with prefix.with_suffix(".bins.tsv").open() as stream:
            bins = [{k: v for k, v in row.items() if k != "FileName"}
                    for row in csv.DictReader(stream, delimiter="\t")]
        outputs.append((graph, bins, prefix.with_suffix(".members.tsv").read_bytes()))
        if outputs[-1] != outputs[0]:
            raise AssertionError(f"graph, bin stats or members differ: {label}")
    print("Batched depth filters match scalar graph and final memberships")


if __name__ == "__main__":
    main()
