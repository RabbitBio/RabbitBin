"""Verify absolute depth screening before PMH top-N and deterministic graph construction."""

import csv
import os
from pathlib import Path
import random
import subprocess
import sys

sys.dont_write_bytecode = True
from test_coverage_edges import write_bam, absolute_score, DEFAULT_EDGE_CUTOFF


def check_graph(count):
    binary = str(Path(sys.argv[1]).resolve())
    work = Path(sys.argv[2]).resolve() / str(count)
    work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(741)
    # Include identical PMH scores, missing winners and partial final tiles.
    names = [f"contig_{i}" for i in range(count)]
    sequence = "".join(rng.choice("ACGT") for _ in range(5200))
    other = "".join(rng.choice("ACGT") for _ in range(5200))
    fasta = work / "assembly.fa"
    with fasta.open("w") as stream:
        for i, name in enumerate(names):
            seq = sequence
            if i >= 203 or i % 5 == 3:
                seq = "N" * len(sequence)
            elif count == 203 and i % 5 == 4:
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
    # Include regular-only profiles with low IDs that could win PMH ties.
    low_mapq = set(names[1:203:11])
    bams = [work / f"sample-{s}.bam" for s in range(dims)]
    for sample, bam in enumerate(bams):
        write_bam(bam, sequence, sample, profiles, low_mapq=low_mapq)

    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("RABBIT_", "RB_", "OMP_"))}
    if count == 203:
        # Compare bounded heaps with the full set of magnitude-qualified
        # one-sample pairs, including exact ties and partial tiles.
        def pairs(limit, threads):
            prefix = work / f"dense-{limit}"
            dump = prefix.with_suffix(".edges.tsv")
            options = dict(env, RB_PAIR_DUMP=str(dump), RABBIT_ITILE="37", RABBIT_JTILE="17")
            subprocess.run([binary, "bin", "--fasta", str(fasta), "--bam", str(bams[0]),
                            "--output", str(prefix), "--seed", "42", "--threads", str(threads),
                            "--max-edges", str(limit), "--min-bin-size", "20000",
                            "--marker-cache-dir", str(work / "marker-cache")],
                           env=options, check=True, timeout=120, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT)
            with dump.open() as stream:
                return {(int(r["name_i"][7:]), int(r["name_j"][7:])): r
                        for r in csv.DictReader(stream, delimiter="\t")}

        full = pairs(count, 1)
        assert all(names[i] not in low_mapq and names[j] not in low_mapq for i, j in full)
        neighbours = [[] for _ in names]
        for (i, j), row in full.items():
            score = float(row["sComp"])
            neighbours[i].append((-score, j))
            neighbours[j].append((-score, i))
        for limit in (1, 7, 43):
            kept = [{j for _, j in sorted(row)[:limit]} for row in neighbours]
            expected = {key: row for key, row in full.items()
                        if key[1] in kept[key[0]] and key[0] in kept[key[1]]}
            if not expected or pairs(limit, 4) != expected:
                raise AssertionError(f"dense mutual top-{limit} changed edges or scores")

    # Compute Q independently. Include all large contigs in column means,
    # even the empty sketches padding the larger assembly. Every third read
    # passes the MAPQ filter in write_bam.
    depth = {k: v + [0 if k in low_mapq else (x + 2) // 3 for x in v]
             for k, v in profiles.items()}
    absolute = absolute_score(depth, dims)

    def eligible_pair(i, j):
        return absolute(depth[names[i]], depth[names[j]]) >= DEFAULT_EDGE_CUTOFF

    outputs = []
    for threads in (1, 4):
        label = f"threads-{threads}"
        prefix = work / label
        dump = prefix.with_suffix(".edges.tsv")
        cmd = [binary, "bin", "--fasta", str(fasta), "--bam", *map(str, bams),
               "--output", str(prefix), "--seed", "42", "--threads", str(threads),
               "--max-edges", "7", "--min-bin-size", "20000",
               "--marker-cache-dir", str(work / "marker-cache")]
        result = subprocess.run(cmd, env=dict(env, RB_PAIR_DUMP=str(dump)),
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                universal_newlines=True, timeout=120)
        prefix.with_suffix(".log").write_text(result.stdout)
        if result.returncode:
            raise AssertionError(f"{label}: {result.stdout}")
        graph = sorted(dump.read_text().splitlines()[1:])
        if not graph:
            raise AssertionError(f"{label}: fixture produced no edges")
        # Equal nonzero PMH scores tie by smaller ID. Construct the expected
        # eligible lists before truncation, then check the mutual graph.
        # The smaller fixture has two distinct positive PMH groups.
        eligible = {}
        for i in range(203):
            if i % 5 == 3:
                continue
            eligible[i] = [j for j in range(203) if j != i and j % 5 != 3
                           and (count > 203 or (j % 5 == 4) == (i % 5 == 4))
                           and eligible_pair(i, j)][:7]
        expected = {(names[i], names[j]) for i in eligible for j in eligible[i]
                    if i < j and i in eligible.get(j, [])}
        with dump.open() as stream:
            actual = {(r["name_i"], r["name_j"]) for r in csv.DictReader(stream, delimiter="\t")}
        if expected != actual:
            raise AssertionError(f"before-top-N screen: missing {len(expected-actual)}, extra {len(actual-expected)}")
        with prefix.with_suffix(".bins.tsv").open() as stream:
            bins = [{k: v for k, v in row.items() if k != "FileName"}
                    for row in csv.DictReader(stream, delimiter="\t")]
        outputs.append((graph, bins, prefix.with_suffix(".members.tsv").read_bytes()))
        if outputs[-1] != outputs[0]:
            raise AssertionError(f"graph, bin stats or members differ: {label}")
    print("Absolute-depth-screened mutual top-N and final memberships agree across threads")


if __name__ == "__main__":
    for size in (203, 25003):
        check_graph(size)
