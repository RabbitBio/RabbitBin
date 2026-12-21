"""Check both depth channels, their minimum and the final Fisher edge weights."""

import csv
import math
import os
from pathlib import Path
import random
import struct
import subprocess
import sys
import zlib


DEFAULT_EDGE_CUTOFF = 0.7153318629591614

PROFILES = {
    "anchor": (10, 20, 30, 40),
    "identical": (10, 20, 30, 40),
    "scaled": (20, 40, 60, 80),
    "above_cut": (13, 27, 41, 55),
    "just_below_cut": (14, 28, 42, 56),
    "below_cut": (15, 30, 45, 60),
    "swapped": (10, 20, 40, 30),
    "reverse": (40, 30, 20, 10),
    "tied": (10, 10, 40, 40),
    "constant": (25, 25, 25, 25),
    "zero": (0, 0, 0, 0),
    "zero_again": (0, 0, 0, 0),
    "low_mapq_left": (10, 12, 0, 0),
    "low_mapq_right": (11, 13, 0, 0),
    "six_reads": (6, 6, 0, 0),
    "seven_reads": (7, 7, 0, 0),
    "near_left": (10, 9, 20, 30),
    "near_right": (9, 10, 20, 30),
    "ratio_left": (100, 10, 20, 30),
    "ratio_right": (90, 5, 20, 30),
    "sparse_left": (10, 0, 20, 30),
    "sparse_right": (9, 0, 20, 30),
}


def ranks(values):
    return [sum(v < x for v in values) + (sum(v == x for v in values) + 1) / 2
            for x in values]


def spearman(a, b):
    a, b = ranks(a), ranks(b)
    a = [x - sum(a) / len(a) for x in a]
    b = [x - sum(b) / len(b) for x in b]
    scale = math.sqrt(sum(x * x for x in a) * sum(x * x for x in b))
    return sum(x * y for x, y in zip(a, b)) / scale if scale else 0.0


def near(actual, expected, label):
    if not math.isfinite(actual) or abs(actual - expected) > 2e-6:
        raise AssertionError(f"{label}: got {actual}, expected {expected}")


def check_edges(rows, samples, profiles):
    dimensions = len(next(iter(profiles.values())))
    means = [sum(p[s] for p in profiles.values()) / len(profiles) or 1.0
             for s in range(dimensions)]
    if not rows:
        raise AssertionError("fixture produced no candidate edges")

    def magnitude(x, y, start):
        diff = sum(abs(math.sqrt(x[j] / means[j]) - math.sqrt(y[j] / means[j]))
                   for j in range(start, start + samples))
        return max(0.0, 1.0 - diff / samples)

    for key, row in rows.items():
        a, b = (profiles[row[n]] for n in ("name_i", "name_j"))
        absolute = magnitude(a, b, 0)
        u, v = a[samples:], b[samples:]
        if samples >= 3:
            # Proportions and their square roots preserve within-row order.
            absolute = (absolute + magnitude(a, b, samples)) / 2
            relative = (spearman(a[:samples], b[:samples]) + spearman(u, v)) / 2
        else:
            ratios = [min(x, y) / max(x, y) for x, y in zip(u, v) if max(x, y)]
            relative = sum(ratios) / len(ratios) if ratios else 1.0
        raw = min(absolute, relative) if any(a) or any(b) else 0.0
        weight = raw if raw >= DEFAULT_EDGE_CUTOFF else 0.0
        if samples <= 2 and weight:
            weight = DEFAULT_EDGE_CUTOFF + float(row["sComp"]) * (weight - DEFAULT_EDGE_CUTOFF)
        near(float(row["absolute"]), absolute, f"{key} absolute")
        near(float(row["relative"]), relative, f"{key} relative")
        near(float(row["raw"]), raw, f"{key} raw weight")
        near(float(row["weight"]), weight, f"{key} scored weight")


def write_bam(path, sequence, sample, profiles=PROFILES, low_mapq=()):
    """Full-length alignments give known constant depth; MAPQ adds a distinct block."""
    names = list(profiles)
    length = len(sequence)
    header = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(
        f"@SQ\tSN:{name}\tLN:{length}\n" for name in names)
    data = bytearray(b"BAM\x01" + struct.pack("<i", len(header)) + header.encode())
    data += struct.pack("<i", len(names))
    for name in names:
        encoded = name.encode() + b"\0"
        data += struct.pack("<i", len(encoded)) + encoded + struct.pack("<i", length)
    alphabet = {"A": 1, "C": 2, "G": 4, "T": 8}
    packed = bytes((alphabet[sequence[i]] << 4) | alphabet[sequence[i + 1]]
                   for i in range(0, length, 2))
    for ref, name in enumerate(names):
        for read in range(profiles[name][sample]):
            qname = f"r{ref}_{read}".encode() + b"\0"
            mapq = 60 if name not in low_mapq and read % 3 == 0 else 0
            core = struct.pack("<iiIIiiii", ref, 0,
                               (4681 << 16) | (mapq << 8) | len(qname),
                               1, length, -1, -1, 0)
            record = (core + qname + struct.pack("<I", length << 4) + packed +
                      bytes([30]) * length + b"NMi" + struct.pack("<i", 0))
            data += struct.pack("<i", len(record)) + record
    with path.open("wb") as stream:
        # A BGZF stream consists of independently compressed blocks and EOF.
        chunks = [data[i:i + 60000] for i in range(0, len(data), 60000)] + [b""]
        for chunk in chunks:
            encoder = zlib.compressobj(wbits=-15)
            payload = encoder.compress(chunk) + encoder.flush()
            header = bytes.fromhex("1f8b08040000000000ff060042430200")
            stream.write(header + struct.pack("<H", len(payload) + 25) + payload +
                         struct.pack("<II", zlib.crc32(chunk), len(chunk)))


def main():
    binary = Path(sys.argv[1]).resolve()
    work = Path(sys.argv[2]).resolve()
    work.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("RABBIT_", "RB_", "OMP_"))}
    rng = random.Random(42)
    sequence = "".join(rng.choice("ACGT") for _ in range(5200))
    fasta = work / "same.fa"
    fasta.write_text("".join(f">{name}\n{sequence}\n" for name in PROFILES))
    bams = [work / f"sample{s}.bam" for s in range(4)]
    low_mapq = ("low_mapq_left", "low_mapq_right")
    for sample, bam in enumerate(bams):
        write_bam(bam, sequence, sample, low_mapq=low_mapq)
    for samples in (1, 2, 3, 4):
        dump = work / f"edges{samples}.tsv"
        cmd = [str(binary), "bin", "-a", str(fasta), "--bam", *map(str, bams[:samples]),
               "--threads", "2", "-o", str(work / f"run{samples}")]
        subprocess.run(cmd, env=dict(env, RB_PAIR_DUMP=str(dump)), check=True, timeout=60)
        with dump.open() as stream:
            rows = {tuple(sorted((r["name_i"], r["name_j"]))): r
                    for r in csv.DictReader(stream, delimiter="\t")}
        features = {name: list(p[:samples]) + [0 if name in low_mapq else math.ceil(x / 3)
                                              for x in p[:samples]]
                    for name, p in PROFILES.items()}
        check_edges(rows, samples, features)
        if samples <= 2:
            near(float(rows["near_left", "near_right"]["relative"]), .75,
                 "one and two samples both use MAPQ ratios")
            # Two vs three MAPQ reads fail the cutoff even with near-identical total depth.
            weak = rows["seven_reads", "six_reads"]
            near(float(weak["raw"]), 2 / 3, "weaker MAPQ channel")
            assert float(weak["absolute"]) > DEFAULT_EDGE_CUTOFF
            assert float(weak["weight"]) == 0
            missing = rows[low_mapq]
            near(float(missing["raw"]), float(missing["absolute"]), "jointly absent MAPQ")
            assert float(missing["weight"]) > 0
            assert float(rows["zero", "zero_again"]["weight"]) == 0
        else:
            assert ("anchor", "constant") not in rows
            assert ("anchor", "reverse") not in rows
            assert ("anchor", "identical") in rows

    # A pair of identical contigs is one core. Test both sides of the
    # inclusive default threshold, the same IDs and optional FASTA output.
    sequence = sequence * 19 + sequence[:1200]
    assert len(sequence) == 100000
    fasta = work / "boundary.fa"
    fasta.write_text(f">left\n{sequence}\n>right\n{sequence}\n")
    bam = work / "boundary.bam"
    write_bam(bam, sequence, 0, {"left": (2,), "right": (2,)})
    for label, args in [("exact", []), ("above", ["--min-bin-size", "200001"])]:
        prefix = work / label
        cmd = [str(binary), "bin", "-a", str(fasta), "--bam", str(bam),
               "-t", "2", "--bin-fasta", "--bioboxes", "-o", str(prefix), *args]
        subprocess.run(cmd, env=env, check=True, timeout=60)
        with (work / (label + ".members.tsv")).open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        if label == "exact":
            assert [(r["BinNum"], r["SequenceName"]) for r in rows] == [
                ("1", "left"), ("1", "right")]
            assert (work / "exact_bin_001.fa").read_text().count(">") == 2
        else:
            assert rows == []

    # The confidence report needs the original graph after refinement.
    subprocess.run([str(binary), "bin", "-a", str(fasta), "--bam", str(bam),
                    "-t", "2", "--confidence", "-o", str(work / "scored")],
                   env=env, check=True, timeout=60)
    with (work / "scored.confidence.tsv").open() as stream:
        scores = list(csv.DictReader(stream, delimiter="\t"))
    assert [(r["ContigName"], r["BinNum"]) for r in scores] == [
        ("left", "1"), ("right", "1")]
    assert all(float(r["Confidence"]) > 0 for r in scores)


if __name__ == "__main__":
    main()
