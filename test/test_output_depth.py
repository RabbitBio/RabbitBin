"""Check raw all-read depth and its length-weighted bin mean in production output."""

import csv
import math
import os
from pathlib import Path
import random
import subprocess
import sys


def table(prefix, suffix):
    with prefix.with_suffix(suffix).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    binary, directory, samtools = sys.argv[1:]
    work = Path(directory).resolve()
    work.mkdir(parents=True, exist_ok=True)
    counts = {"left": (10, 13, 16), "right": (11, 14, 17), "short": (10, 13, 16),
              "regular_only": (39, 47, 59), "empty": (0, 0, 0)}
    lengths = {k: 1800 if k == "short" else 6000 for k in counts}
    rng = random.Random(42)
    segment = "".join(rng.choice("ACGT") for _ in range(600))
    fasta = work / "assembly.fa"
    fasta.write_text("".join(f">{k}\n{segment * (n // 600)}\n" for k, n in lengths.items()))
    markers = work / "markers.tsv"
    markers.write_text("left\tg1\nregular_only\tg2\n")
    env = {k: v for k, v in os.environ.items() if not k.startswith(("RABBIT_", "RB_", "OMP_"))}
    bams = []
    for sample in range(3):
        bam = work / f"s{sample}.bam"
        sam = work / f"s{sample}.sam"
        with sam.open("w") as f:
            f.write("@HD\tVN:1.6\tSO:coordinate\n")
            for name, size in lengths.items():
                f.write(f"@SQ\tSN:{name}\tLN:{size}\n")
            for name, size in lengths.items():
                if name == "empty" and sample == 0:
                    # At 90% and 96% identity neither read passes the ordinary 97% default.
                    for pct in (90, 96):
                        nm = size * (100 - pct) // 100
                        f.write(f"read{pct}\t0\t{name}\t1\t0\t{size}M\t*\t0\t0\t{'A'*size}\t*\tNM:i:{nm}\n")
                for i in range(counts[name][sample]):
                    mq = 60 if name != "regular_only" and i % 3 == 0 else 0
                    # One partial alignment gives a known fractional depth.
                    n = size - 134 if i == 1 else size
                    f.write(f"{name}{i}\t0\t{name}\t1\t{mq}\t{n}M\t*\t0\t0\t{'A'*n}\t*\tNM:i:0\n")
        subprocess.run([samtools, "view", "-b", "-o", bam, sam], check=True)
        bams.append(bam)
        prefix = work / f"run{len(bams)}"
        subprocess.run([binary, "bin", "-a", fasta, "--bam", *bams, "-o", prefix,
                        "-t", "2", "--min-bin-size", "5000", "--max-edge-bases", "0",
                        "--confidence", "--qc", "--markers", markers], env=env, check=True, timeout=60)
        totals = {k: sum(n - 134 / lengths[k] for n in values[:len(bams)] if n)
                  for k, values in counts.items()}
        members = table(prefix, ".members.tsv")
        assert sorted(r["SequenceName"] for r in members) == sorted(counts)
        groups = {}
        for row in members:
            name = row["SequenceName"]
            groups.setdefault(row["BinNum"], []).append(name)
            assert math.isclose(float(row["TotalDepth"]), totals[name], rel_tol=5.1e-6), row
        assert any("short" in names and len(names) > 1 for names in groups.values())
        bins = table(prefix, ".bins.tsv")
        assert len(bins) == len(groups)
        for row in bins:
            names = groups[row["BinNum"]]
            bp = sum(lengths[k] for k in names)
            mean = sum(lengths[k] * totals[k] for k in names) / bp
            assert int(row["TotalLength"]) == bp
            assert math.isclose(float(row["LengthWeightedAvgCoveage"]), mean, rel_tol=5.1e-6), row

    # Depth counts matching bases, so accepting both full-length reads gives 0.90 + 0.96.
    for case, args, expected in [
        ("preset", ["--long-read"], 1.86),
        ("explicit97", ["--long-read", "--percent-identity", "97"], 0),
        ("explicit95", ["--percent-identity", "95", "--long-read"], 0.96),
    ]:
        prefix = work / case
        subprocess.run([binary, "bin", "-a", fasta, "--bam", bams[0], "-o", prefix,
                        "-t", "2", "--min-bin-size", "5000", "--max-edge-bases", "0",
                        "--markers", markers, *args], env=env, check=True, timeout=60)
        depths = {r["SequenceName"]: float(r["TotalDepth"]) for r in table(prefix, ".members.tsv")}
        assert depths["empty"] == expected, (args, depths)


if __name__ == "__main__":
    main()
