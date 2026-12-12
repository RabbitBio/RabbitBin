"""Fixed candidate reuse must match separately executed native refinements."""

import csv
import os
import random
import struct
import subprocess
import sys
from pathlib import Path

binary = Path(sys.argv[1]).resolve()
work = Path(sys.argv[2]).resolve()
work.mkdir(exist_ok=True, parents=True)
rng = random.Random(105)
sequence = "".join(rng.choices("ACGT", k=15000))
names = [f"c{i}" for i in range(120)]
lengths = [15000] * 120 + [220000, 1000]
names += ["singleton", "short"]
assembly = work / "assembly.fa"
depth = work / "depth.tsv"
assembly.write_text(
    "".join(
        f">{name}\n" + (sequence * ((length + 14999) // 15000))[:length] + "\n"
        for name, length in zip(names, lengths)
    )
)
profiles = [[3, 10, 22, 8, 2, 9], [20, 2, 9, 18, 11, 3], [2, 22, 10, 2, 17, 9]]
with depth.open("w") as f:
    f.write(
        "contigName\tcontigLen\ttotalAvgDepth"
        + "".join(f"\ts{s}\ts{s}-var" for s in range(6))
        + "\n"
    )
    for i, (name, length) in enumerate(zip(names, lengths)):
        values = [v + rng.random() * 4 for v in profiles[min(i // 40, 2)]]
        f.write(f"{name}\t{length}\t10" + "".join(f"\t{v}\t0" for v in values) + "\n")
env = {k: v for k, v in os.environ.items() if not k.startswith(("RABBIT_", "RB_", "OMP_"))}


def run(name, args, extra=None, minimum=200000, threads=2):
    with (work / (name + ".log")).open("w") as f:
        subprocess.run(
            [
                str(binary),
                "bin",
                "--threads",
                str(threads),
                "--seed",
                "42",
                "--min-bin-size",
                str(minimum),
                "--no-bin-fasta",
                "--output",
                str(work / name),
                *map(str, args),
            ],
            env=dict(env, **(extra or {})),
            stdout=f,
            stderr=f,
            check=True,
            timeout=45,
        )


def rows(path):
    with path.open() as f:
        return [(r["BinNum"], r["SequenceName"]) for r in csv.DictReader(f, delimiter="\t")]


cache = work / "fresh.cache"
shared = work / "shared"
shared.mkdir(exist_ok=True)
run("standard", ["--assembly", assembly, "--depth", depth, "--save-cache", cache])
run(
    "reused",
    [
        "--load-cache",
        cache,
        "--export-candidates",
        shared,
        "--export-model-features",
        work / "measurements.bin",
    ],
)
assert rows(work / "standard.members.tsv") == rows(work / "reused.members.tsv")
options = {
    "split": ["--no-recruit"],
    "native_edge80": ["--min-edge-score", "80"],
    "native_edge90": ["--min-edge-score", "90"],
    "native_power2": [],
    "native_split50": ["--split-silhouette", ".5"],
    "native_edge80_core": ["--min-edge-score", "80", "--no-recruit"],
    "native_edge90_core": ["--min-edge-score", "90", "--no-recruit"],
}
for name, opts in options.items():
    run(
        name,
        ["--load-cache", cache, *opts],
        {"RABBIT_EDGE_POWER": "2" if name == "native_power2" else "1"},
        minimum=1 if name == "split" else 200000,
    )
assert (work / "measurements.bin").read_bytes()[:8] == b"RBMODEL1"
assert len(rows(work / "standard.members.tsv")) > 50


# Exercise shared sorted edges and independent ordered sweeps on larger hosts.
parallel = work / "parallel"
parallel.mkdir(exist_ok=True)
run("concurrent", ["--load-cache", cache, "--export-candidates", parallel], threads=16)
assert rows(work / "reused.members.tsv") == rows(work / "concurrent.members.tsv")
for name in options:
    assert (shared / (name + ".labels.i32")).read_bytes() == (
        parallel / (name + ".labels.i32")
    ).read_bytes(), name


# A per-invocation scheduling budget changes parallelism, never partitions.
budget = work / "thread-budget.txt"
budget.write_text("1\n")
budgeted = work / "budgeted"
budgeted.mkdir(exist_ok=True)
run(
    "limited",
    ["--load-cache", cache, "--export-candidates", budgeted, "--phase-thread-budget-file", budget],
)
assert rows(work / "standard.members.tsv") == rows(work / "limited.members.tsv")
assert "Phase thread budget: refinement = 1" in (work / "limited.log").read_text()
for name in options:
    assert (shared / (name + ".labels.i32")).read_bytes() == (
        budgeted / (name + ".labels.i32")
    ).read_bytes(), name
budget.write_text("3\n")
bad = subprocess.run(
    [
        str(binary),
        "bin",
        "--threads",
        "2",
        "--load-cache",
        str(cache),
        "--output",
        str(work / "over-budget"),
        "--phase-thread-budget-file",
        str(budget),
    ],
    env=env,
    stdout=subprocess.PIPE,
    stderr=subprocess.PIPE,
    universal_newlines=True,
    timeout=10,
)
assert bad.returncode != 0 and "invalid phase thread budget" in bad.stderr
print("Phase budgets preserve partitions and reject values above the request")

# Binary handoffs must retain output IDs and the raw-measurement row order.
with (work / "measurements.bin").open("rb") as f:
    assert f.read(8) == b"RBMODEL1"
    n, ns, _, _ = struct.unpack("<QQQQ", f.read(32))

    def strings():
        count = struct.unpack("<Q", f.read(8))[0]
        return [f.read(struct.unpack("<I", f.read(4))[0]).decode() for _ in range(count)]

    ordered_names = strings() + strings()
assert len(ordered_names) == n + ns
for name in ("baseline", *options):
    labels = struct.unpack(
        "<" + "i" * len(ordered_names), (shared / (name + ".labels.i32")).read_bytes()
    )
    actual = {key: str(label + 1) for key, label in zip(ordered_names, labels) if label >= 0}
    expected = {
        key: label
        for label, key in rows(
            work / ("standard.members.tsv" if name == "baseline" else name + ".members.tsv")
        )
    }
    assert actual == expected, name
print("Atomic binary handoffs preserve every row identity and label ID")

# Feed the final selector's row format directly to the native writer, without
# requiring the optional Python stack, a model download or any labeled data.
selected = work / "selected"
selected.mkdir(exist_ok=True)
command = [
    str(binary),
    "bin",
    "--threads",
    "2",
    "--load-cache",
    str(cache),
    "--export-candidates",
    str(selected),
    "--output",
    str(work / "marker-result"),
    "--bioboxes",
]
# Reverse the IDs to ensure output order is independent of hash traversal.
assignment = [2 - (i % 3) if i < 120 else -1 for i in range(len(ordered_names))]
payload = struct.pack("=" + len(assignment) * "i", *assignment)


def pipe_result(data):
    return subprocess.run(
        command,
        env=dict(env, RABBITBIN_MARKER_PIPE="1"),
        input=data,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=30,
    )


for broken in (payload[:-4], payload + b"x", struct.pack("=i", -2) + payload[4:]):
    assert pipe_result(broken).returncode != 0
result = pipe_result(payload)
assert result.returncode == 0, result.stderr
with (work / "marker-result.members.tsv").open() as f:
    reader = csv.DictReader(f, delimiter="\t")
    assert reader.fieldnames == ["BinNum", "SequenceName", "TotalDepth"]
    assert {r["SequenceName"]: int(r["BinNum"]) for r in reader} == {
        name: label + 1 for name, label in zip(ordered_names, assignment) if label >= 0
    }
with (work / "marker-result.bins.tsv").open() as f:
    bins = list(csv.DictReader(f, delimiter="\t"))
    assert [int(b["BinNum"]) for b in bins] == [1, 2, 3]
    assert all(int(b["TotalLength"]) >= 200000 for b in bins)
assert (work / "marker-result.binning").is_file()
print("Native marker output preserves labels, format and size floor and rejects broken pipes")
