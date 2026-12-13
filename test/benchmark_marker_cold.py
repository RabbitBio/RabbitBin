"""Paired Linux input-page-cache benchmark. Only run on idle, owned inputs."""

import argparse
import csv
import ctypes
import hashlib
import mmap
import os
import re
import resource
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def evict(path):
    with path.open("rb") as f:
        length = os.fstat(f.fileno()).st_size
        pages = (length + mmap.PAGESIZE - 1) // mmap.PAGESIZE
        os.posix_fadvise(f.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
        vec = (ctypes.c_ubyte * pages)()
        with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_COPY) as mapping:
            addr = ctypes.c_void_p(ctypes.addressof(ctypes.c_char.from_buffer(mapping)))
            if ctypes.CDLL(None, use_errno=True).mincore(addr, ctypes.c_size_t(length), vec):
                raise OSError(ctypes.get_errno(), "mincore failed", str(path))
        # Linux only defines bit zero of each mincore result byte.
        return pages, bytes(vec).translate(bytes(i & 1 for i in range(256))).count(1)


def benchmark(args, output):
    bams = [Path(s.strip()) for s in args.bam_list.read_text().splitlines() if s.strip()]
    thread_args = ["--threads", str(args.threads)] if args.threads else []
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "dataset",
            "method",
            "rep",
            "pages",
            "resident",
            "wall_s",
            "cpu_s",
            "sys_s",
            "read_blocks",
            "peak_rss_kib",
            "marker_s",
            "wait_s",
            "load_s",
            "members_sha256",
            "HQ",
        ]
    )
    expected = {}
    for rep in range(1, args.pairs + 1):
        methods = ["without", "fresh"]
        if rep % 2 == 0:
            methods.reverse()
        for method in methods:
            run = args.output / (method + str(rep))
            run.mkdir()
            cmd = [
                args.binary,
                "bin",
                "-a",
                args.assembly,
                "--bam-list",
                args.bam_list,
                *thread_args,
                "--seed",
                "42",
                "--output",
                run / "out",
                "--min-bin-size",
                "200000",
                "--min-contig-length",
                "1000",
            ]
            if method == "without":
                cmd.append("--no-marker")
            env = dict(
                os.environ,
                RB_TIMING="1",
                RB_DEPTH_PROF="1",
                XDG_CACHE_HOME=str((run / "cache").resolve()),
            )
            with ThreadPoolExecutor(max_workers=8) as pool:
                pages, resident = map(sum, zip(*pool.map(evict, [args.assembly, *bams])))
            if resident:
                raise RuntimeError(f"{resident}/{pages} input pages still resident, aborting run")
            with (run / "run.log").open("w") as log:
                before = resource.getrusage(resource.RUSAGE_CHILDREN)
                start = time.monotonic()
                subprocess.run(
                    ["/usr/bin/time", "-f", "%M", "-o", run / "rss", *cmd],
                    env=env,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=True,
                )
                wall = time.monotonic() - start
                after = resource.getrusage(resource.RUSAGE_CHILDREN)
            system = after.ru_stime - before.ru_stime
            cpu = system + after.ru_utime - before.ru_utime
            reads = after.ru_inblock - before.ru_inblock
            rss = int((run / "rss").read_text())
            digest = hashlib.sha256((run / "out.members.tsv").read_bytes()).hexdigest()
            if expected.setdefault(method, digest) != digest:
                raise RuntimeError(f"membership changed between repetitions of {method}")
            stages = ["", "", ""]
            if method == "fresh":
                marker = re.search(
                    r"\[marker\] computed +stage=(\S+)s +wait=(\S+)s +load=(\S+)s",
                    (run / "run.log").read_text(),
                )
                if not marker:
                    raise RuntimeError("expected a fresh native marker extraction")
                stages = list(map(float, marker.groups()))
            with (run / "amber.txt").open("w") as log:
                subprocess.run(
                    [
                        args.binary,
                        "amber",
                        "--gold",
                        args.gold,
                        "--members",
                        run / "out.members.tsv",
                        "--min-bin-size",
                        "200000",
                        "--output",
                        run / "bins.tsv",
                        *thread_args,
                    ],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=True,
                )
            hq = int(re.search(r"HQ .*?: (\d+)", (run / "amber.txt").read_text())[1])
            with (run / "bins.tsv").open() as bins:
                if any(
                    int(row["total_length"]) < 200000
                    for row in csv.DictReader(bins, delimiter="\t")
                ):
                    raise RuntimeError("undersized bin")
            writer.writerow(
                [
                    args.dataset,
                    method,
                    rep,
                    pages,
                    resident,
                    round(wall, 4),
                    round(cpu, 3),
                    round(system, 3),
                    reads,
                    rss,
                    *stages,
                    digest,
                    hq,
                ]
            )
            output.flush()
            print(args.dataset, method, rep, round(wall, 3), "seconds, HQ", hq, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("binary", "assembly", "bam-list", "gold", "output"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--threads", type=int, default=0, help="default: let RabbitBin choose")
    parser.add_argument("--pairs", type=int, default=2)
    args = parser.parse_args()
    if args.pairs < 1 or args.threads < 0:
        parser.error("pairs must be positive and threads nonnegative")
    args.binary = args.binary.resolve()
    args.output.mkdir(parents=True)
    with (args.output / "times.tsv").open("w", newline="") as output:
        benchmark(args, output)
