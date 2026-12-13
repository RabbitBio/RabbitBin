"""Check the actual CLI under a restricted Linux CPU allocation."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def main():
    binary = Path(sys.argv[1]).resolve()
    bam = Path(__file__).resolve().parent / "contigs-1000.fastq.bam"
    cpus = sorted(os.sched_getaffinity(0))
    subset = cpus[::2][:3] if len(cpus) >= 5 else cpus[:3]
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_", "KMP_"))}
    with tempfile.TemporaryDirectory() as work:
        def run(mask, *args, **extra):
            result = subprocess.run(
                [str(binary), "depth", "--bam", str(bam), "--out", work + "/depth", *args],
                env=dict(env, **extra), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                universal_newlines=True, check=True,
                preexec_fn=lambda: os.sched_setaffinity(0, mask),
            )
            return int(re.search(r"file\(s\), (\d+) threads", result.stdout)[1])

        # The cgroup quota may be smaller than the CPU mask on CI workers.
        available = run(subset)
        if not 1 <= available <= len(subset) or run(subset[:1]) != 1:
            raise RuntimeError("default exceeds CPU affinity")
        if run(subset, "-t", "0", OMP_NUM_THREADS="1", OMP_DYNAMIC="true") != available:
            raise RuntimeError("automatic selection followed a stale OpenMP default")
        if run(subset, "-t", "1") != 1 or run(subset, OMP_THREAD_LIMIT="1") != 1:
            raise RuntimeError("explicit worker limit ignored")


if __name__ == "__main__":
    main()
