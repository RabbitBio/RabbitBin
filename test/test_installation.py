"""Smoke-test an installed prefix without depending on the checkout cwd."""
import argparse
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--build-dir", type=Path)
    parser.add_argument("--dependency-prefix", type=Path)
    args = parser.parse_args()
    if bool(args.build_dir) != bool(args.dependency_prefix):
        parser.error("--build-dir and --dependency-prefix must be used together")
    if args.build_dir:
        cache = {}
        for line in (args.build_dir / "CMakeCache.txt").read_text().splitlines():
            if line.startswith(("#", "//")) or "=" not in line or ":" not in line:
                continue
            key, value = line.split("=", 1)
            cache[key.split(":", 1)[0]] = value
        keys = ["Boost_INCLUDE_DIR", "HTSlib_INCLUDE_DIR", "HTSlib_LIBRARY",
                "LIBDEFLATE_INCLUDE_DIR", "LIBDEFLATE_LIBRARY", "ZLIB_INCLUDE_DIR",
                "ZLIB_LIBRARY_RELEASE"]
        keys += [k for k in cache if k.startswith("Boost_") and k.endswith("_LIBRARY_RELEASE")]
        for key in keys:
            if not cache.get(key) or cache[key].endswith("-NOTFOUND"):
                raise AssertionError("missing selected dependency: " + key)
            path = Path(cache[key]).resolve()
            try:
                path.relative_to(args.dependency_prefix.resolve())
            except ValueError:
                raise AssertionError("dependency outside requested prefix: " + str(path))
    bindir, data = args.prefix.resolve() / "bin", args.source.resolve() / "test"
    binary = bindir / "rabbitbin"
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("RABBIT_", "RABBITBIN_CHECKM2_", "RB_", "OMP_"))
           and k not in ("LD_LIBRARY_PATH", "LD_PRELOAD", "DYLD_LIBRARY_PATH",
                         "BADMAP", "PCTID", "MINDEPTH")}

    with tempfile.TemporaryDirectory(prefix="rabbitbin installed ") as tmp:
        work = Path(tmp)

        def run(command):
            result = subprocess.run([str(x) for x in command], cwd=str(work), env=env,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    universal_newlines=True, timeout=60)
            if result.returncode:
                raise AssertionError(result.stdout)
            return result.stdout

        version = run([binary, "--version"]).strip()
        if not version.startswith("RabbitBin ") or "(commit " not in version:
            raise AssertionError("missing version metadata: " + version)
        run([binary, "--help"])
        if not (args.prefix.resolve() / "share/rabbitbin/rabbitbin_checkm2.py").is_file():
            raise AssertionError("missing installed CheckM2 driver")
        if "--diamond-jobs" not in run([binary, "checkm2", "--python", sys.executable, "--help"]):
            raise AssertionError("missing installed CheckM2 command")
        # Separate executables are part of the public installation too.
        run([bindir / "rabbit_depth"])
        for filename in ("rabbit_overlap", "run_rabbitbin.sh"):
            if not os.access(str(bindir / filename), os.X_OK):
                raise AssertionError("missing installed executable: " + filename)

        assembly, bam = work / "assembly space.fa", work / "sample one.bam"
        shutil.copyfile(str(data / "contigs.fa"), str(assembly))
        shutil.copyfile(str(data / "contigs-1000.fastq.bam"), str(bam))
        compressed = work / "assembly space.fa.gz"
        with assembly.open("rb") as source, gzip.open(str(compressed), "wb") as dest:
            shutil.copyfileobj(source, dest)
        common = ["--threads", "2", "--unbinned", "--seed", "42"]
        # Building with integration tests must not expose their probes to users.
        if (bindir / "rabbitbin_test_driver").exists():
            raise AssertionError("test driver was installed")
        env["RABBIT_FUSE_DUMP_DEPTH"] = str(work / "depth-probe.tsv")
        env["RB_PAIR_DUMP"] = str(work / "edge-probe.tsv")
        run([binary, "bin", "--assembly", assembly, "--bam", bam,
             "--output", "bam-out"] + common)
        for key in ("RABBIT_FUSE_DUMP_DEPTH", "RB_PAIR_DUMP"):
            if Path(env.pop(key)).exists():
                raise AssertionError("installed binary exposes " + key)
        run([binary, "bin", "--assembly", compressed,
             "--bam", bam, "--output", "gz-out"] + common)
        env["RB_LABEL"] = "installed test"
        run([bindir / "run_rabbitbin.sh"] + common + [assembly, bam])
        outputs = [work / "bam-out.members.tsv", work / "gz-out.members.tsv"]
        outputs += list(work.glob("*.rabbitbin-*/out.members.tsv"))
        if len(outputs) != 3:
            raise AssertionError("missing smoke-test binning output")
        # The bundled 5.4 kb sequence is below the default output threshold.
        for path in outputs:
            if path.read_text().splitlines() != ["BinNum\tSequenceName\tTotalDepth"]:
                raise AssertionError("unexpected smoke-test membership: " + str(path))
            unbinned = path.with_name(path.name.replace(".members.tsv", ".unbinned.fa"))
            if not unbinned.read_text().startswith(">"):
                raise AssertionError("missing unbinned sequence")
        print(version)
        print("installed BAM, gzip and wrapper smoke tests passed")


if __name__ == "__main__":
    main()
