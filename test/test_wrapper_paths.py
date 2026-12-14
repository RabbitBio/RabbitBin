"""Exercise real space-containing paths and direct BAM forwarding."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def run(command, work, env, success=True):
    result = subprocess.run(command, cwd=str(work), env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            universal_newlines=True, timeout=30)
    if (result.returncode == 0) != success:
        raise AssertionError(result.stdout)
    return result.stdout


def main():
    wrapper, data, root = (Path(x).resolve() for x in sys.argv[1:])
    root.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("RABBIT_", "RB_", "OMP_"))
           and k not in ("BADMAP", "PCTID", "MINDEPTH")}
    env["RB_LABEL"] = "space label"
    with tempfile.TemporaryDirectory(prefix="paths ", dir=str(root)) as tmp:
        work = Path(tmp)
        assembly, bam = work / "assembly space.fa", work / "sample one.bam"
        shutil.copyfile(str(data / "contigs.fa"), str(assembly))
        shutil.copyfile(str(data / "contigs-1000.fastq.bam"), str(bam))
        env.update(PCTID="95", MINDEPTH="1")
        command = [str(wrapper), "--threads", "2", "--seed", "42",
                   "--percent-identity", "97", "--min-contig-depth=0",
                   "--min-bin-size", "0", str(assembly), str(bam)]
        stale = work / (assembly.name + ".depth.txt")
        stale.write_text("stale depth must not be used\n")
        log = run(command, work, env)
        if "[marker]" not in log or "Computing depth in-process from 1 BAM" not in log:
            raise AssertionError(log)
        members = list(work.glob("*.rabbitbin-*/out.members.tsv"))
        if len(members) != 1 or len(members[0].read_text().splitlines()) != 2:
            raise AssertionError("unexpected output from the tiny assembly")
        if stale.read_text() != "stale depth must not be used\n":
            raise AssertionError("wrapper modified an existing depth table")
        run(command + ["missing sample.bam"], work, env, success=False)
        run(command[:-1], work, env, success=False)
        run(command[:1] + ["--no-marker"] + command[1:], work, env, success=False)
    print("wrapper forwards BAMs with quoted paths and propagates failures")


if __name__ == "__main__":
    main()
