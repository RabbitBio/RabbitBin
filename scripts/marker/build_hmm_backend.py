#!/usr/bin/env python3
"""Build the opt-in HMM sequence-score backend from pinned upstream sources.

This is program compilation, with no assembly, BAM or reference HMM input.
The optional SSE trace loop keeps each residue's original summation order.
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERSION = "0.12.3"
ARCHIVE_SHA = "0a4b2f5d8c6c106fce8eb77603387aff94ad8ff8ff1c8094f30fb18cb7694d6e"
ARCHIVE_URL = "https://files.pythonhosted.org/packages/07/b5/7d102e032dbe4ae8f7a85780428a483485ff6b1a18b56b7e4026bc4a1315/pyhmmer-0.12.3.tar.gz"
FLAGS = "-O3 -DNDEBUG -ffp-contract=off"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default=os.environ.get("CC", "gcc"))
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    compiler = shutil.which(args.cc)
    if not compiler:
        raise RuntimeError("C compiler not found: " + args.cc)
    if args.jobs < 1:
        parser.error("jobs must be positive")
    output = HERE / "bin/hmm"
    output.mkdir(parents=True, exist_ok=True)
    patch = HERE / "hmm_scores.patch"
    identity = dict(
        pyhmmer_version=VERSION,
        source_url=ARCHIVE_URL,
        source_sha256=ARCHIVE_SHA,
        builder_sha256=sha(Path(__file__)),
        patch_sha256=sha(patch),
        compiler=compiler,
        compiler_version=subprocess.check_output([compiler, "--version"], text=True).splitlines()[
            0
        ],
        release_flags=FLAGS,
    )
    manifest = output / "manifest.json"
    if manifest.exists():
        previous = json.loads(manifest.read_text())
        if previous.get("build") == identity and all(
            (output / name).exists() and sha(output / name) == digest
            for name, digest in previous["libraries"].items()
        ):
            print("HMM backend is current")
            return
    archive = HERE.parents[1] / "thirdparty" / f"pyhmmer-{VERSION}.tar.gz"
    if not archive.exists():
        archive = output / archive.name
    elif sha(archive) != ARCHIVE_SHA:
        raise RuntimeError("bundled HMM source checksum mismatch")
    if not archive.exists() or sha(archive) != ARCHIVE_SHA:
        temporary = output / "download.tmp"
        urllib.request.urlretrieve(ARCHIVE_URL, temporary)
        if sha(temporary) != ARCHIVE_SHA:
            raise RuntimeError("upstream source checksum mismatch")
        temporary.replace(archive)
    with tempfile.TemporaryDirectory(prefix="hmm-build-", dir=HERE / "bin") as temporary:
        root = Path(temporary)
        with tarfile.open(archive) as source:
            source.extractall(root, filter="data")
        source = root / f"pyhmmer-{VERSION}"
        build = root / "build"
        subprocess.run(
            ["patch", "--batch", "--fuzz=0", "-p1", "-i", str(patch)], cwd=source, check=True
        )
        cmake = source / "CMakeLists.txt"
        original = cmake.read_text()
        old = 'add_subdirectory("src")'
        if original.count(old) != 1:
            raise RuntimeError("unexpected upstream build layout")
        cmake.write_text(
            original.replace(
                old,
                "find_package(Python REQUIRED COMPONENTS Interpreter)\n"
                'add_subdirectory("src/easel")\nadd_subdirectory("src/hmmer")',
            )
        )
        command = [
            "cmake",
            "-S",
            str(source),
            "-B",
            str(build),
            "-DSKBUILD_PROJECT_NAME=pyhmmer",
            "-DSKBUILD_PROJECT_VERSION=" + VERSION,
            "-DBUILD_SHARED_LIBS=ON",
            # PyHMMER otherwise enables SSE4.1 whenever the compiler accepts it.
            # Keep the x86-64 baseline at SSE2 and allow upstream non-x86 backends.
            "-DHAVE_SSE4=OFF",
            "-DCMAKE_BUILD_TYPE=Release",
            "-DCMAKE_C_COMPILER=" + compiler,
            "-DCMAKE_C_FLAGS_RELEASE=" + FLAGS,
            "-DCMAKE_BUILD_WITH_INSTALL_RPATH=ON",
            "-DCMAKE_INSTALL_RPATH=$ORIGIN",
        ]
        subprocess.run(command, check=True)
        subprocess.run(
            ["cmake", "--build", str(build), "--target", "libhmmer", "-j", str(args.jobs)],
            check=True,
        )
        libraries = {}
        for directory, name in (("easel", "liblibeasel.so"), ("hmmer", "liblibhmmer.so")):
            temporary = output / (name + ".tmp")
            shutil.copy2(build / "src" / directory / name, temporary)
            temporary.replace(output / name)
            libraries[name] = sha(output / name)
        shutil.copy2(source / "COPYING", output / "COPYING")
        manifest.write_text(json.dumps(dict(build=identity, libraries=libraries), indent=2) + "\n")


if __name__ == "__main__":
    main()
