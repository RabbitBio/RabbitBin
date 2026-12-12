"""Cache only the per-assembly marker table. No depth, partitions or gold data."""

import hashlib
import json
import os
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from markers import DIGESTS, check_reference

HERE = Path(__file__).resolve().parent


def default_directory():
    base = os.environ.get("XDG_CACHE_HOME")
    return (Path(base) if base else Path.home() / ".cache") / "rabbitbin" / "markers"


def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def stamp(assembly):
    st = assembly.stat()
    return [st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns]


def cache_path(directory, assembly, strict):
    # A cheap negative lookup lets a first extraction overlap the full input
    # checksum. A matching stat tuple alone never authorizes reuse.
    identity = dict(
        input=stamp(assembly),
        strict=strict,
        profiles=DIGESTS,
        implementation={
            name: sha256(HERE / name)
            for name in (
                "hmm_backend.py",
                "markers.py",
                "seed_markers.py",
                "marker_cache.py",
                "bin/marker_seed",
                "bin/hmm/manifest.json",
                "bin/hmm/liblibeasel.so",
                "bin/hmm/liblibhmmer.so",
            )
        },
    )
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    return directory / (key + ".json")


def read_table(path, digest):
    try:
        record = json.loads(path.read_bytes())
        payload = record["table"].encode("utf-8")
        if (
            record["key"] == path.stem
            and record["assembly_sha256"] == digest
            and record["table_sha256"] == hashlib.sha256(payload).hexdigest()
        ):
            return payload
    except (OSError, AttributeError, TypeError, KeyError, ValueError):
        pass
    return None


def save_table(path, digest, payload):
    record = dict(
        key=path.stem,
        assembly_sha256=digest,
        table_sha256=hashlib.sha256(payload).hexdigest(),
        table=payload.decode("utf-8"),
    )
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    f = tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False)
    temporary = Path(f.name)
    try:
        with f:
            json.dump(record, f)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def cached_extraction(directory, assembly, output, strict, extract):
    start = time.monotonic()
    check_reference()
    before = stamp(assembly)
    path = cache_path(directory, assembly, strict)
    output.parent.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=1) as pool:
        checksum = pool.submit(sha256, assembly)
        table = read_table(path, checksum.result()) if path.is_file() else None
        if table is None:
            report = extract()
        else:
            output.write_bytes(table)
            report = dict(marker_contigs=table.count(b"\n"), gold_used=False, strict_hmm=strict)
        digest = checksum.result()
    if stamp(assembly) != before:
        raise RuntimeError("assembly changed during marker extraction")
    if table is None:
        try:
            save_table(path, digest, output.read_bytes())
        except OSError as error:
            print(f"Cannot save marker cache at {path}: {error}", file=sys.stderr)
    report.update(
        cache_hit=table is not None,
        cache_path=str(path),
        assembly_sha256=digest,
        total_s=time.monotonic() - start,
    )
    Path(str(output) + ".json").write_text(json.dumps(report, indent=2) + "\n")
    return report
