"""Assembly-independent HMM-derived seeds + profile-specific confirmation."""

import argparse
import concurrent.futures
import hashlib
import json
import os
import struct
import subprocess
import threading
import time
from pathlib import Path

import numpy as np
from hmm_backend import DIRECTORY as HMM_BACKEND
from hmm_backend import pyhmmer, search_scores
from markers import METACAT, profile_database

HERE = Path(__file__).resolve().parent


def build_seeds(hmms, output, alternatives=True):
    rows = []
    powers = np.asarray([160000, 8000, 400, 20, 1], np.uint32)
    for p, hmm in enumerate(hmms):
        probability = np.asarray(hmm.match_emissions)[1:, :20]
        consensus = probability.argmax(axis=1).astype(np.uint32)
        if len(consensus) < 5:
            continue
        windows = np.lib.stride_tricks.sliding_window_view(consensus, 5)
        positions = [np.arange(len(windows), dtype=np.uint32)]
        words = [windows]
        if alternatives:
            for position in range(5):
                index, residue = np.nonzero(probability[position : position + len(windows)] >= 0.1)
                different = residue != windows[index, position]
                index = index[different]
                residue = residue[different]
                variants = windows[index].copy()
                variants[:, position] = residue
                words.append(variants)
                positions.append(index.astype(np.uint32))
        words = np.concatenate(words)
        positions = np.concatenate(positions)
        # Integer operations preserve exactly the original five-residue seeds.
        ordered = np.sort(words, axis=1)
        valid = np.count_nonzero(np.diff(ordered, axis=1), axis=1) >= 2
        # Sort one numeric key per seed in the same lexicographic order as
        # (word, profile, position). Avoid a structured three-column sort.
        keys = (words[valid] @ powers).astype(np.uint64)
        rows.append((keys << 32) | (p << 16) | (positions[valid] + 4))
    rows = np.unique(np.concatenate(rows))
    background = np.asarray(
        pyhmmer.plan7.Background(pyhmmer.easel.Alphabet.amino()).residue_frequencies
    )
    gates = []
    matrices = []
    for hmm in hmms:
        accession = hmm.accession
        if isinstance(accession, bytes):
            accession = accession.decode()
        cutoff = (hmm.cutoffs.trusted if accession.startswith("TIGR") else hmm.cutoffs.gathering)[0]
        gates.append(min(32.0, 0.5 * cutoff + 8.0))
        matrices.append(
            np.log2(np.maximum(np.asarray(hmm.match_emissions)[1:, :20], 1e-9) / background).astype(
                "<f4"
            )
        )
    with Path(output).open("wb") as f:
        f.write(b"RBSEED02")
        f.write(struct.pack("<II", len(hmms), len(rows)))
        f.write(struct.pack("<" + "I" * len(hmms), *[h.M for h in hmms]))
        f.write(np.asarray(gates, dtype="<f4").tobytes())
        for matrix in matrices:
            f.write(matrix.tobytes())
        packed = np.empty(
            len(rows), dtype=[("key", "<u4"), ("profile", "<u2"), ("position", "<u2")]
        )
        packed["key"] = rows >> 32
        packed["profile"] = (rows >> 16) & 0xFFFF
        packed["position"] = rows & 0xFFFF
        f.write(packed.tobytes())
    return len(rows)


def run(
    assembly,
    output,
    threads=32,
    seeds=None,
    alternatives=True,
    stream=True,
    reuse=True,
    hmm_work_limit=6_000_000,
    full_alignments=False,
    strict=False,
    load_file=None,
):
    if threads < 1:
        raise ValueError("marker threads must be positive")
    stream = bool(stream and threads > 1)
    start = time.monotonic()
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    prefix = str(output)
    hmms, thresholds, marker_hash = profile_database()
    if seeds is None:
        seeds = Path(prefix + ".seeds")
        nseeds = build_seeds(hmms, seeds, alternatives)
    else:
        nseeds = None
    prepared = time.monotonic()
    screen_threads = max(1, threads // 3) if stream else threads
    initial_hmm_threads = max(1, threads - screen_threads) if stream else threads
    if stream and load_file is not None:
        # The coordinated runner also has BAM work ready. Let it borrow the
        # spare slots while the reader and HMM workers drain the stream in
        # parallel. At EOF the HMM queue can use the entire marker budget.
        initial_hmm_threads = min(initial_hmm_threads, screen_threads)
    permits = threading.Semaphore(initial_hmm_threads)
    amino = pyhmmer.easel.Alphabet.amino()
    # Only repeated proteins need an alias list. Keep the profile implicit
    # in the outer index to avoid a tuple and a list per singleton.
    aliases = [{} for _ in hmms]
    unique = [{} for _ in hmms]
    pending = [[] for _ in hmms]
    residues = [0] * len(hmms)
    profile_counts = [0] * len(hmms)
    futures = []
    task_rows = []
    first_task = None
    profile_timings = [dict(candidates=0, seconds=0.0) for _ in hmms]
    worker = threading.local()

    # Publish only scheduling information. Until enough candidates arrive
    # to keep all HMM workers busy, idle slots can scan more BAM ranges.
    outstanding = set()
    previous_load = None

    def publish_load(screening):
        nonlocal previous_load, outstanding
        if load_file is None:
            return
        outstanding = {job for job in outstanding if not job.done()}
        # Queued futures waiting on the semaphore do not use a CPU slot.
        if screening:
            load = screen_threads + min(initial_hmm_threads, len(outstanding))
        else:
            load = min(threads, len(outstanding))
        if load != previous_load:
            temporary = load_file.with_suffix(".tmp")
            temporary.write_text(str(load) + "\n")
            temporary.replace(load_file)
            previous_load = load

    def confirm(item):
        p, hmm, block = item
        with permits:
            timer = time.monotonic()
            accession = hmm.accession
            if isinstance(accession, bytes):
                accession = accession.decode()
            threshold = thresholds[accession]
            # Full-sequence acceptance uses T, not E-values. Z changes reported
            # E-values/domain flags, not scores or the target T decision. This
            # allows work to start before the final database count is known.
            pipeline = getattr(worker, "pipeline", None) if reuse else None
            if pipeline is None:
                pipeline = pyhmmer.plan7.Pipeline(
                    amino, T=threshold, incT=threshold, Z=1 if stream else profile_counts[p]
                )
                if reuse:
                    worker.pipeline = pipeline
            else:
                # clear() resets counters, domains and the RNG seed while
                # retaining the worker's allocated dynamic-programming buffers.
                pipeline.clear()
                pipeline.T = threshold
                pipeline.incT = threshold
                pipeline.Z = 1 if stream else profile_counts[p]
            hits = search_scores(pipeline, hmm, block, full_alignments, strict)
            valid = []
            for name, raw_score, reported in hits:
                score = round(raw_score, 1)
                if reported and score >= threshold:
                    name = name.decode() if isinstance(name, bytes) else name
                    valid.append((name, marker_hash[accession], score))
            return p, valid, len(block), time.monotonic() - timer

    def submit(p, pool):
        nonlocal first_task
        if not pending[p]:
            return
        if first_task is None:
            first_task = time.monotonic()
        item = (p, hmms[p], pyhmmer.easel.DigitalSequenceBlock(amino, pending[p]))
        if stream:
            futures.append(pool.submit(confirm, item))
            if load_file is not None:
                outstanding.add(futures[-1])
        else:
            task_rows.append(item)
        pending[p] = []
        residues[p] = 0

    # The scanner emits only canonical uppercase residues and X. Derive
    # the byte mapping from the loaded alphabet and deduplicate before
    # constructing a PyHMMER object. The serial diagnostic already has one.
    symbols = amino.symbols.encode("ascii")
    digitize = bytes.maketrans(symbols, bytes(range(len(symbols))))

    def accept(p, name, key, pool, seq=None):
        profile_counts[p] += 1
        primary = unique[p].get(key)
        if primary is not None:
            if primary not in aliases[p]:
                aliases[p][primary] = [primary]
            aliases[p][primary].append(name)
        else:
            unique[p][key] = name
            if seq is None:
                seq = pyhmmer.easel.DigitalSequence(amino, name=name, sequence=key)
            pending[p].append(seq)
            residues[p] += len(seq)
            # Bound work by profile length as well as target residues. Large
            # profiles should not leave a long indivisible chunk at EOF.
            if (
                len(pending[p]) >= 128
                or residues[p] >= 100000
                or (hmm_work_limit and hmms[p].M * residues[p] >= hmm_work_limit)
            ):
                submit(p, pool)

    command = [
        HERE / "bin/marker_seed",
        assembly,
        seeds,
        prefix + ".candidates",
        1000,
        screen_threads,
        2,
    ]
    screen_environment = dict(os.environ, MALLOC_ARENA_MAX=str(screen_threads))
    best = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=threads) as pool:
        if stream:
            publish_load(True)
            command.append("--stream")
            process = subprocess.Popen(
                list(map(str, command)),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                env=screen_environment,
            )
            try:
                if process.stdout.read(8) != b"RBHITS01":
                    raise RuntimeError("invalid marker stream signature")
                while True:
                    header = process.stdout.read(8)
                    if len(header) != 8:
                        raise RuntimeError("truncated marker stream")
                    length = struct.unpack("<Q", header)[0]
                    if not length:
                        break
                    if length > 128 * 1024 * 1024:
                        raise RuntimeError("invalid marker batch length")
                    payload = process.stdout.read(length)
                    if len(payload) != length:
                        raise RuntimeError("truncated marker batch")
                    lines = payload.splitlines()
                    if len(lines) % 2:
                        raise RuntimeError("invalid marker batch records")
                    for i in range(0, len(lines), 2):
                        profile, name = lines[i][1:].split(b":", 1)
                        accept(int(profile), name.decode(), lines[i + 1].translate(digitize), pool)
                    publish_load(True)
                report = json.loads(process.stdout.readline())
                status = process.wait()
                if status:
                    raise RuntimeError(process.stderr.read().decode())
            finally:
                # Release the screening budget to HMM workers even on errors,
                # so executor shutdown cannot wait on blocked tasks forever.
                permits.release(threads - initial_hmm_threads)
                if process.poll() is None:
                    process.terminate()
                    process.wait()
                process.stdout.close()
                process.stderr.close()
        else:
            result = subprocess.run(
                list(map(str, command)),
                capture_output=True,
                text=True,
                check=True,
                env=screen_environment,
            )
            report = json.loads(result.stdout)
            for p in range(len(hmms)):
                path = Path(prefix + ".candidates." + str(p) + ".faa")
                if not path.stat().st_size:
                    continue
                with pyhmmer.easel.SequenceFile(str(path), digital=True, alphabet=amino) as source:
                    for seq in source:
                        name = seq.name.decode() if isinstance(seq.name, bytes) else seq.name
                        accept(p, name, bytes(seq.sequence), pool, seq)
        screened = time.monotonic()
        unique_count = sum(map(len, unique))
        unique.clear()
        # Schedule expensive partial chunks first to reduce the final tail.
        for p in sorted(
            range(len(hmms)), key=lambda p: hmms[p].M * sum(map(len, pending[p])), reverse=True
        ):
            submit(p, pool)
        if stream:
            publish_load(False)
        if not stream:
            task_rows.sort(key=lambda t: t[1].M * sum(map(len, t[2])), reverse=True)
            first_task = time.monotonic()
            futures = [pool.submit(confirm, item) for item in task_rows]
        report.update(
            prepare_s=prepared - start,
            screen_s=screened - prepared,
            seeds=nseeds,
            threads=threads,
            screen_malloc_arenas=screen_threads,
            streaming=stream,
            reuse_hmm_workspace=reuse,
            hmm_work_limit=hmm_work_limit,
            full_hmm_alignments=full_alignments,
            strict_hmm=strict or full_alignments,
            screen_threads=screen_threads,
            initial_hmm_threads=initial_hmm_threads,
            final_hmm_threads=threads,
            profile_candidate_counts=profile_counts,
        )
        print(
            json.dumps({k: v for k, v in report.items() if k != "profile_candidate_counts"}),
            flush=True,
        )
        # Aliases are complete now; every duplicate receives its identical
        # target score regardless of when its primary sequence was searched.
        for future in concurrent.futures.as_completed(futures):
            if load_file is not None and len(outstanding) <= threads:
                publish_load(False)
            outstanding.discard(future)
            p, hits, count, seconds = future.result()
            profile_timings[p]["candidates"] += count
            profile_timings[p]["seconds"] += seconds
            for primary, marker, score in hits:
                for name in aliases[p].get(primary, (primary,)):
                    if name not in best or (score, -p) > (best[name][1], -best[name][2]):
                        best[name] = (marker, score, p)
    confirmed = time.monotonic()
    names = []
    with Path(prefix + ".candidates.names.tsv").open() as f:
        for line in f:
            names.append(line.rstrip().split("\t")[1])
    marker_map = {}
    for gene, (marker, score, p) in best.items():
        name = names[int(gene.split("_")[0])]
        marker_map.setdefault(name, set()).add(marker)
    with output.open("w") as f:
        for name in sorted(marker_map):
            f.write(name + "\t" + "\t".join(map(str, sorted(marker_map[name]))) + "\n")
    report.update(
        confirm_s=confirmed - (first_task or screened),
        confirm_tail_s=confirmed - screened,
        total_s=time.monotonic() - start,
        marker_contigs=len(marker_map),
        gold_used=False,
        alternatives=alternatives,
        unique_candidates=unique_count,
        seeds_sha256=hashlib.sha256(Path(seeds).read_bytes()).hexdigest(),
        profile_database_sha256=hashlib.sha256((METACAT / "markers.gz").read_bytes()).hexdigest(),
        hmm_backend_manifest_sha256=hashlib.sha256(
            (HMM_BACKEND / "manifest.json").read_bytes()
        ).hexdigest(),
        marker_mapping_sha256=hashlib.sha256((METACAT / "marker.py").read_bytes()).hexdigest(),
    )
    report["profile_timings"] = profile_timings
    Path(prefix + ".json").write_text(json.dumps(report, indent=2) + "\n")
    print(
        json.dumps(
            {
                k: v
                for k, v in report.items()
                if k not in ("profile_timings", "profile_candidate_counts")
            }
        ),
        flush=True,
    )
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--assembly", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--threads", type=int, default=32)
    p.add_argument("--cache-dir", type=Path, help=argparse.SUPPRESS)
    p.add_argument("--seeds", type=Path)
    p.add_argument("--load-file", type=Path, help=argparse.SUPPRESS)
    p.add_argument("--consensus-only", action="store_true")
    p.add_argument(
        "--serial-hmm",
        action="store_true",
        help="diagnostic: wait for all screening before HMM confirmation",
    )
    p.add_argument(
        "--fresh-hmm",
        action="store_true",
        help="diagnostic: allocate a new HMM workspace for each chunk",
    )
    p.add_argument(
        "--hmm-work-limit",
        type=int,
        default=6_000_000,
        help="maximum profile length times target residues per chunk; 0 retains the earlier count-only chunks",
    )
    p.add_argument(
        "--full-hmm-alignments",
        action="store_true",
        help="diagnostic: also calculate unused optimal-accuracy alignments",
    )
    p.add_argument(
        "--strict-hmm", action="store_true", help="preserve subnormal values in HMM arithmetic"
    )
    args = p.parse_args()
    if args.hmm_work_limit < 0:
        p.error("HMM work limit must not be negative")

    def extract():
        return run(
            args.assembly,
            args.output,
            args.threads,
            args.seeds,
            not args.consensus_only,
            not args.serial_hmm,
            not args.fresh_hmm,
            args.hmm_work_limit,
            args.full_hmm_alignments,
            args.strict_hmm,
            args.load_file,
        )

    if args.cache_dir is None:
        extract()
    else:
        from marker_cache import cached_extraction

        if (
            args.seeds
            or args.consensus_only
            or args.serial_hmm
            or args.fresh_hmm
            or args.full_hmm_alignments
            or args.hmm_work_limit != p.get_default("hmm_work_limit")
        ):
            p.error("diagnostic extraction modes require a fresh marker run")
        cached_extraction(args.cache_dir, args.assembly, args.output, args.strict_hmm, extract)
