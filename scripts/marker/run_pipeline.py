#!/usr/bin/env python3
"""Marker-guided ensemble for an uncompressed assembly FASTA and sorted BAM files.

The diagnostic runner recomputes all stages by default. The bin command
can reuse a verified marker table, never candidate partitions or final labels.
"""

import argparse
import concurrent.futures
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import tempfile
import threading
import time
from contextlib import suppress
from pathlib import Path

from markers import check_reference

HERE = Path(__file__).resolve().parent
RABBITBIN = HERE.parents[1] / "build/src/rabbitbin"
FRAGMENT_MIN = 2500
POOL = [
    "baseline",
    "recruit_calibrated",
    "mixture_preserve",
    "merge_marker",
    "native_edge80",
    "native_edge90",
    "native_power2",
    "native_split50",
    "native_edge80_calibrated",
    "native_edge90_calibrated",
]


def run(args):
    start = time.monotonic()
    directory = args.output.resolve()
    check_reference()
    directory.mkdir(parents=True, exist_ok=False)
    candidates = directory / "candidates"
    candidates.mkdir()
    feature_threads = max(1, args.threads // 16)
    marker_threads = max(1, args.threads * 3 // 8)
    initial_load = marker_threads
    if args.marker_cache_dir:
        from marker_cache import cache_path

        if cache_path(args.marker_cache_dir, args.assembly, args.strict_hmm).is_file():
            # The cache worker verifies the complete assembly digest on one
            # core. A miss publishes its actual load through the usual channel.
            initial_load = 1
    bam_threads = max(1, args.threads - initial_load - feature_threads)
    model_threads = min(16, args.threads)
    calibration_threads = max(1, model_threads // 2)
    graph_threads = args.threads
    native_threads = min(16, graph_threads)
    marker_load = directory / "marker-load.txt"
    features_done = threading.Event()
    native_budget = directory / "native-thread-budget.txt"
    native_budget.write_text(str(bam_threads) + "\n")
    environment = dict(
        os.environ,
        OPENBLAS_NUM_THREADS=str(model_threads),
        OMP_NUM_THREADS=str(model_threads),
        MKL_NUM_THREADS=str(model_threads),
        RB_MODEL_THREADS=str(model_threads),
        OMP_WAIT_POLICY="PASSIVE",
        GOMP_SPINCOUNT="0",
    )
    os.environ.update(
        {
            k: environment[k]
            for k in (
                "OPENBLAS_NUM_THREADS",
                "OMP_NUM_THREADS",
                "MKL_NUM_THREADS",
                "RB_MODEL_THREADS",
                "OMP_WAIT_POLICY",
                "GOMP_SPINCOUNT",
            )
        }
    )
    from data import MIN_BIN_BP, write_labels

    commands = []
    timings = {}
    jobs = []
    budget_errors = []
    budget_worker = None

    def spawn(command, name, extra_env=None):
        command = list(map(str, command))
        commands.append(dict(stage=name, argv=command, environment_overrides=extra_env or {}))
        log = (directory / (name + ".log")).open("w")
        t = time.monotonic()
        timed = [
            "/usr/bin/time",
            "-f",
            "wall_s=%e user_s=%U system_s=%S peak_kb=%M",
            "-o",
            str(directory / (name + ".time")),
            *command,
        ]
        proc = subprocess.Popen(
            timed,
            stdin=subprocess.PIPE if name == "baseline" and args.bin_prefix else None,
            stdout=log,
            stderr=subprocess.STDOUT,
            start_new_session=True,
            env=environment if extra_env is None else dict(environment, **extra_env),
        )
        job = proc, log, t, name
        jobs.append(job)
        return job

    def finish(job):
        proc, log, t, name = job
        status = proc.wait()
        log.close()
        if status:
            path = directory / (name + ".log")
            if args.bin_prefix:
                with path.open("rb") as f:
                    f.seek(max(0, path.stat().st_size - 1600))
                    print(f.read().decode(errors="replace"), file=sys.stderr)
                raise RuntimeError(f"{name} exited {status}")
            raise RuntimeError(f"{name} exited {status}: see {path}")
        timings[name] = float(
            dict(
                field.split("=")
                for field in (directory / (name + ".time")).read_text().strip().split()
                if "=" in field
            )["wall_s"]
        )

    try:
        features = spawn(
            [
                HERE / "bin/features",
                args.assembly,
                directory / "composition",
                1000,
                FRAGMENT_MIN,
                feature_threads,
            ],
            "composition",
        )
        markers = spawn(
            [
                sys.executable,
                HERE / "seed_markers.py",
                "--assembly",
                args.assembly,
                "--output",
                directory / "markers.tsv",
                "--threads",
                marker_threads,
                "--load-file",
                marker_load,
                *(["--cache-dir", args.marker_cache_dir] if args.marker_cache_dir else []),
                *(["--strict-hmm"] if args.strict_hmm else []),
            ],
            "markers",
            dict(
                MALLOC_ARENA_MAX="2",
                MALLOC_MMAP_THRESHOLD_="131072",
                MALLOC_TRIM_THRESHOLD_="131072",
                OPENBLAS_NUM_THREADS="1",
                MKL_NUM_THREADS="1",
                OMP_NUM_THREADS="1",
            ),
        )
        base = spawn(
            [
                args.rabbitbin,
                "bin",
                "--no-marker",
                "--assembly",
                args.assembly,
                "--bam-list",
                args.bam_list,
                "--output",
                args.bin_prefix or directory / "baseline",
                "--threads",
                args.threads,
                "--phase-thread-budget-file",
                native_budget,
                "--seed",
                args.seed,
                "--min-bin-size",
                MIN_BIN_BP,
                *args.bin_options,
                "--sketch-m",
                args.sketch_m,
                "--max-edges",
                args.max_edges,
                "--dual-depth",
                args.dual_depth,
                "--min-contig-length",
                args.min_contig_length,
                "--export-candidates",
                candidates,
                "--export-model-features",
                directory / "measurements.bin",
                "--export-fragment-depth",
                directory / "composition.halves",
                "--fragment-min-length",
                FRAGMENT_MIN,
            ],
            "baseline",
            dict(
                RB_DEPTH_PROF="1",
                RABBIT_DEPTH_SHARD_MULT="24",
                **({"RABBITBIN_MARKER_PIPE": "1"} if args.bin_prefix else {}),
            ),
        )

        def share_threads():
            previous = bam_threads
            try:
                while True:
                    finished = markers[0].poll() is not None
                    load = initial_load
                    if finished:
                        load = 0
                    elif marker_load.exists():
                        load = int(marker_load.read_text())
                    preparing = not features_done.is_set()
                    count = max(1, graph_threads - load - (feature_threads if preparing else 0))
                    if count != previous:
                        temporary = native_budget.with_suffix(".tmp")
                        temporary.write_text(str(count) + "\n")
                        temporary.replace(native_budget)
                        previous = count
                    if finished and not preparing:
                        break
                    time.sleep(0.1)
            except Exception as error:
                budget_errors.append(error)

        budget_worker = threading.Thread(target=share_threads, daemon=True)
        budget_worker.start()
        # Only this statistical process changes its own memory policy. Native
        # and HMM children have already started and retain their normal policy.
        # Avoid direct huge-page compaction on short-lived NumPy temporaries;
        # no system-wide kernel setting is modified.
        os.environ["NUMPY_MADVISE_HUGEPAGE"] = "0"
        memory_policy = dict(numpy_madvise_hugepage=False, transparent_hugepages_disabled=False)
        # Importing the statistical stack overlaps independent input extraction.
        import faiss
        import fast_models
        import models
        import numpy as np
        from kernels import select_bins, thread_settings
        from prepare import load_composition, load_markers, prepare, prepare_composition
        from threadpoolctl import threadpool_limits

        faiss.omp_set_num_threads(model_threads)
        faiss.cvar.distance_compute_blas_threshold = 2147483647
        finish(features)
        preload_start = time.monotonic()
        composition_tables = {
            "whole": load_composition(directory / "composition"),
            "halves": load_composition(directory / "composition.halves"),
        }
        timings["preload_composition"] = time.monotonic() - preload_start
        preprojected, composition_detail = prepare_composition(
            directory, min(feature_threads, model_threads), composition_tables.pop("whole")
        )
        # The projected arrays carry all ordinary-path composition information.
        # An identity mismatch reloads this invocation's own count file inside
        # prepare(); retaining a second whole-assembly matrix is unnecessary.
        timings["prepare_composition"] = composition_detail["wall_s"]
        features_done.set()
        # Only this invocation can create the completion token in its new directory.
        while not (directory / "measurements.bin").exists():
            if base[0].poll() is not None:
                finish(base)
                raise RuntimeError("native feature export did not complete")
            time.sleep(0.02)
        data, prepare_detail = prepare(
            directory, min(8, model_threads), composition_tables, preprojected
        )
        prepare_detail["early_composition"] = composition_detail
        del composition_tables, preprojected
        timings["prepare"] = prepare_detail["wall_s"]

        def consume_markers():
            if "load_markers" in timings:
                return
            start_wait = time.monotonic()
            pending = markers[0].poll() is None
            finish(markers)
            ready = time.monotonic()
            timings["wait_for_markers"] = ready - start_wait if pending else 0.0
            load_markers(directory / "markers.tsv", data)
            timings["load_markers"] = time.monotonic() - ready

        def read_partition(name):
            labels = np.fromfile(candidates / (name + ".labels.i32"), dtype="<i4")
            if len(labels) != len(data["names"]):
                raise ValueError("candidate dimensions do not match measurements")
            return labels

        def wait_partition(name):
            path = candidates / (name + ".labels.i32")
            while not path.exists():
                # Use idle time before the split and calibration partitions
                # arrive. Only the caller of wait_partition writes the table.
                if "load_markers" not in timings and markers[0].poll() is not None:
                    consume_markers()
                if base[0].poll() is not None:
                    finish(base)
                    if not path.exists():
                        raise RuntimeError("missing candidate " + name)
                    break
                time.sleep(0.01)
            return read_partition(name)

        # The split labels are atomically published before the other
        # native candidates finish. They are sufficient to start EM.
        data["split"] = wait_partition("split")
        partitions = {}
        details = {}
        with threadpool_limits(limits=1, user_api="blas"):
            # FAISS and its OpenMP BLAS may share the runtime ICV. Apply the
            # query thread budget after BLAS limits, otherwise search can become serial.
            faiss.omp_set_num_threads(model_threads)
            faiss_threads = faiss.omp_get_max_threads()
            configs = {
                "mixture_preserve": dict(
                    iterations=6, balanced=True, preserve=True, reject=True, extra_recruit=True
                ),
                "native_edge80_calibrated": dict(
                    initial="native_edge80_core",
                    recruit_only=True,
                    iterations=1,
                    balanced=True,
                    reject=True,
                ),
                "native_edge90_calibrated": dict(
                    initial="native_edge90_core",
                    recruit_only=True,
                    iterations=1,
                    balanced=True,
                    reject=True,
                ),
            }

            def save_partition(name, labels):
                # Equivalent to write_labels + read_labels: filter output-sized
                # bins, then number bins in first-appearance order. No TSV round trip.
                valid = labels >= 0
                sizes = np.bincount(labels[valid], weights=data["lengths"][valid])
                labels = labels.copy()
                labels[np.flatnonzero(valid)[sizes[labels[valid]] < MIN_BIN_BP]] = -1
                valid = labels >= 0
                values, first = np.unique(labels[valid], return_index=True)
                order = values[np.argsort(first)]
                mapping = np.full(int(labels.max(initial=-1)) + 1, -1, np.int32)
                mapping[order] = np.arange(len(order))
                labels[valid] = mapping[labels[valid]]
                partitions[name] = labels.astype(np.int32)

            def calibrated_cores():
                faiss.omp_set_num_threads(calibration_threads)
                thread_settings.threads = calibration_threads
                results = []
                for name in ("native_edge80_calibrated", "native_edge90_calibrated"):
                    config = configs[name]
                    local = dict(data)
                    local[config["initial"]] = wait_partition(config["initial"])
                    labels, detail = fast_models.fit_sparse(local, config)
                    results.append((name, labels, detail))
                # The merge is the first consumer that must wait for markers.
                # The other fitting task uses only the non-marker features.
                consume_markers()
                labels, detail = models.merge_bins(
                    data, dict(merge_distance=1.0, floor=20000, markers=True)
                )
                results.append(("merge_marker", labels, detail))
                return results

            def available_model_threads():
                # split is already published: the native graph has completed,
                # and all remaining native stages use at most native_threads.
                reserved = calibration_threads
                if base[0].poll() is None:
                    reserved += native_threads
                if markers[0].poll() is None:
                    reserved += marker_threads
                count = min(32, args.threads, max(model_threads, args.threads - reserved))
                faiss.omp_set_num_threads(count)
                thread_settings.threads = count
                return count

            with concurrent.futures.ThreadPoolExecutor(max_workers=1) as executor:
                calibration = executor.submit(calibrated_cores)
                labels, detail = fast_models.fit_sparse(
                    data, configs["mixture_preserve"], available_model_threads
                )
                save_partition("recruit_calibrated", detail.pop("_extra_recruit"))
                details["mixture_preserve"] = detail
                timings["mixture_preserve"] = detail["wall_s"]
                save_partition("mixture_preserve", labels)
                for name, labels, detail in calibration.result():
                    details[name] = detail
                    timings[name] = detail["wall_s"]
                    save_partition(name, labels)
            if args.bin_prefix:
                # Native output waits for one final label per measurement row.
                partitions["baseline"] = wait_partition("baseline")
            else:
                finish(base)
                partitions["baseline"] = read_partition("baseline")
            for name in ("native_edge80", "native_edge90", "native_power2", "native_split50"):
                save_partition(name, read_partition(name))
            budget_worker.join()
            if budget_errors:
                raise RuntimeError("thread budget handoff failed") from budget_errors[0]
            final, detail = select_bins(data, {name: partitions[name] for name in POOL})
            details["selection"] = detail
            timings["selection"] = detail["wall_s"]
            if args.bin_prefix:
                with base[0].stdin as pipe:
                    pipe.write(np.ascontiguousarray(final, dtype=np.int32).tobytes())
                finish(base)
                membership = Path(str(args.bin_prefix) + ".members.tsv")
            else:
                membership = directory / "final.members.tsv"
                write_labels(membership, data["names"], data["lengths"], final)
        marker_detail = json.loads((directory / "markers.tsv.json").read_text())
        marker_detail.pop("profile_timings", None)
        source_paths = [
            args.rabbitbin,
            HERE / "bin/features",
            HERE / "bin/marker_seed",
            HERE / "bin/kernels.so",
            HERE / "bin/hmm/manifest.json",
            HERE / "bin/hmm/liblibhmmer.so",
            HERE / "bin/hmm/liblibeasel.so",
        ]
        source_paths.extend(
            sorted(
                path
                for path in HERE.iterdir()
                if path.suffix in {".py", ".cpp", ".h", ".sh", ".patch", ".txt"}
                and not path.name.startswith("test_")
            )
        )
        provenance = {
            str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in source_paths
        }
        native_phase_threads = {
            phase: int(count)
            for phase, count in re.findall(
                r"Phase thread budget: (\w+) = (\d+)", (directory / "baseline.log").read_text()
            )
        }
        report = dict(
            source_sha256=provenance,
            parameters=dict(
                min_contig=2500,
                min_small_contig=1000,
                min_half=FRAGMENT_MIN,
                min_bin=MIN_BIN_BP,
                sketch_m=args.sketch_m,
                max_edges=args.max_edges,
                dual_mapq=args.dual_depth,
                seed=args.seed,
            ),
            output_mode="native bin output" if args.bin_prefix else "membership table",
            total_wall_s=time.monotonic() - start,
            stages_s=timings,
            details=details,
            marker_extraction=marker_detail,
            representation=prepare_detail,
            runtime_environment={
                key: environment[key]
                for key in (
                    "OPENBLAS_NUM_THREADS",
                    "OMP_NUM_THREADS",
                    "MKL_NUM_THREADS",
                    "RB_MODEL_THREADS",
                    "OMP_WAIT_POLICY",
                    "GOMP_SPINCOUNT",
                )
            },
            model_memory_policy=memory_policy,
            calibration_threads=calibration_threads,
            faiss_threads=faiss_threads,
            thread_budget=args.threads,
            bam_threads=bam_threads,
            marker_threads=marker_threads,
            feature_threads=feature_threads,
            model_threads=model_threads,
            native_threads=native_threads,
            graph_threads_max=graph_threads,
            native_phase_threads=native_phase_threads,
            pool=POOL,
            commands=commands,
            end_to_end=True,
            gold_used=False,
            input_contract="assembly, sorted BAMs and fixed public HMM profiles",
            timing_contract="pipeline start through membership output, including marker extraction or verification and candidate generation",
            intermediate_reuse=marker_detail.get("cache_hit", False),
            assembly=str(args.assembly),
            bam_list=str(args.bam_list),
            membership_sha256=hashlib.sha256(membership.read_bytes()).hexdigest(),
        )
        (directory / "run.json").write_text(json.dumps(report, indent=2) + "\n")
        if args.bin_prefix:
            status = "hit" if report["intermediate_reuse"] else "computed"
            print(
                f"[marker] {status}  stage={timings['markers']:.2f}s  "
                f"wait={timings['wait_for_markers']:.3f}s  "
                f"load={timings['load_markers']:.3f}s  "
                f"total={report['total_wall_s']:.2f}s",
                file=sys.stderr,
            )
            print(Path(str(args.bin_prefix) + ".bins.tsv"))
        print(f"Selected {details['selection']['accepted_bins']} bins >= {MIN_BIN_BP} bp")
        print(membership)
    finally:
        features_done.set()
        for job in jobs:
            if job[0].poll() is None:
                with suppress(ProcessLookupError):
                    os.killpg(job[0].pid, signal.SIGTERM)
                job[0].wait()
            if not job[1].closed:
                job[1].close()
        if budget_worker is not None:
            budget_worker.join()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--bam-list", type=Path)
    inputs.add_argument("--input-bam", action="append", help=argparse.SUPPRESS)
    parser.add_argument("--marker-cache-dir", type=Path)
    parser.add_argument("--no-marker-cache", action="store_true")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--sketch-m", type=int, default=500)
    parser.add_argument("--max-edges", type=int, default=200)
    parser.add_argument("--dual-depth", type=int, default=5)
    parser.add_argument("--min-contig-length", type=int, default=1000)
    parser.add_argument(
        "--bin-options", nargs=argparse.REMAINDER, default=[], help=argparse.SUPPRESS
    )
    destinations = parser.add_mutually_exclusive_group(required=True)
    destinations.add_argument("--bin-prefix", type=Path, help=argparse.SUPPRESS)
    destinations.add_argument(
        "--output",
        type=Path,
        help="new directory for final.members.tsv and intermediate results",
    )
    parser.add_argument(
        "--rabbitbin",
        default=RABBITBIN,
        type=Path,
        help="path to the native executable (default: build/src/rabbitbin)",
    )
    parser.add_argument("--threads", default=min(64, os.cpu_count() or 1), type=int)
    parser.add_argument(
        "--strict-hmm", action="store_true", help="retain subnormal numbers during HMM scoring"
    )
    args = parser.parse_args()
    if args.output and args.output.exists():
        parser.error("output directory already exists")
    args.threads = min(args.threads, os.cpu_count() or args.threads)
    if args.threads < 4:
        parser.error("at least four threads required by this pipeline")
    args.assembly = args.assembly.resolve()
    if args.bam_list:
        args.bam_list = args.bam_list.resolve()
        if not args.bam_list.is_file():
            parser.error(f"missing file: {args.bam_list}")
    if args.no_marker_cache and args.marker_cache_dir:
        parser.error("incompatible cache options")
    if args.bin_prefix and not args.no_marker_cache and not args.marker_cache_dir:
        from marker_cache import default_directory

        args.marker_cache_dir = default_directory()
    args.rabbitbin = args.rabbitbin.resolve()
    for source in (
        args.assembly,
        args.rabbitbin,
        HERE / "bin/features",
        HERE / "bin/marker_seed",
        HERE / "bin/kernels.so",
        HERE / "bin/hmm/manifest.json",
    ):
        if not source.is_file():
            parser.error(f"missing file: {source}")
    with args.assembly.open("rb") as assembly:
        if assembly.read(2) == b"\x1f\x8b":
            parser.error("marker ensemble requires an uncompressed FASTA file")
    if args.bin_prefix:
        args.bin_prefix = args.bin_prefix.absolute()
        args.bin_prefix.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".rabbitbin-", dir=args.bin_prefix.parent) as temp:
            args.output = Path(temp) / "run"
            if args.input_bam:
                if any("\n" in name or "\r" in name for name in args.input_bam):
                    parser.error("BAM paths cannot contain line separators")
                args.bam_list = Path(temp) / "bam.list"
                args.bam_list.write_text("\n".join(args.input_bam) + "\n")
            run(args)
    else:
        if args.input_bam or args.bin_options:
            parser.error("supply --bam-list to the standalone runner")
        run(args)
