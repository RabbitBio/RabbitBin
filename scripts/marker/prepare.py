"""Prepare the original statistical representation from this run's inputs."""

import mmap
import struct
import time
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits


def cache_features(path):
    # Avoid two read() syscalls per contig name and never materialize the graph
    # arrays that statistical fitting does not use.
    def parse(buffer):
        offset = 0

        def pod(fmt):
            nonlocal offset
            result = struct.unpack_from("<" + fmt, buffer, offset)
            offset += struct.calcsize("<" + fmt)
            return result

        def array(dtype, count):
            nonlocal offset
            result = np.frombuffer(buffer, dtype=dtype, count=count, offset=offset)
            offset += result.nbytes
            return result

        def vector(dtype):
            return array(dtype, pod("Q")[0])

        def strings():
            nonlocal offset
            result = []
            for _ in range(pod("Q")[0]):
                length = pod("I")[0]
                result.append(buffer[offset : offset + length].decode())
                offset += length
            return result

        if buffer[:8] == b"RBMODEL1":
            offset = 8
            n, ns, dims, samples = pod("QQQQ")
            names, short = strings(), strings()
            lengths, short_lengths = vector("<u8"), vector("<u8")
            means = vector("<f4")
            rows, cols = pod("QQ")
            short_depth = array("<f4", rows * cols).reshape(rows, cols)
            if (
                dims < samples
                or rows != ns
                or cols != dims
                or means.size != n * dims
                or len(names) != n
                or len(short) != ns
            ):
                raise ValueError("invalid measurement dimensions")
            if offset != len(buffer):
                raise ValueError("trailing measurement data")
            return dict(
                names=np.array(names + short),
                lengths=np.r_[lengths, short_lengths],
                nlong=int(n),
                samples=int(samples),
                depth=np.concatenate((means.reshape(n, dims), short_depth)),
            )
        raise ValueError("invalid measurement signature")

    with Path(path).open("rb") as f:
        with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as buffer:
            return parse(buffer)


def load_composition(prefix):
    lookup = {}
    with Path(str(prefix) + ".nodes.tsv").open() as f:
        next(f)
        for i, line in enumerate(f):
            fields = line.rstrip().split("\t")
            lookup[fields[1]] = (i, int(fields[2]))
    counts = np.fromfile(str(prefix) + ".f32", dtype="<f4").reshape(len(lookup), 136)
    return lookup, counts


def composition(prefix, names, lengths, table=None):
    lookup, counts = load_composition(prefix) if table is None else table
    index = np.empty(len(names), np.int64)
    for j, (name, length) in enumerate(zip(names, lengths)):
        row, actual = lookup[name]
        if actual != length:
            raise ValueError("composition length mismatch: " + name)
        index[j] = row
    x = counts[index]
    x /= np.maximum(x.sum(axis=1, keepdims=True), 1.0)
    np.sqrt(x, out=x)
    return x


def prepare_composition(directory, threads=8, table=None, names=None, lengths=None, nlong=None):
    """Compute this run's assembly-only PCA while its BAM scan is in flight.

    A later handoff verifies every name, length and long-contig position. An
    unusual native row order/subset falls back to that handoff's exact rows.
    """
    start = time.monotonic()
    directory = Path(directory)
    table = load_composition(directory / "composition") if table is None else table
    if names is None:
        lookup = table[0]
        large = [(name, length) for name, (_, length) in lookup.items() if length >= 2500]
        small = [(name, length) for name, (_, length) in lookup.items() if length < 2500]
        nlong = len(large)
        names = np.array([name for name, _ in large + small])
        lengths = np.array([length for _, length in large + small], np.uint64)
    comp = composition(directory / "composition", names, lengths, table)
    # A caller may transfer its only table reference. Release raw counts before
    # covariance allocates its float64 workspace; the normalized copy is owned.
    table = None
    composed = time.monotonic()
    n = nlong
    center = comp[:n].mean(axis=0)
    pca_started = time.monotonic()
    pca_detail = {}
    with threadpool_limits(limits=threads):
        pca_detail["enter"] = time.monotonic() - pca_started
        pca_started = time.monotonic()
        covariance = np.cov(comp[:n].T)
        pca_detail["covariance"] = time.monotonic() - pca_started
        pca_started = time.monotonic()
        values, vectors = eigh(covariance)
        pca_detail["eigh"] = time.monotonic() - pca_started
        pca_started = time.monotonic()
        projection = vectors[:, -32:].astype(np.float32)
        comp -= center
        comp = comp @ projection
        pca_detail["projection"] = time.monotonic() - pca_started
        pca_started = time.monotonic()
    pca_detail["exit"] = time.monotonic() - pca_started
    projected = time.monotonic()
    return dict(
        names=names, lengths=lengths, nlong=n, comp=comp, center=center, projection=projection
    ), dict(
        wall_s=projected - start,
        composition_s=composed - start,
        pca_s=pca_detail,
        projection_s=projected - composed,
    )


def prepare(directory, threads=8, composition_tables=None, preprojected=None):
    start = time.monotonic()
    directory = Path(directory)
    stages = {}
    composition_tables = composition_tables or {}
    cache = cache_features(directory / "measurements.bin")
    stages["cache"] = time.monotonic() - start
    names, lengths, n = cache["names"], cache["lengths"], cache["nlong"]
    matched = (
        preprojected is not None
        and n == preprojected["nlong"]
        and np.array_equal(names, preprojected["names"])
        and np.array_equal(lengths, preprojected["lengths"])
    )
    if not matched:
        preprojected, detail = prepare_composition(
            directory, threads, composition_tables.get("whole"), names, lengths, n
        )
        stages["composition"] = detail["composition_s"]
        stages["pca"] = detail["projection_s"]
        pca_detail = detail["pca_s"]
    else:
        stages["composition"] = 0.0
        stages["pca"] = 0.0
        pca_detail = {}
    comp, center, projection = (preprojected[key] for key in ("comp", "center", "projection"))
    projected = time.monotonic()
    coverage = cache["depth"][:, : cache["samples"]]
    scale = np.maximum(coverage[:n].mean(axis=0), 0.01)
    x = np.concatenate((comp, np.log1p(coverage / scale)), axis=1).astype(np.float32)
    prefix = directory / "composition.halves"
    lookup = {name: i for i, name in enumerate(names[:n])}
    rows = []
    with Path(str(prefix) + ".depth.nodes.tsv").open() as f:
        columns = next(f).rstrip().split("\t")
        for line in f:
            rows.append(dict(zip(columns, line.rstrip().split("\t"))))
    keep = []
    parents = []
    fragment_names = []
    fragment_lengths = []
    for i, row in enumerate(rows):
        if row["contig"] not in lookup:
            continue
        parent = lookup[row["contig"]]
        if int(row["length_bp"]) != lengths[parent]:
            raise ValueError("fragment parent length mismatch")
        keep.append(i)
        parents.append(parent)
        for half in range(2):
            fragment_names.append(row["contig"] + "/fragment" + str(half))
            fragment_lengths.append(int(row["right_bp" if half else "left_bp"]))
    if not keep:
        raise ValueError("marker ensemble requires at least one matched contig >= 5000 bp")
    depth = np.memmap(
        str(prefix) + ".depth.f32",
        dtype="<f4",
        mode="r",
        shape=(len(rows), 2, cache["depth"].shape[1]),
    )
    frag_cov = np.log1p(
        np.array(depth[keep, :, : cache["samples"]]).reshape(-1, cache["samples"]) / scale
    )
    with threadpool_limits(limits=threads):
        frag_comp = composition(
            prefix, fragment_names, fragment_lengths, composition_tables.get("halves")
        )
        frag_comp -= center
        frag_comp = frag_comp @ projection
    fragments = (
        np.concatenate((frag_comp, frag_cov), axis=1).reshape(-1, 2, x.shape[1]).astype(np.float32)
    )
    fragment_done = time.monotonic()
    stages["fragments"] = fragment_done - projected
    fragment_lengths = np.array(fragment_lengths).reshape(-1, 2)
    delta2 = np.square(fragments[:, 0] - fragments[:, 1])
    scaled = delta2 / (2500 * np.sum(1 / fragment_lengths, axis=1)[:, None])
    noise = np.mean(np.minimum(scaled, np.quantile(scaled, 0.95, axis=0)), axis=0)
    noise = np.maximum(noise, np.var(x[:n], axis=0) * 1e-4).astype(np.float32)
    noise[noise == 0] = 1e-8
    data = dict(
        names=names,
        lengths=lengths,
        nlong=n,
        samples=cache["samples"],
        x=x,
        noise=noise,
        fragments=fragments,
        fragment_lengths=fragment_lengths,
        parents=np.array(parents, np.int32),
    )
    stages["noise"] = time.monotonic() - fragment_done
    return data, dict(
        wall_s=time.monotonic() - start,
        stages_s=stages,
        pca_s=pca_detail,
        composition_prepared_during_scan=matched,
        noise_parents=len(parents),
        min_half_bp=int(fragment_lengths.min()),
        dimensions=x.shape[1],
    )


def load_markers(path, data):
    # Only contigs with hits need a dictionary entry. Allocate the dense
    # matrix once, in native row order, for the merge and selection kernels.
    hits = {}
    with Path(path).open() as f:
        for line in f:
            fields = line.rstrip().split("\t")
            hits.setdefault(fields[0], []).extend(map(int, fields[1:]))
    marker = np.zeros((len(data["names"]), 120), np.uint8)
    for i, name in enumerate(data["names"]):
        for group in hits.get(name, ()):
            marker[i, group] = 1
    data["markers"] = marker
