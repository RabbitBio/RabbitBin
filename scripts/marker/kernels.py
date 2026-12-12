"""Bounded-memory kernels for the unchanged Gaussian model."""

import ctypes
import os
import threading
import time
from pathlib import Path

import numpy as np
from data import MIN_BIN_BP

thread_settings = threading.local()

LIB = ctypes.CDLL(str(Path(__file__).resolve().parent / "bin/kernels.so"))
F32 = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
F64 = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
I32 = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
U64 = np.ctypeslib.ndpointer(dtype=np.uint64, flags="C_CONTIGUOUS")
LIB.rb_score.argtypes = [
    ctypes.c_int64,
    ctypes.c_int,
    ctypes.c_int,
    F32,
    U64,
    I32,
    F32,
    F32,
    F32,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.c_int,
    F32,
]
LIB.rb_score.restype = None
LIB.rb_hard_moments.argtypes = [
    ctypes.c_int64,
    ctypes.c_int,
    ctypes.c_int,
    F32,
    I32,
    F64,
    ctypes.c_int,
    F64,
    F64,
    F64,
]
LIB.rb_hard_moments.restype = None
LIB.rb_soft_moments.argtypes = [
    ctypes.c_int64,
    ctypes.c_int,
    ctypes.c_int,
    F32,
    I32,
    I32,
    F32,
    F32,
    F64,
    ctypes.c_int,
    F32,
    F32,
    F32,
    F64,
    F32,
]
LIB.rb_soft_moments.restype = None
LIB.rb_combine_candidates.argtypes = [
    ctypes.c_int64,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.c_int,
    I32,
    I32,
    I32,
    I32,
    ctypes.c_int,
    I32,
]
LIB.rb_combine_candidates.restype = None
U8 = np.ctypeslib.ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS")
LIB.rb_select.argtypes = [ctypes.c_int, ctypes.c_int, I32, U64, U8, ctypes.c_int64, I32, I32, I32]
LIB.rb_select.restype = ctypes.c_int


def hard_moments(x, labels, weights):
    k = int(labels.max(initial=-1)) + 1
    mass = np.zeros(k, np.float64)
    sums = np.zeros((k, x.shape[1]), np.float64)
    squares = np.zeros_like(sums)
    LIB.rb_hard_moments(
        len(x),
        x.shape[1],
        k,
        np.ascontiguousarray(x, np.float32),
        np.ascontiguousarray(labels, np.int32),
        np.ascontiguousarray(weights, np.float64),
        getattr(thread_settings, "threads", int(os.environ.get("RB_MODEL_THREADS", "8"))),
        mass,
        sums,
        squares,
    )
    return mass, sums, squares


def soft_moments(x, lengths, r):
    if r.shape[0] >= 2**31 or r.nnz >= 2**31:
        raise ValueError("sparse model exceeds the 32-bit row/index kernel range")
    k = r.shape[1]
    mass = np.zeros(k, np.float32)
    occupancy = np.zeros(k, np.float32)
    sums = np.zeros((k, x.shape[1]), np.float32)
    squares = np.zeros_like(sums)
    measured = np.zeros(k, np.float64)
    weight = np.minimum(lengths / 2500, 20).astype(np.float32)
    measurement = 2500 / lengths
    LIB.rb_soft_moments(
        len(x),
        x.shape[1],
        k,
        np.ascontiguousarray(x, np.float32),
        np.ascontiguousarray(r.indptr, np.int32),
        np.ascontiguousarray(r.indices, np.int32),
        np.ascontiguousarray(r.data, np.float32),
        weight,
        measurement,
        getattr(thread_settings, "threads", int(os.environ.get("RB_MODEL_THREADS", "8"))),
        mass,
        sums,
        squares,
        measured,
        occupancy,
    )
    return mass, sums, squares, measured, occupancy


def combine_candidates(active, labels, first, second=None):
    if second is None:
        second = np.empty((len(labels), 0), np.int32)
    result = np.empty((len(labels), 1 + first.shape[1] + second.shape[1]), np.int32)
    LIB.rb_combine_candidates(
        len(labels),
        first.shape[1],
        second.shape[1],
        len(active),
        np.ascontiguousarray(active, np.int32),
        np.ascontiguousarray(labels, np.int32),
        np.ascontiguousarray(first, np.int32),
        np.ascontiguousarray(second, np.int32),
        getattr(thread_settings, "threads", int(os.environ.get("RB_MODEL_THREADS", "8"))),
        result,
    )
    return result


def score_candidates(
    x,
    lengths,
    c,
    mean,
    intrinsic,
    noise,
    occupancy=None,
    balanced=False,
    length_noise=True,
    marker_counts=None,
    markers=None,
    labels=None,
    prior=False,
    student_df=None,
):
    if marker_counts is not None or prior or student_df is not None:
        raise ValueError("fused Gaussian kernel does not implement these optional models")
    if balanced and x.shape[1] <= 32:
        raise ValueError("balanced score needs coverage dimensions")
    result = np.empty(c.shape, dtype=np.float32)
    LIB.rb_score(
        len(x),
        x.shape[1],
        c.shape[1],
        np.ascontiguousarray(x, np.float32),
        np.ascontiguousarray(lengths, np.uint64),
        np.ascontiguousarray(c, np.int32),
        np.ascontiguousarray(mean, np.float32),
        np.ascontiguousarray(intrinsic, np.float32),
        np.ascontiguousarray(noise, np.float32),
        balanced,
        length_noise,
        getattr(thread_settings, "threads", int(os.environ.get("RB_MODEL_THREADS", "8"))),
        result,
    )
    return result


def select_bins(data, partitions):
    start = time.monotonic()
    names = list(partitions)
    labels = np.ascontiguousarray([partitions[name] for name in names], dtype=np.int32)
    n = len(data["lengths"])
    if labels.shape != (len(names), n) or labels.max(initial=-1) >= n:
        raise ValueError("invalid candidate partition dimensions or IDs")
    marker = data["markers"]
    if marker.shape != (n, 120):
        raise ValueError("expected 120 marker counts per contig")
    if np.any(marker < 0) or np.any(marker > 255):
        raise ValueError("marker counts exceed kernel range")
    assigned = np.empty(n, np.int32)
    provenance = np.empty(n, np.int32)
    count = np.zeros(1, np.int32)
    accepted = LIB.rb_select(
        n,
        len(names),
        labels,
        np.ascontiguousarray(data["lengths"], np.uint64),
        np.ascontiguousarray(marker, np.uint8),
        MIN_BIN_BP,
        assigned,
        provenance,
        count,
    )
    if accepted < 0:
        raise RuntimeError("candidate selection failed")
    return assigned, {
        "wall_s": time.monotonic() - start,
        "candidate_bins": int(count[0]),
        "accepted_bins": accepted,
        "accepted_sources": [names[p] for p in provenance[:accepted]],
    }
