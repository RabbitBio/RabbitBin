"""Marker-scored candidate-bin selection, without reference genome labels."""

import heapq

import numpy as np
from data import MIN_BIN_BP
from scipy.sparse import csr_matrix


def quality(counts):
    scores = []
    for begin, end in ((0, 55), (16, 120)):
        c = counts[begin:end]
        unique = np.count_nonzero(c > 0)
        recall = unique / (end - begin)
        duplicate = np.maximum(c - 1, 0).sum()
        contamination = duplicate / max(unique, 1)
        score = (
            recall
            - 0.5 * np.count_nonzero(c > 1) / max(unique, 1)
            - 0.5 * duplicate / (end - begin)
        )
        scores.append((score, recall, contamination))
    return max(scores)


def select_bins(data, partitions):
    """Slow Python oracle for the incremental native selector."""
    candidates = []
    provenance = []
    for method, labels in partitions.items():
        order = np.argsort(labels, kind="stable")
        boundaries = np.r_[0, np.flatnonzero(np.diff(labels[order])) + 1, len(labels)]
        for left, right in zip(boundaries[:-1], boundaries[1:]):
            ids = order[left:right]
            if labels[ids[0]] < 0 or data["lengths"][ids].sum() < MIN_BIN_BP:
                continue
            candidates.append(ids)
            provenance.append(method)
    n = len(data["names"])
    counts = np.stack(
        [data["markers"][ids].sum(axis=0, dtype=np.int32) for ids in candidates]
    ).astype(np.int32)
    sizes = np.array([data["lengths"][ids].sum() for ids in candidates], np.int64)
    owners = csr_matrix(
        (
            np.ones(sum(map(len, candidates)), np.uint8),
            (
                np.concatenate(candidates),
                np.repeat(np.arange(len(candidates)), [len(c) for c in candidates]),
            ),
        ),
        shape=(n, len(candidates)),
    )
    version = np.zeros(len(candidates), np.int64)
    assigned = np.full(n, -1, np.int32)
    queue = []
    accepted = []

    def priority(i):
        score, recall, contamination = quality(counts[i])
        # Fixed biological proxy; CAMI HQ is not used by this selector.
        high = int(recall > 0.9 and contamination < 0.05)
        return (-high, -score, -recall, -sizes[i], i, int(version[i]))

    for i in range(len(candidates)):
        heapq.heappush(queue, priority(i))
    while queue:
        *_, i, v = heapq.heappop(queue)
        if v != version[i] or sizes[i] < MIN_BIN_BP:
            continue
        score, recall, contamination = quality(counts[i])
        if recall < 0.2 or score <= 0:
            continue
        ids = candidates[i]
        ids = ids[assigned[ids] < 0]
        if not len(ids):
            continue
        label = len(accepted)
        assigned[ids] = label
        accepted.append(provenance[i])
        # Update marker counts and bp of every candidate touched by this choice.
        affected = owners[ids]
        removed_marker = affected.T @ data["markers"][ids]
        removed_bp = np.asarray(affected.T @ data["lengths"][ids]).ravel().astype(np.int64)
        changed = np.flatnonzero(removed_bp)
        counts[changed] -= removed_marker[changed]
        sizes[changed] -= removed_bp[changed]
        version[changed] += 1
        for j in changed:
            if sizes[j] >= MIN_BIN_BP:
                heapq.heappush(queue, priority(j))
    return assigned, accepted
