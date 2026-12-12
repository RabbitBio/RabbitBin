"""Same sparse model: share the first E-step and skip frozen/unused work."""

import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from data import MIN_BIN_BP
from kernels import (
    combine_candidates,
    hard_moments,
    score_candidates,
    soft_moments,
    thread_settings,
)
from models import calibrate_rejection as reference_calibrate
from models import compact, density_terms, hard_responsibilities, nearest
from scipy.sparse import csr_matrix
from scipy.special import logsumexp


def candidates(x, mean, labels, kind="hybrid", k=12, occupancy=None):
    active = np.flatnonzero(occupancy > 0.01) if occupancy is not None else np.arange(len(mean))
    if not len(active):
        raise ValueError("all mixture components became empty")
    centers = mean[active]
    scale = np.maximum(np.std(centers, axis=0), 1e-4)
    if kind == "joint":
        return combine_candidates(active, labels, nearest(x / scale, centers / scale, k))
    first = nearest(x[:, :32] / scale[:32], centers[:, :32] / scale[:32], k // 2)
    second = nearest(x[:, 32:] / scale[32:], centers[:, 32:] / scale[32:], k // 2)
    return combine_candidates(active, labels, first, second)


def fit_parameters(x, lengths, r, noise, minimum_intrinsic=0.02):
    mass, sums, squares, measured, occupancy = soft_moments(x, lengths, r)
    denominator = np.maximum(mass, 1e-5)
    mean = sums / denominator[:, None]
    observed = np.maximum(squares / denominator[:, None] - np.square(mean), 0)
    measured /= denominator
    intrinsic = np.maximum(observed - measured[:, None] * noise, noise * minimum_intrinsic)
    intrinsic = (intrinsic * mass[:, None] + 2 * noise) / (mass[:, None] + 2)
    return mean.astype(np.float32), intrinsic.astype(np.float32), mass, occupancy


def calibrate_rejection(data, labels, mean, variance, config, noise):
    # Keep optional research variants on the reference implementation. The
    # uniform pipeline uses the same Gaussian/balanced parent-held-out scores.
    if any(config.get(key) for key in ("matched_loo_variance", "student_df", "conditional_reject")):
        return reference_calibrate(data, labels, mean, variance, config, noise)
    parents = data["parents"]
    take = np.flatnonzero(labels[parents] >= 0)
    parents = parents[take]
    labs = labels[parents]
    weight = np.minimum(data["lengths"] / 2500, 20)
    mass, sums, squares = hard_moments(data["x"], labels, weight)
    remaining = mass[labs] - weight[parents]
    good = remaining > 2
    if not np.any(good):
        return -np.inf, {"calibration_parents": 0}
    take, parents, labs, remaining = (a[good] for a in (take, parents, labs, remaining))
    if len(parents) > 20000:
        keep = np.random.default_rng(42).choice(len(parents), 20000, replace=False)
        take, parents, labs, remaining = (a[keep] for a in (take, parents, labs, remaining))
    # Select fragments once, after the same filtering and deterministic sample.
    fragments = data["fragments"][take]
    flengths = data["fragment_lengths"][take]
    x = data["x"][parents]
    loo_mean = (sums[labs] - x * weight[parents, None]) / remaining[:, None]
    loo_variance = np.maximum(
        (squares[labs] - np.square(x) * weight[parents, None]) / remaining[:, None] - loo_mean**2,
        noise * 0.05,
    )
    own_scores = []
    for half in range(2):
        v = loo_variance + noise * 2500 / flengths[:, half, None]
        per_dim = density_terms(fragments[:, half] - loo_mean, v)
        if config.get("balanced", False):
            scores = 16 * (per_dim[:, :32].mean(axis=1) + per_dim[:, 32:].mean(axis=1))
        else:
            scores = per_dim.sum(axis=1)
        own_scores.append(scores)
    cutoff = float(np.quantile(np.concatenate(own_scores), 0.01))
    return cutoff, {"calibration_parents": len(parents), "fragment_own_score_p01": cutoff}


def update_labels(scores, candidates, labels, cutoff, config):
    """Normalize independent rows in bounded blocks while retaining SciPy's rounding."""
    n = len(labels)
    new = np.empty_like(labels)
    reject = np.empty(n, bool)
    probabilities = np.empty_like(scores)

    def update(rows):
        s, c, old = scores[rows], candidates[rows], labels[rows]
        best_col = s.argmax(axis=1)
        index = (np.arange(len(s)), best_col)
        best_score = s[index]
        best = c[index]
        threshold = cutoff
        if isinstance(threshold, np.ndarray):
            threshold = cutoff[rows]
        p = probabilities[rows]
        np.subtract(s, logsumexp(s, axis=1)[:, None], out=p)
        if config.get("temperature", 1.0) != 1.0:
            p /= config["temperature"]
        np.exp(p, out=p)
        p /= p.sum(axis=1, keepdims=True)
        rejected = (best_score < threshold) | (p[index] < config.get("min_p", 0.9))
        if config.get("preserve"):
            rejected &= old < 0
            own_score = np.max(np.where(c == old[:, None], s, -np.inf), axis=1)
            stay = (old >= 0) & ((best_score - own_score) < config.get("move_margin", 5.0))
            best[stay] = old[stay]
        best[rejected] = -1
        reject[rows] = rejected
        new[rows] = best

    workers = min(6, getattr(thread_settings, "threads", 1))
    if workers < 2 or n < 32768:
        update(slice(None))
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(update, (slice(i, i + 16384) for i in range(0, n, 16384))))
    return new, reject, probabilities


def fit_sparse(data, config, thread_budget=None):
    start = time.monotonic()
    x, lengths = data["x"], data["lengths"]
    labels = data[config.get("initial", "split")].copy()
    if config.get("core_min_bp"):
        labels[lengths < config["core_min_bp"]] = -1
    labels = compact(labels, lengths, config.get("floor", MIN_BIN_BP))
    if config.get("initial") == "kmeans":
        raise ValueError("kmeans initialization must be prepared before fit_sparse")
    if not np.any(labels >= 0):
        detail = dict(history=[], wall_s=time.monotonic() - start)
        if config.get("extra_recruit"):
            detail["_extra_recruit"] = labels.copy()
        return labels, detail
    initial = labels.copy()
    noise = data["noise"].copy()
    if not config.get("noise", True):
        noise = np.maximum(np.var(x[: int(data["nlong"])], axis=0) * 0.01, 1e-8)
    r = hard_responsibilities(labels)
    history = []
    thread_history = []
    extra_recruit = None
    iterations = config.get("iterations", 6)
    frozen = labels >= 0 if config.get("recruit_only") else np.zeros(len(labels), bool)
    if config.get("anchors"):
        # Stronger cores are an experimental pseudo-anchor; these are not
        # asserted to be biologically pure. Marker ablations remain separate.
        frozen = (labels >= 0) & (lengths >= 10000)
    for iteration in range(iterations):
        if thread_budget is not None:
            thread_history.append(thread_budget())
        mean, variance, mass, occupancy = fit_parameters(x, lengths, r, noise)
        query = np.flatnonzero(~frozen) if frozen.any() else None
        if query is None:
            c = candidates(
                x, mean, labels, config.get("candidates", "hybrid"), config.get("k", 12), occupancy
            )
        else:
            subset = candidates(
                x[query],
                mean,
                labels[query],
                config.get("candidates", "hybrid"),
                config.get("k", 12),
                occupancy,
            )
            c = np.full((len(x), subset.shape[1]), -1, np.int32)
            c[frozen, 0] = labels[frozen]
            c[query] = subset
        kwargs = dict(
            balanced=config.get("balanced", False), length_noise=config.get("length_noise", True)
        )
        if query is None:
            scores = score_candidates(x, lengths, c, mean, variance, noise, occupancy, **kwargs)
        else:
            scores = np.full(c.shape, -np.inf, np.float32)
            scores[frozen, 0] = 0.0
            scores[query] = score_candidates(
                x[query], lengths[query], c[query], mean, variance, noise, occupancy, **kwargs
            )
        cutoff, calibration = (
            calibrate_rejection(data, labels, mean, variance, config, noise)
            if config.get("reject")
            else (-np.inf, {})
        )
        if isinstance(cutoff, np.ndarray):
            band = np.searchsorted([1500, 2500, 5000], lengths, side="right")
            best = c[np.arange(len(x)), scores.argmax(axis=1)]
            cutoff = cutoff[best, band]
        new, reject, probabilities = update_labels(scores, c, labels, cutoff, config)
        new[frozen] = initial[frozen]
        if iteration == 0 and config.get("extra_recruit"):
            extra_recruit = new.copy()
            extra_recruit[initial >= 0] = initial[initial >= 0]
        changed = int(np.count_nonzero(new != labels))
        history.append(
            dict(
                iteration=iteration + 1,
                changed=changed,
                assigned=int(np.sum(new >= 0)),
                components=int(np.count_nonzero(occupancy)),
                **calibration,
            )
        )
        if changed == 0 or iteration + 1 == iterations:
            labels = new
            break
        if config.get("soft", True):
            # candidates() already sorts and deduplicates each row. Construct
            # CSR directly, preserving values/order without a COO sort or an
            # N x K int64 row-index allocation on every iteration.
            valid = (c >= 0) & ~(reject | frozen)[:, None]
            indptr = np.empty(len(x) + 1, np.int64)
            indptr[0] = 0
            np.cumsum(valid.sum(axis=1), out=indptr[1:])
            r = csr_matrix((probabilities[valid], c[valid], indptr), shape=r.shape)
            if frozen.any():
                fixed = np.flatnonzero(frozen)
                r += csr_matrix(
                    (np.ones(len(fixed), np.float32), (fixed, initial[fixed])), shape=r.shape
                )
        else:
            r = hard_responsibilities(new, r.shape[1])
        labels = new
    detail = dict(history=history, wall_s=time.monotonic() - start)
    if thread_history:
        detail["threads_by_iteration"] = thread_history
    if extra_recruit is not None:
        detail["_extra_recruit"] = extra_recruit
    return labels, detail
