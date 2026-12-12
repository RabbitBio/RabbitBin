"""Sparse, non-neural bin models. No CAMI truth enters this module."""

import time

import faiss
import numpy as np
from data import MIN_BIN_BP
from scipy.sparse import csr_matrix
from scipy.special import logsumexp


def compact(labels, lengths, floor=MIN_BIN_BP):
    labels = labels.copy()
    valid = labels >= 0
    sizes = np.bincount(
        labels[valid], weights=lengths[valid], minlength=int(labels.max(initial=-1)) + 1
    )
    retained = np.flatnonzero(sizes >= floor)
    mapping = np.full(len(sizes), -1, np.int32)
    mapping[retained] = np.arange(len(retained))
    labels[valid] = mapping[labels[valid]]
    return labels


def hard_responsibilities(labels, k=None):
    good = np.flatnonzero(labels >= 0)
    k = int(labels.max(initial=-1)) + 1 if k is None else k
    return csr_matrix(
        (np.ones(len(good), np.float32), (good, labels[good])), shape=(len(labels), k)
    )


def fit_parameters(x, lengths, r, noise, minimum_intrinsic=0.02):
    weight = np.minimum(lengths / 2500, 20).astype(np.float32)
    rw = r.multiply(weight[:, None]).tocsr()
    mass = np.asarray(rw.sum(axis=0)).ravel()
    denominator = np.maximum(mass, 1e-5)
    mean = (rw.T @ x) / denominator[:, None]
    observed = np.maximum((rw.T @ np.square(x)) / denominator[:, None] - np.square(mean), 0)
    measured = np.asarray(rw.T @ (2500 / lengths)) / denominator
    intrinsic = np.maximum(observed - measured[:, None] * noise, noise * minimum_intrinsic)
    # A small noise-scale prior prevents singular bins with only one long contig.
    intrinsic = (intrinsic * mass[:, None] + 2 * noise) / (mass[:, None] + 2)
    occupancy = np.asarray(r.sum(axis=0)).ravel()
    return mean.astype(np.float32), intrinsic.astype(np.float32), mass, occupancy


def nearest(x, centers, k):
    k = min(k, len(centers))
    index = faiss.IndexFlatL2(x.shape[1])
    index.add(np.ascontiguousarray(centers, np.float32))
    _, neighbors = index.search(np.ascontiguousarray(x, np.float32), k)
    return neighbors.astype(np.int32)


def candidates(x, mean, labels, kind="hybrid", k=12, occupancy=None):
    active = np.flatnonzero(occupancy > 0.01) if occupancy is not None else np.arange(len(mean))
    if not len(active):
        raise ValueError("all mixture components became empty")
    mean = mean[active]
    scale = np.maximum(np.std(mean, axis=0), 1e-4)
    if kind == "joint":
        blocks = [active[nearest(x / scale, mean / scale, k)]]
    else:
        blocks = [
            active[nearest(x[:, :32] / scale[:32], mean[:, :32] / scale[:32], k // 2)],
            active[nearest(x[:, 32:] / scale[32:], mean[:, 32:] / scale[32:], k // 2)],
        ]
    result = np.concatenate((labels[:, None], *blocks), axis=1)
    result.sort(axis=1)
    duplicate = result[:, 1:] == result[:, :-1]
    result[:, 1:][duplicate] = -1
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
    n, k = c.shape
    result = np.full((n, k), -np.inf, np.float32)
    for begin in range(0, n, 4096):
        end = min(n, begin + 4096)
        ids = np.maximum(c[begin:end], 0)
        measurement = (2500 / lengths[begin:end]) if length_noise else np.ones(end - begin)
        variance = intrinsic[ids] + measurement[:, None, None] * noise
        score = density_terms(x[begin:end, None] - mean[ids], variance, student_df)
        if balanced:
            combined = 16 * (score[:, :, :32].mean(axis=2) + score[:, :, 32:].mean(axis=2))
        else:
            combined = score.sum(axis=2)
        if prior:
            combined += np.log(np.maximum(occupancy[ids], 1))
        if marker_counts is not None:
            # Penalize only incoming duplicate marker evidence. Existing marker
            # copies are subtracted so a contig never conflicts with itself.
            own = ids == labels[begin:end, None]
            counts = marker_counts[ids] - own[:, :, None] * markers[begin:end, None]
            conflicts = ((counts > 0.5) & (markers[begin:end, None] > 0)).sum(axis=2)
            combined -= 20 * conflicts
        combined[c[begin:end] < 0] = -np.inf
        result[begin:end] = combined
    return result


def density_terms(residual, variance, student_df=None):
    """Per-dimension log density, omitting constants common to all bins."""
    distance = np.square(residual) / variance
    if student_df is None:
        return -0.5 * (np.log(variance) + distance)
    if student_df <= 2:
        raise ValueError("Student degrees of freedom must exceed two")
    # Convert predictive variance to the t scale, preserving its second moment.
    scale = (student_df - 2) / student_df
    return -0.5 * np.log(variance * scale) - 0.5 * (student_df + 1) * np.log1p(
        distance / (student_df - 2)
    )


def calibrate_rejection(data, labels, mean, variance, config, noise):
    # Parent-held-out fragment prediction: remove the entire parent from both
    # the core mean and variance before scoring either fragment.
    parents = data["parents"]
    good = labels[parents] >= 0
    parents = parents[good]
    fragments = data["fragments"][good]
    flengths = data["fragment_lengths"][good]
    labs = labels[parents]
    weight = np.minimum(data["lengths"] / 2500, 20)
    r = hard_responsibilities(labels)
    mass = np.asarray(r.T @ weight)
    remaining = mass[labs] - weight[parents]
    good = remaining > 2
    if not np.any(good):
        return -np.inf, {"calibration_parents": 0}
    parents, fragments, flengths, labs, remaining = (
        a[good] for a in (parents, fragments, flengths, labs, remaining)
    )
    # Fixed hash-free input subsample, no reference labels and no length copying.
    if len(parents) > 20000:
        keep = np.random.default_rng(42).choice(len(parents), 20000, replace=False)
        parents, fragments, flengths, labs, remaining = (
            a[keep] for a in (parents, fragments, flengths, labs, remaining)
        )
    x = data["x"]
    sums = np.asarray(r.T @ (x * weight[:, None]))
    squares = np.asarray(r.T @ (np.square(x) * weight[:, None]))
    loo_mean = (sums[labs] - x[parents] * weight[parents, None]) / remaining[:, None]
    loo_variance = np.maximum(
        (squares[labs] - np.square(x[parents]) * weight[parents, None]) / remaining[:, None]
        - loo_mean**2,
        noise * 0.05,
    )
    if config.get("matched_loo_variance"):
        observed = np.maximum(
            (squares[labs] - np.square(x[parents]) * weight[parents, None]) / remaining[:, None]
            - loo_mean**2,
            0,
        )
        measured_sum = np.asarray(r.T @ (weight * 2500 / data["lengths"])).ravel()
        measured = (
            measured_sum[labs] - weight[parents] * 2500 / data["lengths"][parents]
        ) / remaining
        intrinsic = np.maximum(observed - measured[:, None] * noise, noise * 0.02)
        loo_variance = (intrinsic * remaining[:, None] + 2 * noise) / (remaining[:, None] + 2)
    own_scores = []
    for half in range(2):
        v = loo_variance + noise * 2500 / flengths[:, half, None]
        per_dim = density_terms(fragments[:, half] - loo_mean, v, config.get("student_df"))
        if config.get("balanced", False):
            scores = 16 * (per_dim[:, :32].mean(axis=1) + per_dim[:, 32:].mean(axis=1))
        else:
            scores = per_dim.sum(axis=1)
        own_scores.append(scores)
    cutoff = float(np.quantile(np.concatenate(own_scores), 0.01))
    detail = {"calibration_parents": len(parents), "fragment_own_score_p01": cutoff}
    if config.get("conditional_reject"):
        bands = np.array([0, 1500, 2500, 5000, np.inf])
        thresholds = np.full((mean.shape[0], len(bands) - 1), cutoff, np.float32)
        score = np.stack(own_scores, axis=1).ravel()
        length = flengths.ravel()
        group = np.repeat(labs, 2)
        for b in range(len(bands) - 1):
            in_band = (length >= bands[b]) & (length < bands[b + 1])
            if np.sum(in_band) < 30:
                continue
            pooled = float(np.quantile(score[in_band], 0.01))
            thresholds[:, b] = pooled
            for g in np.unique(group[in_band]):
                values = score[in_band & (group == g)]
                if len(values) >= 10:
                    # Shrink sparse group-specific quantiles toward the length
                    # stratum, avoiding unstable one-fragment thresholds.
                    strength = len(values) / (len(values) + 20)
                    thresholds[g, b] = (
                        strength * np.quantile(values, 0.01) + (1 - strength) * pooled
                    )
        detail["conditional_thresholds_shape"] = list(thresholds.shape)
        return thresholds, detail
    return cutoff, detail


def fit_sparse(data, config):
    start = time.monotonic()
    x, lengths, markers = data["x"], data["lengths"], data["markers"]
    labels = data[config.get("initial", "split")].copy()
    if config.get("core_min_bp"):
        labels[lengths < config["core_min_bp"]] = -1
    labels = compact(labels, lengths, config.get("floor", MIN_BIN_BP))
    if config.get("initial") == "kmeans":
        raise ValueError("kmeans initialization must be prepared before fit_sparse")
    initial = labels.copy()
    noise = data["noise"].copy()
    if not config.get("noise", True):
        noise = np.maximum(np.var(x[: int(data["nlong"])], axis=0) * 0.01, 1e-8)
    r = hard_responsibilities(labels)
    history = []
    iterations = config.get("iterations", 6)
    frozen = labels >= 0 if config.get("recruit_only") else np.zeros(len(labels), bool)
    if config.get("anchors"):
        # Stronger cores are an experimental pseudo-anchor; these are not
        # asserted to be biologically pure. Marker ablations remain separate.
        frozen = (labels >= 0) & (lengths >= 10000)
    for iteration in range(iterations):
        mean, variance, mass, occupancy = fit_parameters(x, lengths, r, noise)
        c = candidates(
            x, mean, labels, config.get("candidates", "hybrid"), config.get("k", 12), occupancy
        )
        mcounts = np.asarray(r.T @ markers) if config.get("markers") else None
        scores = score_candidates(
            x,
            lengths,
            c,
            mean,
            variance,
            noise,
            occupancy,
            balanced=config.get("balanced", False),
            length_noise=config.get("length_noise", True),
            marker_counts=mcounts,
            markers=markers,
            labels=labels,
            prior=config.get("prior", False),
            student_df=config.get("student_df"),
        )
        best_col = scores.argmax(axis=1)
        best = c[np.arange(len(x)), best_col]
        best_score = scores[np.arange(len(x)), best_col]
        cutoff, calibration = (
            calibrate_rejection(data, labels, mean, variance, config, noise)
            if config.get("reject")
            else (-np.inf, {})
        )
        if isinstance(cutoff, np.ndarray):
            band = np.searchsorted([1500, 2500, 5000], lengths, side="right")
            cutoff = cutoff[best, band]
        probabilities = np.exp(
            (scores - logsumexp(scores, axis=1)[:, None]) / config.get("temperature", 1.0)
        )
        probabilities /= probabilities.sum(axis=1, keepdims=True)
        best_p = probabilities[np.arange(len(x)), best_col]
        reject = (best_score < cutoff) | (best_p < config.get("min_p", 0.9))
        if config.get("preserve"):
            reject &= labels < 0
        new = best.copy()
        new[reject] = -1
        new[frozen] = initial[frozen]
        if config.get("preserve"):
            own_score = np.max(np.where(c == labels[:, None], scores, -np.inf), axis=1)
            stay = (labels >= 0) & ((best_score - own_score) < config.get("move_margin", 5.0))
            new[stay] = labels[stay]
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
        if config.get("soft", True):
            rows = np.repeat(np.arange(len(x)), c.shape[1])
            cols = c.ravel()
            probs = probabilities.ravel()
            valid = (cols >= 0) & ~np.repeat(reject, c.shape[1]) & ~np.repeat(frozen, c.shape[1])
            r = csr_matrix((probs[valid], (rows[valid], cols[valid])), shape=r.shape)
            if frozen.any():
                fixed = np.flatnonzero(frozen)
                r += csr_matrix(
                    (np.ones(len(fixed), np.float32), (fixed, initial[fixed])), shape=r.shape
                )
        else:
            r = hard_responsibilities(new, r.shape[1])
        labels = new
        if changed == 0:
            break
    return labels, dict(history=history, wall_s=time.monotonic() - start)


def merge_bins(data, config):
    """Fixed centroid compatibility tests, with optional marker conflicts."""
    start = time.monotonic()
    x, lengths = data["x"], data["lengths"]
    labels = compact(data[config.get("initial", "split")], lengths, config.get("floor", 20000))
    if not np.any(labels >= 0):
        return labels, dict(merges=0, wall_s=time.monotonic() - start)
    r = hard_responsibilities(labels)
    mean, variance, mass, count = fit_parameters(x, lengths, r, data["noise"])
    marker = np.asarray(r.T @ data["markers"])
    k = len(mean)
    # Whole-bin centroid uncertainty controls merges, rather than raw distance.
    uncertainty = (variance + data["noise"]) / np.maximum(np.sqrt(count[:, None]), 1)
    neighbors = nearest(
        mean / np.maximum(mean.std(axis=0), 1e-5), mean / np.maximum(mean.std(axis=0), 1e-5), 8
    )
    source = np.repeat(np.arange(k), neighbors.shape[1])
    target = neighbors.ravel()
    take = source < target
    source, target = source[take], target[take]
    dist = np.mean(
        np.square(mean[source] - mean[target]) / (uncertainty[source] + uncertainty[target]), axis=1
    )
    conflict = np.minimum(marker[source], marker[target]).sum(axis=1)
    if config.get("markers"):
        dist[conflict > 0] = np.inf
    uf = np.arange(k)

    def root(i):
        while uf[i] != i:
            uf[i] = uf[uf[i]]
            i = uf[i]
        return i

    merged = 0
    for pos in np.argsort(dist):
        if dist[pos] > config.get("merge_distance", 0.5):
            break
        i, j = root(source[pos]), root(target[pos])
        if i == j:
            continue
        # Recheck updated group centers/markers after every accepted union.
        distance = np.mean((mean[i] - mean[j]) ** 2 / (uncertainty[i] + uncertainty[j]))
        if distance > config.get("merge_distance", 0.5):
            continue
        if config.get("markers") and np.any((marker[i] > 0) & (marker[j] > 0)):
            continue
        total = mass[i] + mass[j]
        mean[i] = (mass[i] * mean[i] + mass[j] * mean[j]) / total
        uncertainty[i] = np.maximum(uncertainty[i], uncertainty[j])
        mass[i] = total
        marker[i] += marker[j]
        uf[j] = i
        merged += 1
    good = labels >= 0
    mapping = np.array([root(i) for i in range(k)], np.int32)
    labels[good] = mapping[labels[good]]
    return labels, dict(merges=merged, wall_s=time.monotonic() - start)
