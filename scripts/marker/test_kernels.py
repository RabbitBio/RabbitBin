import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import data as reference_data
import ensemble
import kernels
import models
import numpy as np
from prepare import load_markers, prepare, prepare_composition

HERE = Path(__file__).resolve().parent


class KernelTests(unittest.TestCase):
    def test_sparse_marker_table_follows_native_order(self):
        data = {"names": np.array(["no_hit", "b", "a"])}
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "markers.tsv"
            path.write_text("a\t119\nb\t0\t12\na\t7\t7\nabsent\t3\n")
            load_markers(path, data)
            expected = np.zeros((3, 120), np.uint8)
            expected[1, [0, 12]] = expected[2, [7, 119]] = 1
            np.testing.assert_array_equal(data["markers"], expected)
            path.write_text("")
            load_markers(path, data)
            self.assertFalse(data["markers"].any())

    def test_candidate_rows_keep_exact_ids_and_duplicate_positions(self):
        import faiss
        import fast_models

        faiss.omp_set_num_threads(2)
        rng = np.random.default_rng(94)
        x = rng.normal(size=(137, 42)).astype(np.float32)
        for count in (1, 4, 17):
            mean = rng.normal(size=(count, 42)).astype(np.float32)
            labels = rng.integers(-1, count, len(x), dtype=np.int32)
            occupancy = np.ones(count, np.float32)
            if count > 4:
                occupancy[[2, 7, 12]] = 0
            for kind in ("joint", "hybrid"):
                for k in (2, 12, 18):
                    args = (x, mean, labels, kind, k, occupancy)
                    np.testing.assert_array_equal(
                        fast_models.candidates(*args), models.candidates(*args)
                    )

    def test_sparse_weighted_parameter_moments(self):
        import fast_models
        from scipy.sparse import csr_matrix

        rng = np.random.default_rng(83)
        for dimensions in (33, 42, 132):
            n = 513
            k = 27
            x = rng.normal(size=(n, dimensions)).astype(np.float32)
            lengths = rng.integers(1000, 200000, n, dtype=np.uint64)
            dense = rng.random((n, k)).astype(np.float32)
            dense[dense < 0.8] = 0
            dense[:, 2] = 0
            dense[0] = 0
            r = csr_matrix(dense)
            noise = rng.lognormal(-3, 2, dimensions).astype(np.float32)
            expected = models.fit_parameters(x, lengths, r, noise)
            actual = fast_models.fit_parameters(x, lengths, r, noise)
            for a, b in zip(actual, expected):
                np.testing.assert_array_equal(a, b)

    def test_early_composition_checks_native_row_identity(self):
        rng = np.random.default_rng(101)
        lengths = np.r_[
            np.arange(20) * 101 + 5000, np.arange(20) * 53 + 2500, np.arange(24) * 37 + 1000
        ].astype(np.uint64)
        names = np.array([f"c{i}" for i in range(len(lengths))])
        whole = (
            {name: (i, int(length)) for i, (name, length) in enumerate(zip(names, lengths))},
            rng.integers(1, 100, (len(names), 136)).astype(np.float32),
        )
        half_names = [f"{name}/fragment{half}" for name in names[:20] for half in range(2)]
        half_lengths = np.ravel(
            np.stack((lengths[:20] // 2, lengths[:20] - lengths[:20] // 2), axis=1)
        )
        halves = (
            {
                name: (i, int(length))
                for i, (name, length) in enumerate(zip(half_names, half_lengths))
            },
            rng.integers(1, 50, (len(half_names), 136)).astype(np.float32),
        )
        tables = dict(whole=whole, halves=halves)
        depth = rng.uniform(1, 30, (len(names), 4)).astype(np.float32)
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder)
            header = "contig\tlength_bp\tleft_bp\tright_bp\n"
            rows = "".join(
                f"{name}\t{length}\t{length // 2}\t{length - length // 2}\n"
                for name, length in zip(names[:20], lengths[:20])
            )
            (directory / "composition.halves.depth.nodes.tsv").write_text(header + rows)
            rng.uniform(1, 30, (20, 2, 4)).astype(np.float32).tofile(
                directory / "composition.halves.depth.f32"
            )
            projected, _ = prepare_composition(directory, 2, whole)
            for reorder in (False, True):
                order = np.r_[np.arange(40)[::-1] if reorder else np.arange(40), np.arange(40, 64)]
                cache = dict(
                    names=names[order],
                    lengths=lengths[order],
                    nlong=40,
                    samples=2,
                    depth=depth[order],
                )
                with patch("prepare.cache_features", return_value=cache):
                    expected, _ = prepare(directory, 2, tables)
                    actual, detail = prepare(directory, 2, tables, projected)
                self.assertEqual(detail["composition_prepared_during_scan"], not reorder)
                for key in (
                    "names",
                    "lengths",
                    "x",
                    "noise",
                    "parents",
                    "fragments",
                    "fragment_lengths",
                ):
                    np.testing.assert_array_equal(actual[key], expected[key], err_msg=key)

    def test_hard_moments_and_held_out_calibration(self):
        import fast_models

        rng = np.random.default_rng(59)
        # Exercise the >20,000-parent sample, gaps in labels, rejection of
        # singleton parents, unequal fragment lengths, and all-unassigned input.
        n = 24041
        d = 43
        x = rng.normal(size=(n, d)).astype(np.float32)
        lengths = rng.integers(5000, 100000, n, dtype=np.uint64)
        labels = rng.integers(-1, 9, n, dtype=np.int32)
        labels[labels == 3] = 2
        labels[:2] = [10, 11]
        data = dict(
            x=x,
            lengths=lengths,
            parents=np.arange(n, dtype=np.int32),
            fragments=rng.normal(size=(n, 2, d)).astype(np.float32),
            fragment_lengths=np.stack((lengths // 2, lengths - lengths // 2), axis=1),
        )
        noise = np.linspace(0.001, 0.2, d, dtype=np.float32)
        weight = np.minimum(lengths / 2500, 20)
        r = models.hard_responsibilities(labels)
        expected = (
            np.asarray(r.T @ weight),
            np.asarray(r.T @ (x * weight[:, None])),
            np.asarray(r.T @ (np.square(x) * weight[:, None])),
        )
        for actual, want in zip(kernels.hard_moments(x, labels, weight), expected):
            np.testing.assert_array_equal(actual, want)
        for balanced in (False, True):
            args = (data, labels, None, None, dict(balanced=balanced), noise)
            self.assertEqual(
                fast_models.calibrate_rejection(*args), models.calibrate_rejection(*args)
            )
        labels[:] = -1
        args = (data, labels, None, None, dict(balanced=True), noise)
        self.assertEqual(fast_models.calibrate_rejection(*args), models.calibrate_rejection(*args))

    def test_shared_e_step_and_frozen_queries(self):
        import faiss
        import fast_models

        faiss.omp_set_num_threads(2)
        rng = np.random.default_rng(42)
        n = 250
        dimensions = 36
        x = rng.normal(size=(n, dimensions)).astype(np.float32)
        labels = rng.integers(-1, 5, n, dtype=np.int32)
        parents = np.arange(n, dtype=np.int32)
        data = dict(
            x=x,
            lengths=np.full(n, 10000, np.uint64),
            split=labels,
            noise=np.ones(dimensions, np.float32) * 0.05,
            markers=np.zeros((n, 120), np.uint8),
            parents=parents,
            fragments=np.repeat(x[:, None], 2, axis=1),
            fragment_lengths=np.full((n, 2), 5000),
        )
        config = dict(recruit_only=True, iterations=1, balanced=True, reject=True, floor=1)
        expected, _ = models.fit_sparse(data, config)
        actual, _ = fast_models.fit_sparse(data, config)
        np.testing.assert_array_equal(actual, expected)
        config = dict(iterations=3, balanced=True, preserve=True, reject=True, floor=1)
        expected_mixture, _ = models.fit_sparse(data, config)
        actual_mixture, detail = fast_models.fit_sparse(data, dict(config, extra_recruit=True))
        np.testing.assert_array_equal(actual_mixture, expected_mixture)
        np.testing.assert_array_equal(detail["_extra_recruit"], expected)

    def test_combined_whole_and_fragment_counts(self):
        rng = np.random.default_rng(6)
        sequences = [
            "".join(rng.choice(list("AACCGGTTN"), size=length))
            for length in (999, 1000, 4999, 5000, 5001, 10003)
        ]
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            assembly = directory / "input.fa"
            assembly.write_text("".join(f">c{i}\n{s}\n" for i, s in enumerate(sequences)))
            prefix = directory / "features"
            subprocess.run(
                [str(HERE / "bin/features"), str(assembly), str(prefix), "1000", "2500", "2"],
                check=True,
                capture_output=True,
            )
            alphabet = {c: i for i, c in enumerate("ACGT")}
            canonical = []
            for code in range(256):
                reverse = 0
                value = code
                for _ in range(4):
                    reverse = 4 * reverse + (3 - (value % 4))
                    value //= 4
                canonical.append(min(code, reverse))
            unique = sorted(set(canonical))
            indices = {c: i for i, c in enumerate(unique)}

            def counts(sequence):
                result = np.zeros(136, np.float32)
                for p in range(len(sequence) - 3):
                    word = sequence[p : p + 4]
                    if "N" in word:
                        continue
                    code = 0
                    for c in word:
                        code = 4 * code + alphabet[c]
                    result[indices[canonical[code]]] += 1
                return result

            whole = np.fromfile(str(prefix) + ".f32", np.float32).reshape(-1, 136)
            halves = np.fromfile(str(prefix) + ".halves.f32", np.float32).reshape(-1, 136)
            np.testing.assert_array_equal(whole, [counts(s) for s in sequences if len(s) >= 1000])
            expected = []
            for s in sequences:
                if len(s) // 2 >= 2500:
                    expected.extend((counts(s[: len(s) // 2]), counts(s[len(s) // 2 :])))
            np.testing.assert_array_equal(halves, expected)

    def test_gaussian_against_numpy_with_missing_candidates(self):
        rng = np.random.default_rng(31)
        x = rng.normal(size=(113, 53)).astype(np.float32)
        lengths = rng.integers(1000, 8000000, len(x), dtype=np.uint64)
        centers = rng.normal(size=(19, 53)).astype(np.float32)
        variance = rng.lognormal(-3, 2, size=centers.shape).astype(np.float32)
        noise = rng.lognormal(-2, 1, 53).astype(np.float32)
        candidates = rng.integers(-1, len(centers), (len(x), 13), dtype=np.int32)
        for balanced in (False, True):
            for length_noise in (False, True):
                args = (x, lengths, candidates, centers, variance, noise)
                expected = models.score_candidates(
                    *args, balanced=balanced, length_noise=length_noise
                )
                actual = kernels.score_candidates(
                    *args, balanced=balanced, length_noise=length_noise
                )
                np.testing.assert_array_equal(actual, expected)

    def test_overlapping_candidate_selection_against_reference(self):
        for seed in range(5):
            rng = np.random.default_rng(seed)
            n = 600
            data = dict(
                names=np.array([f"c{i}" for i in range(n)]),
                lengths=rng.integers(1000, 80000, n, dtype=np.uint64),
                markers=(rng.random((n, 120)) < 0.02).astype(np.int16),
            )
            data["baseline"] = rng.integers(-1, 15, n, dtype=np.int32)
            partitions = {"baseline": data["baseline"]}
            for method in ("a", "b", "c"):
                labels = data["baseline"].copy()
                changed = rng.choice(n, n // 4, replace=False)
                labels[changed] = rng.integers(-1, 18, len(changed))
                partitions[method] = labels
            expected, sources = ensemble.select_bins(data, partitions)
            actual, fast = kernels.select_bins(data, partitions)
            np.testing.assert_array_equal(actual, expected)
            self.assertEqual(fast["accepted_sources"], sources)

    def test_size_floor_at_selection_after_overlap_and_at_write(self):
        lengths = np.array([200000, 199999, 199999, 1], dtype=np.uint64)
        names = ["exact", "small", "remainder", "shared"]
        markers = np.ones((4, 120), dtype=np.uint8)
        markers[3].fill(0)
        markers[2, 25:].fill(0)
        data = dict(lengths=lengths, markers=markers)
        # The first bin takes "shared", leaving only 199999 bp in the second.
        labels, detail = kernels.select_bins(
            data, dict(first=[0, 1, -1, 0], second=[-1, -1, 0, 0], exact=[0, -1, -1, -1])
        )
        self.assertEqual(detail["candidate_bins"], 3)
        np.testing.assert_array_equal(labels, [0, -1, -1, 0])
        labels, _ = kernels.select_bins(data, dict(single=[0, 1, -1, -1]))
        np.testing.assert_array_equal(labels, [0, -1, -1, -1])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "members.tsv"
            reference_data.write_labels(path, names, lengths, np.array([0, 1, 2, 2]))
            np.testing.assert_array_equal(reference_data.read_labels(path, names), [0, -1, 1, 1])

    def test_empty_cores(self):
        import fast_models

        data = dict(x=np.zeros((2, 33)), lengths=np.array([5000, 5000]), split=np.array([0, 0]))
        labels, detail = fast_models.fit_sparse(data, dict(extra_recruit=True))
        np.testing.assert_array_equal(labels, [-1, -1])
        np.testing.assert_array_equal(detail["_extra_recruit"], labels)
        np.testing.assert_array_equal(models.merge_bins(data, {})[0], labels)

    def test_probabilities_match_serial_with_ties_and_padding(self):
        import fast_models

        n = 35000
        rng = np.random.default_rng(42)
        scores = rng.normal(size=(n, 13)).astype(np.float32)
        scores[::3, 2] = scores[::3, 0] = 12
        scores[::2, -3:] = -np.inf
        candidates = np.tile(np.arange(13, dtype=np.int32), (n, 1))
        labels = rng.integers(-1, 13, size=n, dtype=np.int32)
        args = scores, candidates, labels, -1.0, dict(preserve=True)
        with patch.object(kernels.thread_settings, "threads", 1, create=True):
            expected = fast_models.update_labels(*args)
        with patch.object(kernels.thread_settings, "threads", 4, create=True):
            actual = fast_models.update_labels(*args)
        for result, reference in zip(actual, expected):
            np.testing.assert_array_equal(result, reference)


if __name__ == "__main__":
    unittest.main()
