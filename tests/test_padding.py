# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Capacity planning and logical mask tests without importing model code."""
from collections import Counter
import importlib.util
from itertools import combinations
from pathlib import Path
import unittest

path = Path(__file__).resolve().parents[1] / "functions" / "padding.py"
spec = importlib.util.spec_from_file_location("padding", path)
padding = importlib.util.module_from_spec(spec)
spec.loader.exec_module(padding)


class CapacityTests(unittest.TestCase):
    def test_campaign_examples_and_bucket_boundaries(self):
        caps = padding.plan_capacities(180, 265, 3)
        self.assertEqual(caps, (208, 240, 272))
        self.assertEqual(padding.plan_capacities(180, 265, 4), (200, 224, 248, 272))
        self.assertEqual(padding.plan_capacities(141, 191, 3), (160, 176, 192))
        for total, expected in [(180, 208), (208, 208), (209, 240), (265, 272), (273, 273)]:
            self.assertEqual(padding.choose_capacity(total, caps), expected)

    def test_fixed_lengths_and_ranges_that_fit_stay_exact(self):
        self.assertEqual(padding.plan_capacities(146, 146, 1), (146,))
        self.assertEqual(padding.plan_capacities(146, 149, 4), (146, 147, 148, 149))
        self.assertEqual(padding.plan_capacities(146, 149, 3), (152,))
        self.assertEqual(padding.plan_capacities(146, 169, 1), (176,))

    def test_against_exhaustive_grid_search(self):
        for step in (1, 3, 8):
            for low in range(1, 2 * step + 1):
                for width in range(2, 12):
                    totals = range(low, low + width)
                    grid = sorted({n + (-n % step) for n in totals})

                    def score(caps):
                        return sum(next(q for q in caps if q >= n) ** 2 for n in totals), caps

                    for slots in range(1, min(width, 5)):
                        choices = combinations(grid[:-1], min(slots, len(grid)) - 1)
                        expected = min(score((*prefix, grid[-1])) for prefix in choices)[1]
                        caps = padding.plan_capacities(low, totals[-1], slots, alignment=step)
                        self.assertEqual(caps, expected, (low, width, slots, step))

    def test_invalid_parameters_and_bounded_fallback(self):
        for args in [(0, 12, 2), (12, 11, 2), (1, 10, 0), (1, 10, True), (1.5, 10, 2)]:
            with self.assertRaises(ValueError):
                padding.plan_capacities(*args)
        with self.assertRaises(ValueError):
            padding.plan_capacities(1, 10, 2, alignment=0)
        for slots in (3, 10**12):
            caps = padding.plan_capacities(1, 10**12, slots)
            self.assertEqual(caps, ())
            self.assertEqual(padding.choose_capacity(43, caps), 43)


@unittest.skipUnless(importlib.util.find_spec("jax"), "requires JAX")
class MaskTests(unittest.TestCase):
    def test_masks_follow_logical_boundaries_within_a_single_shape(self):
        import jax
        import numpy as np

        masks = jax.jit(lambda t, b: padding.residue_masks(192, t, b))
        for target, binder in [(115, 65), (100, 80), (115, 77), (0, 65), (115, 65)]:
            real, designed = masks(target, binder)
            self.assertEqual(real.dtype, np.bool_)
            self.assertEqual(designed.dtype, np.bool_)
            valid = np.zeros(192, dtype=bool)
            valid[: target + binder] = True
            np.testing.assert_array_equal(real, valid)
            valid[:target] = False
            np.testing.assert_array_equal(designed, valid)

    def test_dynamic_lengths_share_traces_and_preserve_compact_gradients(self):
        import jax
        import jax.numpy as jnp
        import numpy as np

        traces = Counter()

        @jax.jit
        @jax.value_and_grad
        def pair_sum(x, target, binder):
            traces[x.shape[0]] += 1
            real, designed = padding.residue_masks(x.shape[0], target, binder)
            pairs = (x[:, None] - x[None, :]) ** 2
            return jnp.where(designed[:, None] & real[None, :], pairs, 0).sum()

        caps = padding.plan_capacities(180, 265, 3)
        rng = np.random.default_rng(7)
        samples = [rng.integers(-3, 4, n).astype(np.float32) for n in range(180, 266)]
        for order, fill in [(samples, 31), (reversed(samples), -23)]:
            for x in order:
                capacity = padding.choose_capacity(len(x), caps)
                padded = np.pad(x, (0, capacity - len(x)), constant_values=fill)
                value, grad = pair_sum(padded, 115, len(x) - 115)

                delta = x[115:, None] - x[None, :]
                expected = np.zeros_like(padded)
                expected[: len(x)] = -2 * delta.sum(axis=0)
                expected[115 : len(x)] += 2 * delta.sum(axis=1)
                self.assertEqual(float(value), (delta**2).sum())
                np.testing.assert_array_equal(grad, expected)
        if not jax.config.jax_disable_jit:
            self.assertEqual(traces, Counter(caps))


if __name__ == "__main__":
    unittest.main()
