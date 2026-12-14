# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Choose physical capacities without changing logical lengths or visit order."""
from bisect import bisect_left
from functools import lru_cache
from numbers import Integral


# Bound both the planner's working table and the size of a materialized plan.
# An empty plan means to use exact lengths throughout.
_MAX_PLAN_STATES = 65_536


def _positive(name, value):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


@lru_cache(maxsize=8, typed=True)
def plan_capacities(min_total: int, max_total: int, slots: int, *, alignment: int = 8) -> tuple[int, ...]:
    """Minimize summed pair area for uniformly weighted totals in the inclusive interval.

    Keep every exact length when possible. Otherwise choose at most `slots`
    increasing multiples of `alignment`. Fall back to exact lengths (empty
    plan) if the request exceeds the host planning budget.
    """
    low = _positive("min_total", min_total)
    high = _positive("max_total", max_total)
    slots = _positive("slots", slots)
    step = _positive("alignment", alignment)
    if high < low:
        raise ValueError("max_total must be at least min_total")
    width = high - low + 1
    if width <= slots:
        return tuple(range(low, high + 1)) if width <= _MAX_PLAN_STATES else ()

    first = -(-low // step) * step
    last = -(-high // step) * step
    if slots == 1:
        return (last,)
    n = (last - first) // step + 1
    if slots >= n:
        return tuple(range(first, last + 1, step)) if n <= _MAX_PLAN_STATES else ()
    if slots * n > _MAX_PLAN_STATES:
        return ()

    # At boundary i, the uncovered totals are edge[i]+1 through high.
    # With one slot left they all use the final capacity, even when high
    # falls short of that capacity. Extra splits strictly reduce the area.
    edge = (low - 1, *range(first, last + 1, step))
    costs = [(high - x) * last**2 for x in edge[:-1]]
    splits = []
    for _ in range(2, slots + 1):
        limit = len(costs) - 1
        best = [0] * limit
        cuts = [0] * limit
        # For a later start x, the price (y - x) * y² of a larger cut y
        # falls faster than that of a smaller cut. Thus the optimal cut
        # cannot decrease. Bisect the starts and narrow their search ranges
        # using the midpoint's cut, for O(slots * n * log n) time.
        pending = [(0, limit - 1, 1, limit)]
        while pending:
            left, right, first_cut, last_cut = pending.pop()
            i = (left + right) // 2
            best[i], cut = min(
                ((edge[j] - edge[i]) * edge[j]**2 + costs[j], j)
                for j in range(max(first_cut, i + 1), last_cut + 1)
            )
            cuts[i] = cut
            if left < i:
                pending.append((left, i - 1, first_cut, cut))
            if i < right:
                pending.append((i + 1, right, cut, last_cut))
        splits.append(cuts)
        costs = best

    capacities = []
    i = 0
    for cuts in reversed(splits):
        i = cuts[i]
        capacities.append(edge[i])
    return (*capacities, last)


def choose_capacity(real_total: int, capacities: tuple[int, ...]) -> int:
    """Select the smallest planned capacity that fits, or use the exact total."""
    total = _positive("real_total", real_total)
    position = bisect_left(capacities, total)
    return capacities[position] if position < len(capacities) else total


def residue_masks(capacity: int, target_len, binder_len):
    """Return real and binder boolean masks for a right-padded target/binder pair.

    The capacity is static. Both lengths can be dynamic scalar integer JAX
    arguments. The caller must select a capacity that fits both real segments.
    """
    import jax.numpy as jnp

    index = jnp.arange(capacity, dtype=jnp.int32)
    target = jnp.asarray(target_len, dtype=jnp.int32)
    binder = jnp.asarray(binder_len, dtype=jnp.int32)
    real = index < target + binder
    return real, real & (index >= target)
