"""Shared multiplicity and bounded-resampling utilities.

Missing p values stay missing. Unless a caller explicitly declares a different
family size, an unestimable hypothesis still belongs to the input family.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from numbers import Integral

import numpy as np
import pandas as pd


def inclusive_tail_threshold(observed: float) -> float:
    """Include analytical ties whose float64 representations differ by roundoff."""
    return observed - 100 * np.finfo(float).eps * max(1.0, abs(observed))


def cluster_wild_p(response, m0, m1, cluster_index, df_effect, df_resid,
                   n_resamples, rng, *, adjustment="HC2", batch_size=250, signs=None) -> float:
    """Null-imposed cluster-wild pseudo-F test, conditional on the supplied design.

    m0 and m1 are the reduced and full residual projectors. One Rademacher
    sign is shared by all rows within each cluster. For adjusted residuals E
    and cluster indicator A, the bootstrap SSE for each sign vector w is
    w.T @ A.T @ (M * (E @ E.T)) @ A @ w. The null fit drops out because each
    projector annihilates the reduced fitted response. This evaluates exactly
    the same statistic as refitting every sign-flipped response.
    """
    if adjustment not in {"HC2", "HC3"}:
        raise ValueError("adjustment must be HC2 or HC3")
    if min(n_resamples, batch_size, df_effect, df_resid) < 1:
        raise ValueError("Positive resamples, batch size and model degrees of freedom required")
    n_clusters = int(cluster_index.max()) + 1
    if signs is not None and (signs.shape != (n_resamples, n_clusters)
                              or not np.isin(signs, (-1., 1.)).all()):
        raise ValueError("Expected one Rademacher sign per draw and cluster")
    residual0 = m0 @ response
    s0 = np.sum(residual0**2)
    s1 = np.sum((m1 @ response)**2)
    diagonal = np.diag(m0)
    if s1 <= np.finfo(float).eps or np.min(diagonal) <= 1e-8:
        raise ValueError("Degenerate observed SSE or unit reduced-model leverage")
    cutoff = inclusive_tail_threshold(((s0 - s1) / df_effect) / (s1 / df_resid))
    denominator = np.sqrt(diagonal) if adjustment == "HC2" else diagonal
    adjusted = residual0 / denominator[:, None]
    cross = adjusted @ adjusted.T
    indicators = np.eye(n_clusters)[cluster_index]
    reduced = indicators.T @ (m0 * cross) @ indicators
    full = indicators.T @ (m1 * cross) @ indicators
    extreme = 0
    for start in range(0, n_resamples, batch_size):
        stop = min(start + batch_size, n_resamples)
        weights = (rng.choice((-1., 1.), (stop - start, n_clusters))
                   if signs is None else signs[start:stop])
        boot0 = np.einsum("ij,ij->i", weights @ reduced, weights)
        boot1 = np.einsum("ij,ij->i", weights @ full, weights)
        if np.any(boot1 <= np.finfo(float).eps):
            raise ValueError("Degenerate full-model SSE in a cluster-wild draw")
        statistics = ((boot0 - boot1) / df_effect) / (boot1 / df_resid)
        extreme += np.count_nonzero(statistics >= cutoff)
    return float((extreme + 1) / (n_resamples + 1))


def residual_spearman(norms: pd.Series, calls: pd.Series) -> float:
    """Spearman correlation with midranks for numerical ties in fitted norms.

    Cluster projected norms by their distance from the smallest norm in each
    tie block. This avoids platform-specific ranks for analytically equivalent
    profiles without merging distinct groups via a chain of small differences.
    Calls are exact counts and use ordinary average ranks.
    """
    x = norms.to_numpy(dtype=float)
    if len(x) != len(calls) or not np.isfinite(x).all():
        raise ValueError("Expected finite, paired residual norms and call counts")
    order = np.argsort(x, kind="stable")
    ranks = np.empty(len(x))
    start = 0
    while start < len(x):
        anchor = x[order[start]]
        tolerance = 100 * np.finfo(float).eps * max(1.0, abs(anchor))
        stop = start + 1
        while stop < len(x) and x[order[stop]] - anchor <= tolerance:
            stop += 1
        ranks[order[start:stop]] = (start + 1 + stop) / 2
        start = stop
    y = calls.rank(method="average").to_numpy(dtype=float)
    if len(x) < 2 or np.ptp(ranks) == 0 or np.ptp(y) == 0:
        return np.nan
    return float(np.corrcoef(ranks, y)[0, 1])


def holm_pvalues(
    values: Iterable[float], *, family_size: int | None = None
) -> np.ndarray:
    """Return positional Holm-adjusted p values, retaining NaNs.

    By default ``family_size`` is the number of supplied values, including
    missing hypotheses. This is equivalent to replacing missing p values by
    one for the adjustment and then restoring their missingness. An explicit
    size may include additional prespecified hypotheses; using a size smaller
    than the input length deliberately changes the family (for example, to
    its finite members). It must never be smaller than the number of finite
    p values. Infinite values and finite values outside [0, 1] are errors.

    The result is always an ndarray. Callers requiring label alignment must
    wrap it with the original index rather than reconstructing a RangeIndex.
    """
    if isinstance(values, pd.Series):
        raw = values.to_numpy(dtype=float, na_value=np.nan)
    else:
        raw = np.asarray(list(values), dtype=float)
    if raw.ndim != 1:
        raise ValueError("Holm adjustment requires a one-dimensional p-value family")
    finite = np.isfinite(raw)
    if np.isinf(raw).any() or ((raw[finite] < 0) | (raw[finite] > 1)).any():
        raise ValueError("Holm p values must be NaN or finite numbers in [0, 1]")
    size = len(raw) if family_size is None else family_size
    if isinstance(size, bool) or not isinstance(size, Integral) or size < int(finite.sum()):
        raise ValueError("Holm family_size must be an integer at least the number of finite p values")
    output = np.full(raw.shape, np.nan, dtype=float)
    positions = np.flatnonzero(finite)
    if not len(positions):
        return output
    order = positions[np.argsort(raw[positions])]
    multipliers = int(size) - np.arange(len(order))
    output[order] = np.maximum.accumulate(np.minimum(1.0, raw[order] * multipliers))
    return output


def require_period_coverage(
    profiles: Mapping[str, Mapping], periods: Sequence[str], *, context: str
) -> None:
    """Reject impossible complete-period bootstrap targets before sampling."""
    missing = [period for period in periods if not profiles.get(period)]
    if missing:
        raise ValueError(
            f"{context}: no contributing clusters in required periods: "
            f"{', '.join(missing)}; the complete-period bootstrap cannot be estimated"
        )


class BootstrapAttemptBudget:
    """Bound total proposal draws without changing successful RNG sequences.

    The default permits max(10,000, 100 * requested) proposals. Exhaustion
    raises rather than returning fewer replicates or changing the estimand.
    ``max_attempts`` permits a smaller explicit budget for tests and callers.
    """

    def __init__(
        self, requested: int, *, context: str, max_attempts: int | None = None
    ) -> None:
        if isinstance(requested, bool) or not isinstance(requested, Integral) or requested < 1:
            raise ValueError(f"{context}: requested bootstrap replicates must be a positive integer")
        limit = max(10_000, 100 * int(requested)) if max_attempts is None else max_attempts
        if isinstance(limit, bool) or not isinstance(limit, Integral) or limit < 1:
            raise ValueError(f"{context}: max_attempts must be a positive integer")
        self.requested = int(requested)
        self.limit = int(limit)
        self.context = context
        self.attempted = 0

    def claim(self, accepted: int) -> None:
        """Claim one proposal before the RNG is called, or fail explicitly."""
        if self.attempted >= self.limit:
            raise RuntimeError(
                f"{self.context}: bootstrap attempt limit exhausted "
                f"(accepted={accepted}/{self.requested}, attempted={self.attempted}, "
                f"max_attempts={self.limit}, rejected={self.attempted - accepted}). "
                "Cannot obtain the requested complete-period replicates; "
                "no partial bootstrap result is returned."
            )
        self.attempted += 1
