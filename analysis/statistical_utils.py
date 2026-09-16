"""Shared multiplicity and bounded-resampling utilities.

Missing p values stay missing. Unless a caller explicitly declares a different
family size, an unestimable hypothesis still belongs to the input family.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from numbers import Integral

import numpy as np
import pandas as pd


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
