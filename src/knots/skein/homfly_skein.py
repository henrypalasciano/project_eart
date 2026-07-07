"""HOMFLY-PT polynomial via the classical skein recursion (guide section 3.3).

Skein relation (our orientation convention; ``sigma_i`` is a positive crossing):

    a P(L+) - a**-1 P(L-) = z P(L0),     P(unknot) = 1,

so a split union with an extra unknot multiplies by ``delta = (a - a**-1)/z``.
Solved for the crossing being processed:

    L+ :  P = a**-2 P(switch) + a**-1 z P(smooth)
    L- :  P = a**2  P(switch) - a    z P(smooth)

We process the first crossing met on its under-strand (descending strategy,
:mod:`knots.skein.descending`); ``switch`` makes it descending there and
``smooth`` (the oriented smoothing) removes it, so the recursion terminates at
an unlink.  This is a robust, fully general engine; it is the workhorse and the
cross-check for the MOY web state sum.
"""

from __future__ import annotations

from knots.algebra.laurent import LaurentPoly, a, z
from knots.diagrams import to_pd
from knots.diagrams.pd import PDCode
from knots.skein.descending import canonical_key, first_bad_crossing

_DELTA = LaurentPoly((a - 1 / a) / z, (a, z))


def _unlink_value(n_components: int) -> LaurentPoly:
    return (_DELTA ** (n_components - 1)).canonical() if n_components else LaurentPoly.one((a, z))


def _homfly(pd: PDCode, memo: dict) -> LaurentPoly:
    if pd.n_crossings == 0:
        return _unlink_value(pd.n_components())

    bad = first_bad_crossing(pd)
    if bad is None:
        # descending diagram -> unlink
        return _unlink_value(pd.n_components())

    key = canonical_key(pd)
    if key in memo:
        return memo[key]

    switched = pd.switch_crossing(bad)
    smoothed = pd.resolve_crossing(bad, "0")  # oriented smoothing
    p_switch = _homfly(switched, memo)
    p_smooth = _homfly(smoothed, memo)

    if pd.crossings[bad].sign == 1:  # L+
        result = (LaurentPoly(1 / a**2, (a,)) * p_switch + LaurentPoly(z / a, (a, z)) * p_smooth)
    else:  # L-
        result = (LaurentPoly(a**2, (a,)) * p_switch - LaurentPoly(a * z, (a, z)) * p_smooth)
    result = result.canonical()
    memo[key] = result
    return result


def homfly_skein(diagram) -> LaurentPoly:
    """HOMFLY-PT polynomial ``P_K(a, z)`` via skein recursion."""
    pd = to_pd(diagram)
    return _homfly(pd, {})
