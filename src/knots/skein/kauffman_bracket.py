"""The Kauffman bracket via the state sum (guide section 6.1).

    <K>(A) = sum over states s in {A, B}^n of  A^(#A - #B) * delta^(loops(s) - 1)

with the loop value ``delta = -A**2 - A**-2`` (so a single circle gives ``1``).
The "A" smoothing of a crossing is the planar pairing ``X`` of legs ``{0-1, 2-3}``
(see :mod:`knots.diagrams.pd`); for a positive crossing this coincides with the
oriented smoothing -- the convention pinned by the trefoil test.
"""

from __future__ import annotations

import itertools

import sympy as sp

from knots.algebra.laurent import A, LaurentPoly
from knots.diagrams import to_pd


def kauffman_bracket(diagram) -> LaurentPoly:
    """Kauffman bracket ``<K>(A)`` of a link diagram (regular-isotopy invariant)."""
    pd = to_pd(diagram)
    n = pd.n_crossings
    delta = -A**2 - A ** (-2)
    total = sp.Integer(0)
    for state in itertools.product(("A", "B"), repeat=n):
        n_a = state.count("A")
        n_b = n - n_a
        loops = pd.state_loops(state)
        total += A ** (n_a - n_b) * delta ** (loops - 1)
    return LaurentPoly(sp.expand(total), (A,)).canonical()
