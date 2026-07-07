"""The Kauffman bracket (guide section 6.1), FLINT-backed.

    <K>(A) = sum over states s in {A, B}^n of  A^(#A - #B) * delta^(loops(s) - 1)

with the loop value ``delta = -A**2 - A**-2`` (so a single circle gives ``1``).
The "A" smoothing of a crossing is the planar pairing ``X`` of legs ``{0-1, 2-3}``
(see :mod:`knots.diagrams.pd`); for a positive crossing this coincides with the
oriented smoothing -- the convention pinned by the trefoil test.

Two engines, identical output:

- **braid input**: the Temperley-Lieb transfer matrix.  Map the braid into
  ``TL_n`` over ``Q(A)`` via ``sigma_i -> A . 1 + A**-1 . e_i`` and take the
  Markov trace; this is polynomial in the word length (no ``2**n`` state sum),
  so long braids are cheap.
- **PD input**: the state sum, accumulated as an integer histogram over
  ``(#A - #B, loops)`` and assembled into a FLINT Laurent polynomial at the
  end.
"""

from __future__ import annotations

import itertools

from knots.algebra.fastpoly import QuLaurent
from knots.algebra.laurent import A, LaurentPoly
from knots.diagrams import to_pd
from knots.diagrams.braid import BraidWord
from knots.diagrams.pd import PDCode

# delta = -A**2 - A**-2 as a Laurent polynomial in A
_DELTA_A = QuLaurent.from_coeffs([-1, 0, 0, 0, -1], -2)


def _delta_pow(k: int, _cache: list[QuLaurent] = [QuLaurent.one()]) -> QuLaurent:
    while len(_cache) <= k:
        _cache.append(_cache[-1] * _DELTA_A)
    return _cache[k]


def _bracket_pd(pd: PDCode) -> QuLaurent:
    n = pd.n_crossings
    hist: dict[tuple[int, int], int] = {}
    for state in itertools.product(("A", "B"), repeat=n):
        n_a = state.count("A")
        key = (2 * n_a - n, pd.state_loops(state))
        hist[key] = hist.get(key, 0) + 1
    total = QuLaurent.zero()
    for (k, loops), count in hist.items():
        total = total + QuLaurent.monomial(k, count) * _delta_pow(loops - 1)
    return total


def _bracket_braid(braid: BraidWord) -> QuLaurent:
    from knots.invariants.colored_jones import _bracket_generator
    from knots.projectors.temperley_lieb import RING_A, TLElement

    d = braid.n_strands
    S = TLElement.identity(d, RING_A)
    for g in braid.word:
        S = S * _bracket_generator(d, g)
    # the Markov closure counts every circle; the bracket normalizes one away
    return (S.closure_value() / RING_A.loop).as_laurent()


def kauffman_bracket_fast(diagram) -> QuLaurent:
    """Kauffman bracket ``<K>(A)`` as a FLINT Laurent polynomial in ``A``."""
    if isinstance(diagram, str):
        diagram = BraidWord.parse(diagram)
    if isinstance(diagram, BraidWord):
        return _bracket_braid(diagram)
    return _bracket_pd(to_pd(diagram))


def kauffman_bracket(diagram) -> LaurentPoly:
    """Kauffman bracket ``<K>(A)`` of a link diagram (regular-isotopy invariant)."""
    return LaurentPoly(kauffman_bracket_fast(diagram).to_sympy(A), (A,))
