"""The sl(N) polynomial via the standard R-matrix on braid closures
(guide section 6.3, Route B), FLINT-backed.

``V = C^N`` with basis ``e_1, ..., e_N``.  The R-matrix (already including the
strand permutation, i.e. the braiding ``\\check R``) is

    R(e_i (x) e_j) =  q  e_i (x) e_i                         if i = j
                      e_j (x) e_i                            if i < j
                      e_j (x) e_i + (q - q^-1) e_i (x) e_j    if i > j

normalized so that the quantum dimension of ``V`` is ``[N]_q``.  A braid
``beta in B_n`` acts on ``V^{(x) n}``; the link invariant of its closure is the
**quantum trace**

    qtr(f) = sum over I  ( prod_k q^{N+1-2 i_k} )  <e_I, f e_I>,

so ``qtr(id_V) = [N]_q``.  A writhe-dependent framing factor (calibrated against
Route A and documented in :func:`sl_n_rmatrix`) turns this regular-isotopy
quantity into an ambient-isotopy invariant.

We represent vectors of ``V^{(x) n}`` sparsely as ``{basis_tuple: coefficient}``
with :class:`knots.algebra.fastpoly.QuLaurent` coefficients in ``q`` (R is
sparse: each basis vector maps to at most two terms), so braids on a few
strands with moderate ``N`` are fast.
"""

from __future__ import annotations

import itertools

import sympy as sp

from knots.algebra import laurent
from knots.algebra.fastpoly import QuLaurent, quantum_int_qu
from knots.algebra.laurent import LaurentPoly

q = laurent.q

_ONE = QuLaurent.one()
_Q = QuLaurent.monomial(1)
_QI = QuLaurent.monomial(-1)
_Z = QuLaurent.from_coeffs([-1, 0, 1], -1)  # q - q**-1
_MZ = -_Z


def _apply_R(a: int, b: int, inverse: bool):
    """R (or R^-1) on the pair (a, b); yields ``(coeff, (a', b'))`` terms."""
    if not inverse:
        if a == b:
            yield (_Q, (a, b))
        elif a < b:
            yield (_ONE, (b, a))
        else:  # a > b
            yield (_ONE, (b, a))
            yield (_Z, (a, b))
    else:
        if a == b:
            yield (_QI, (a, b))
        elif a < b:
            yield (_ONE, (b, a))
            yield (_MZ, (a, b))
        else:  # a > b
            yield (_ONE, (b, a))


def _apply_generator(vec: dict, gen: int) -> dict:
    """Apply braid generator ``gen`` (signed) to a sparse vector."""
    p = abs(gen) - 1  # acts on positions p, p+1
    inverse = gen < 0
    out: dict = {}
    for basis, coeff in vec.items():
        a, b = basis[p], basis[p + 1]
        for rc, (na, nb) in _apply_R(a, b, inverse):
            nb_tuple = basis[:p] + (na, nb) + basis[p + 2 :]
            acc = out.get(nb_tuple)
            s = coeff * rc if acc is None else acc + coeff * rc
            if s.is_zero():
                out.pop(nb_tuple, None)
            else:
                out[nb_tuple] = s
    return out


def _quantum_trace_fast(braid, N: int) -> QuLaurent:
    """``qtr(rho(beta))`` for ``beta`` a braid on ``n`` strands (no framing)."""
    n = braid.n_strands
    total = QuLaurent.zero()
    for basis in itertools.product(range(1, N + 1), repeat=n):
        vec = {basis: _ONE}
        for gen in braid.word:
            vec = _apply_generator(vec, gen)
        coeff = vec.get(basis)
        if coeff is None or coeff.is_zero():
            continue
        weight = sum(N + 1 - 2 * i for i in basis)
        total = total + QuLaurent.monomial(weight) * coeff
    return total


def quantum_trace_of_braid(braid, N: int) -> sp.Expr:
    """``qtr(rho(beta))`` as a sympy expression in ``q`` (public API)."""
    return _quantum_trace_fast(braid, N).to_sympy(q)


def sl_n_rmatrix(braid, N: int, *, normalized: bool = True) -> LaurentPoly:
    """The sl(N) polynomial of the closure of ``braid`` via the R-matrix.

    Framing convention (calibrated against Route A, guide section 6.3 step 4):
    the regular-isotopy quantum trace is multiplied by ``q**(-N*w)``, where ``w``
    is the writhe.  Note ``q**(-N*w) = a**(-w)`` under ``a = q**N``, exactly the
    HOMFLY framing factor -- so this matches Route A's normalization, whose
    unknot value is ``[N]_q``.  ``normalized=True`` divides by ``[N]_q`` so the
    unknot evaluates to ``1``.
    """
    w = braid.writhe()
    value = _quantum_trace_fast(braid, N) * QuLaurent.monomial(-N * w)
    if normalized:
        value = value.divexact(quantum_int_qu(N))
    return LaurentPoly(value.to_sympy(q), (q,))
