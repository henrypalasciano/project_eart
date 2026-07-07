"""The sl(N) polynomial via the standard R-matrix on braid closures
(guide section 6.3, Route B).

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
(R is sparse: each basis vector maps to at most two terms), so braids on a few
strands with ``N <= 4`` are fast.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly

q = laurent.q
_Z = q - 1 / q  # q - q^-1


def _apply_R(a: int, b: int, inverse: bool):
    """R (or R^-1) on the pair (a, b); yields ``(coeff, (a', b'))`` terms."""
    if not inverse:
        if a == b:
            yield (q, (a, b))
        elif a < b:
            yield (sp.Integer(1), (b, a))
        else:  # a > b
            yield (sp.Integer(1), (b, a))
            yield (_Z, (a, b))
    else:
        if a == b:
            yield (1 / q, (a, b))
        elif a < b:
            yield (sp.Integer(1), (b, a))
            yield (-_Z, (a, b))
        else:  # a > b
            yield (sp.Integer(1), (b, a))


def _apply_generator(vec: dict, gen: int, N: int) -> dict:
    """Apply braid generator ``gen`` (signed) to a sparse vector."""
    p = abs(gen) - 1  # acts on positions p, p+1
    inverse = gen < 0
    out: dict = {}
    for basis, coeff in vec.items():
        a, b = basis[p], basis[p + 1]
        for rc, (na, nb) in _apply_R(a, b, inverse):
            nb_tuple = basis[:p] + (na, nb) + basis[p + 2 :]
            out[nb_tuple] = sp.expand(out.get(nb_tuple, 0) + coeff * rc)
    return {k: v for k, v in out.items() if v != 0}


def quantum_trace_of_braid(braid, N: int) -> sp.Expr:
    """``qtr(rho(beta))`` for ``beta`` a braid on ``n`` strands (no framing)."""
    import itertools

    n = braid.n_strands
    total = sp.Integer(0)
    for basis in itertools.product(range(1, N + 1), repeat=n):
        vec = {basis: sp.Integer(1)}
        for gen in braid.word:
            vec = _apply_generator(vec, gen, N)
        coeff = vec.get(basis, 0)
        if coeff == 0:
            continue
        weight = sp.prod([q ** (N + 1 - 2 * i) for i in basis])
        total += weight * coeff
    return sp.expand(total)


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
    raw = quantum_trace_of_braid(braid, N)
    framing = q ** (-N * w)
    value = LaurentPoly(sp.expand(framing * raw), (q,)).canonical()
    if normalized:
        from knots.algebra.quantum import quantum_int

        value = (value / quantum_int(N, q)).canonical()
    return value
