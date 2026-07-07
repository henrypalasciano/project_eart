"""Explicit sl(N) R-matrix on ``V (x) V`` and its sanity checks (guide 6.3).

The sparse action in :mod:`knots.rmatrix.sl_n` is what the quantum trace uses;
this module builds the dense ``N**2 x N**2`` matrix so that the R-matrix
identities (``R R^-1 = I``, the Yang-Baxter equation) can be checked directly.
Basis ordering: ``e_i (x) e_j`` indexed by ``(i-1)*N + (j-1)`` for ``i, j`` in
``1..N``.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent

q = laurent.q


def R_matrix(N: int, inverse: bool = False) -> sp.Matrix:
    """The braiding ``\\check R`` (or its inverse) on ``V (x) V``, ``V = C^N``."""
    from knots.rmatrix.sl_n import _apply_R

    M = sp.zeros(N * N, N * N)
    for i in range(1, N + 1):
        for j in range(1, N + 1):
            col = (i - 1) * N + (j - 1)
            for coeff, (a, b) in _apply_R(i, j, inverse):
                row = (a - 1) * N + (b - 1)
                M[row, col] += coeff.to_sympy(q)
    return sp.expand(M)


def _embed(M2: sp.Matrix, pos: int, n: int, N: int) -> sp.Matrix:
    """Embed a ``V (x) V`` operator at strands ``pos, pos+1`` of ``V^{(x) n}``."""
    left = sp.eye(N**pos)
    right = sp.eye(N ** (n - pos - 2))
    return sp.expand(sp.kronecker_product(sp.kronecker_product(left, M2), right))


def yang_baxter_holds(N: int) -> bool:
    """Check ``(R (x) I)(I (x) R)(R (x) I) = (I (x) R)(R (x) I)(I (x) R)`` on
    ``V^{(x) 3}``."""
    R = R_matrix(N)
    R01 = _embed(R, 0, 3, N)
    R12 = _embed(R, 1, 3, N)
    lhs = sp.expand(R01 * R12 * R01)
    rhs = sp.expand(R12 * R01 * R12)
    return sp.simplify(lhs - rhs) == sp.zeros(N**3, N**3)


def r_inverse_holds(N: int) -> bool:
    R = R_matrix(N)
    Ri = R_matrix(N, inverse=True)
    return sp.expand(R * Ri) == sp.eye(N * N)
