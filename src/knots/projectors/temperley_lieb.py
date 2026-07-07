"""The Temperley-Lieb algebra TL_d over the Kauffman bracket (guide section 6.4).

A basis diagram of ``TL_d`` is a planar (non-crossing) perfect matching of ``d``
top points ``0..d-1`` and ``d`` bottom points ``d..2d-1``.  Multiplication stacks
diagrams (the first on top), replacing each resulting closed loop by the loop
value ``delta = -A**2 - A**-2``.  ``TLElement`` is a ``ℚ(A)``-linear combination
of basis diagrams, stored as ``{diagram: coefficient}``.
"""

from __future__ import annotations

from dataclasses import dataclass

import sympy as sp

from knots.algebra import laurent

A = laurent.A
# Internal loop value as a *single symbol* ``d`` (= -A**2 - A**-2).  Working in
# one variable keeps TL / Jones-Wenzl coefficient arithmetic fast (polynomial /
# rational in ``d``); callers substitute ``d -> DELTA_IN_A`` at the very end.
DELTA = sp.Symbol("delta_", real=True)
DELTA_IN_A = -A**2 - A ** (-2)

# A basis diagram is a frozenset of frozenset({x, y}) arcs over points 0..2d-1
# (0..d-1 = top, d..2d-1 = bottom).
Diagram = frozenset


def identity_diagram(d: int) -> Diagram:
    return frozenset(frozenset((i, i + d)) for i in range(d))


def cupcap_diagram(d: int, i: int) -> Diagram:
    """The TL generator ``e_i`` (0-indexed): a cup on top ``(i, i+1)`` and a cap
    on the bottom, identity on the other strands."""
    arcs = [frozenset((i, i + 1)), frozenset((i + d, i + 1 + d))]
    for j in range(d):
        if j not in (i, i + 1):
            arcs.append(frozenset((j, j + d)))
    return frozenset(arcs)


@dataclass(frozen=True)
class TLElement:
    d: int
    coeffs: dict  # Diagram -> sympy Expr in A

    @classmethod
    def zero(cls, d: int) -> "TLElement":
        return cls(d, {})

    @classmethod
    def identity(cls, d: int) -> "TLElement":
        return cls(d, {identity_diagram(d): sp.Integer(1)})

    @classmethod
    def generator(cls, d: int, i: int) -> "TLElement":
        return cls(d, {cupcap_diagram(d, i): sp.Integer(1)})

    @classmethod
    def from_diagram(cls, d: int, diagram: Diagram, coeff=1) -> "TLElement":
        return cls(d, {diagram: sp.sympify(coeff)})

    def _add_term(self, store: dict, diagram: Diagram, coeff) -> None:
        store[diagram] = sp.expand(store.get(diagram, 0) + coeff)
        if store[diagram] == 0:
            del store[diagram]

    def __add__(self, other: "TLElement") -> "TLElement":
        out = dict(self.coeffs)
        for diag, c in other.coeffs.items():
            self._add_term(out, diag, c)
        return TLElement(self.d, out)

    def __sub__(self, other: "TLElement") -> "TLElement":
        return self + (other * sp.Integer(-1))

    def scale(self, factor) -> "TLElement":
        factor = sp.sympify(factor)
        return TLElement(self.d, {diag: sp.expand(c * factor) for diag, c in self.coeffs.items()})

    def __mul__(self, other):
        if not isinstance(other, TLElement):  # scalar
            return self.scale(other)
        if self.d != other.d:
            raise ValueError("TL dimension mismatch")
        out: dict = {}
        for d1, c1 in self.coeffs.items():
            for d2, c2 in other.coeffs.items():
                prod, loops = _compose(d1, d2, self.d)
                self._add_term(out, prod, c1 * c2 * DELTA**loops)
        return TLElement(self.d, out)

    __rmul__ = scale

    def closure_value(self) -> sp.Expr:
        """Markov trace: connect top ``i`` to bottom ``i`` for all ``i`` and
        return ``delta**(#loops)`` summed with coefficients."""
        total = sp.Integer(0)
        for diag, c in self.coeffs.items():
            total += c * DELTA ** _closure_loops(diag, self.d)
        return sp.expand(total)


def _neighbors(diagram: Diagram) -> dict:
    nb: dict = {}
    for arc in diagram:
        x, y = tuple(arc)
        nb.setdefault(x, []).append(y)
        nb.setdefault(y, []).append(x)
    return nb


def _compose(top: Diagram, bot: Diagram, d: int):
    """Stack ``top`` over ``bot``: glue top's bottom row to bot's top row.

    Nodes: ('t', i) top of result, ('m', i) glued middle, ('b', i) bottom of
    result.  Returns ``(result_diagram, n_closed_loops)``.
    """
    adj: dict = {}

    def link(u, v):
        adj.setdefault(u, []).append(v)
        adj.setdefault(v, []).append(u)

    for arc in top:
        x, y = tuple(arc)
        link(("t", x) if x < d else ("m", x - d), ("t", y) if y < d else ("m", y - d))
    for arc in bot:
        x, y = tuple(arc)
        link(("m", x) if x < d else ("b", x - d), ("m", y) if y < d else ("b", y - d))

    endpoints = [("t", i) for i in range(d)] + [("b", i) for i in range(d)]
    visited = set()
    result_arcs = []

    def to_point(node):
        kind, i = node
        return i if kind == "t" else i + d  # 't'->top index, 'b'->bottom index

    for ep in endpoints:
        if ep in visited:
            continue
        # walk the path from this endpoint to the other endpoint
        prev, cur = None, ep
        visited.add(cur)
        while True:
            nbrs = list(adj.get(cur, []))
            if prev is not None and prev in nbrs:
                nbrs.remove(prev)
            nxt = nbrs[0]
            visited.add(nxt)
            if nxt[0] in ("t", "b"):
                result_arcs.append(frozenset((to_point(ep), to_point(nxt))))
                break
            prev, cur = cur, nxt

    # closed loops: middle nodes not yet visited form cycles
    loops = 0
    all_mid = {("m", i) for i in range(d)}
    for node in all_mid:
        if node in visited:
            continue
        # traverse the cycle
        loops += 1
        prev, cur = None, node
        visited.add(cur)
        while True:
            nbrs = list(adj.get(cur, []))
            if prev is not None and prev in nbrs:
                nbrs.remove(prev)
            nxt = nbrs[0]
            if nxt in visited:
                break
            visited.add(nxt)
            prev, cur = cur, nxt
    return frozenset(result_arcs), loops


def _closure_loops(diagram: Diagram, d: int) -> int:
    """Number of loops when top i is joined to bottom i for all i."""
    adj: dict = {}

    def link(u, v):
        adj.setdefault(u, []).append(v)
        adj.setdefault(v, []).append(u)

    for arc in diagram:
        x, y = tuple(arc)
        link(x, y)
    for i in range(d):
        link(i, i + d)  # closure arc top i -- bottom i

    visited = set()
    loops = 0
    for start in range(2 * d):
        if start in visited:
            continue
        loops += 1
        prev, cur = None, start
        visited.add(cur)
        while True:
            nbrs = list(adj[cur])
            if prev is not None and prev in nbrs:
                nbrs.remove(prev)
            nxt = nbrs[0]
            if nxt in visited:
                break
            visited.add(nxt)
            prev, cur = cur, nxt
    return loops
