"""Planar-diagram (PD) codes (guide section 5.4).

A PD code is a list of crossings, each a 4-tuple of arc labels.  We use the
KnotInfo / KnotAtlas angular convention together with an **explicit sign** per
crossing, which makes the object fully self-describing (no reliance on a global
edge-numbering convention).

Canonical crossing convention (the "compass" model)
----------------------------------------------------
For ``Crossing(a, b, c, d, sign)`` the four legs are listed **counterclockwise**
starting from the incoming under-strand:

    index 0 = a = under-in        index 2 = c = under-out
    index 1 = b   (over leg)      index 3 = d   (over leg)

so the under-strand passes straight through ``a -> c`` (legs 0 and 2, opposite)
and the over-strand connects legs 1 and 3.  Orientation of the over-strand is
fixed by the sign:

    sign = +1  :  over-strand oriented d -> b   (d in at 3, b out at 1)
    sign = -1  :  over-strand oriented b -> d   (b in at 1, d out at 3)

(One checks ``sign = sign(over_dir x under_dir)`` in the plane.)

Smoothings of a crossing are the two planar pairings of its legs:

    "A"  smoothing  ->  pair legs {0-1, 2-3}     (call it X)
    "B"  smoothing  ->  pair legs {1-2, 3-0}     (call it Y)

The oriented (Seifert) smoothing "0" joins in-legs to out-legs; it equals X for
a positive crossing and Y for a negative one.  The disoriented smoothing "oo" is
the other.  (For a positive crossing the Kauffman A-smoothing coincides with the
oriented smoothing -- this is the convention pinned by the trefoil test.)
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Iterable

# Leg-index pairings for the two planar smoothings.
_X_PAIRS = ((0, 1), (2, 3))  # "A"
_Y_PAIRS = ((1, 2), (3, 0))  # "B"


@dataclass(frozen=True)
class Crossing:
    """One crossing, four arc labels CCW from the incoming under-strand."""

    a: int
    b: int
    c: int
    d: int
    sign: int  # +1 or -1

    @property
    def legs(self) -> tuple[int, int, int, int]:
        return (self.a, self.b, self.c, self.d)

    def label(self, leg_index: int) -> int:
        return self.legs[leg_index]

    def with_labels(self, mapping) -> "Crossing":
        f = (lambda x: mapping(x)) if callable(mapping) else (lambda x: mapping.get(x, x))
        return Crossing(f(self.a), f(self.b), f(self.c), f(self.d), self.sign)

    def switched(self) -> "Crossing":
        """The same geometric crossing with over/under swapped (mirror at this
        crossing only); the sign flips.  Returns canonical form (under at legs
        0, 2).  This is an involution."""
        if self.sign == 1:
            # over d->b becomes the new under; cyclic rotate (a,b,c,d)->(d,a,b,c)
            return Crossing(self.d, self.a, self.b, self.c, -1)
        else:
            return Crossing(self.b, self.c, self.d, self.a, +1)


def _pairing(kind: str, sign: int) -> tuple[tuple[int, int], tuple[int, int]]:
    """Leg-index pairing for a resolution ``kind`` at a crossing of given sign."""
    if kind in ("A", "X"):
        return _X_PAIRS
    if kind in ("B", "Y"):
        return _Y_PAIRS
    if kind in ("0", "oriented"):
        return _X_PAIRS if sign == 1 else _Y_PAIRS
    if kind in ("oo", "inf", "disoriented", "∞"):
        return _Y_PAIRS if sign == 1 else _X_PAIRS
    raise ValueError(f"unknown resolution kind {kind!r}")


class _UnionFind:
    def __init__(self) -> None:
        self.parent: dict = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        root = x
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[x] != root:
            self.parent[x], x = root, self.parent[x]
        return root

    def union(self, x, y) -> bool:
        """Union; return True if x and y were already in the same set."""
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return True
        self.parent[ry] = rx
        return False


@dataclass(frozen=True)
class PDCode:
    """A link diagram as a tuple of crossings, plus a count of crossing-free
    circles (``n_free_loops``) -- the latter accumulates as crossings are
    smoothed away."""

    crossings: tuple[Crossing, ...]
    n_edges: int = 0
    n_free_loops: int = 0

    def __post_init__(self) -> None:
        if self.n_edges == 0 and self.crossings:
            labels = {x for c in self.crossings for x in c.legs}
            object.__setattr__(self, "n_edges", len(labels))

    # -- basic invariants ---------------------------------------------------
    @property
    def n_crossings(self) -> int:
        return len(self.crossings)

    def writhe(self) -> int:
        return sum(c.sign for c in self.crossings)

    def _leg_unionfind(self, *, pass_through: bool) -> _UnionFind:
        uf = _UnionFind()
        # arcs: legs sharing a label are connected
        by_label: dict[int, list[tuple[int, int]]] = {}
        for ci, c in enumerate(self.crossings):
            for li, lab in enumerate(c.legs):
                by_label.setdefault(lab, []).append((ci, li))
        for legs in by_label.values():
            for k in range(1, len(legs)):
                uf.union(legs[0], legs[k])
        if pass_through:
            # each crossing: strand goes straight through (under 0-2, over 1-3)
            for ci in range(self.n_crossings):
                uf.union((ci, 0), (ci, 2))
                uf.union((ci, 1), (ci, 3))
        return uf

    def n_components(self) -> int:
        """Number of link components of the (closed) diagram."""
        if self.n_crossings == 0:
            return self.n_free_loops
        uf = self._leg_unionfind(pass_through=True)
        roots = {uf.find((ci, li)) for ci in range(self.n_crossings) for li in range(4)}
        return len(roots) + self.n_free_loops

    def n_circles(self) -> int:
        """Number of circles of a crossing-free diagram."""
        if self.n_crossings != 0:
            raise ValueError("n_circles requires a crossing-free diagram")
        return self.n_free_loops

    # -- resolutions --------------------------------------------------------
    def resolve_crossing(self, idx: int, kind: str) -> "PDCode":
        """Smooth crossing ``idx`` by ``kind`` in {'A','B','0','oo'}; return a
        new ``PDCode`` with that crossing removed, arcs merged, and any closed
        circle counted in ``n_free_loops``."""
        cr = self.crossings[idx]
        pairs = _pairing(kind, cr.sign)
        relabel: dict[int, int] = {}

        def find(x: int) -> int:
            while x in relabel:
                x = relabel[x]
            return x

        new_free = self.n_free_loops
        for i, j in pairs:
            li, lj = find(cr.label(i)), find(cr.label(j))
            if li == lj:
                new_free += 1
            else:
                relabel[lj] = li

        new_crossings = tuple(
            c.with_labels(find)
            for n, c in enumerate(self.crossings)
            if n != idx
        )
        return PDCode(new_crossings, n_free_loops=new_free)

    @classmethod
    def from_knotatlas(cls, pd_list) -> "PDCode":
        """Build a ``PDCode`` from a KnotInfo / KnotAtlas PD code, a list of
        4-tuples ``X[a, b, c, d]`` (``a`` = incoming under, ``c`` = outgoing
        under, ``b, d`` = over), with edges numbered consecutively along the
        orientation.

        The crossing sign is derived from that numbering: the over-strand's two
        arcs are consecutive, and ``sign = +1`` iff the over-strand is oriented
        ``d -> b`` (i.e. ``b`` is the successor of ``d``), else ``-1``.  This
        matches the compass convention of this module (over legs at 1, 3).

        This assumes a single, consecutively-numbered orientation (true for any
        knot, and for links whose components are numbered consecutively).  If a
        crossing's over-arcs are not consecutive (which can happen at a
        component boundary of an unusually-numbered multi-component PD code) the
        sign is genuinely ambiguous from labels alone and a ``ValueError`` is
        raised -- pass such a link as a braid word instead.
        """
        pd_list = [tuple(int(x) for x in row) for row in pd_list]
        max_label = max(x for row in pd_list for x in row)

        def succ(x: int) -> int:
            return x % max_label + 1

        crossings = []
        for a, b, c, d in pd_list:
            if succ(d) == b:        # over-strand d -> b
                sign = +1
            elif succ(b) == d:      # over-strand b -> d
                sign = -1
            else:
                raise ValueError(
                    f"cannot infer the sign of crossing X[{a},{b},{c},{d}] from the PD "
                    "numbering (over-arcs are not consecutive); supply this link as a "
                    "braid word instead."
                )
            crossings.append(Crossing(a, b, c, d, sign))
        return cls(tuple(crossings))

    def switch_crossing(self, idx: int) -> "PDCode":
        """Flip the over/under at crossing ``idx`` (sign flips)."""
        new = list(self.crossings)
        new[idx] = new[idx].switched()
        return PDCode(tuple(new), n_edges=self.n_edges, n_free_loops=self.n_free_loops)

    def mirror(self) -> "PDCode":
        """Mirror image: switch every crossing."""
        return PDCode(
            tuple(c.switched() for c in self.crossings),
            n_edges=self.n_edges,
            n_free_loops=self.n_free_loops,
        )

    # -- state-sum loop counting (for the Kauffman bracket / web building) --
    def state_loops(self, kinds: Iterable[str]) -> int:
        """Number of circles after smoothing *every* crossing by the given
        ``kinds`` (one resolution string per crossing)."""
        kinds = list(kinds)
        if len(kinds) != self.n_crossings:
            raise ValueError("need one resolution per crossing")
        uf = self._leg_unionfind(pass_through=False)
        for ci, (c, kind) in enumerate(zip(self.crossings, kinds)):
            for i, j in _pairing(kind, c.sign):
                uf.union((ci, i), (ci, j))
        roots = {uf.find((ci, li)) for ci in range(self.n_crossings) for li in range(4)}
        return len(roots) + self.n_free_loops

    # -- presentation -------------------------------------------------------
    def to_knotatlas(self) -> list[list[int]]:
        return [[c.a, c.b, c.c, c.d] for c in self.crossings]

    def __repr__(self) -> str:
        body = ", ".join(f"X[{c.a},{c.b},{c.c},{c.d}]{'+' if c.sign>0 else '-'}" for c in self.crossings)
        extra = f", free={self.n_free_loops}" if self.n_free_loops else ""
        return f"PDCode([{body}]{extra})"
