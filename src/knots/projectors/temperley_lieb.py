"""The Temperley-Lieb algebra TL_d (guide section 6.4), FLINT-backed.

A basis diagram of ``TL_d`` is a planar (non-crossing) perfect matching of ``d``
top points ``0..d-1`` and ``d`` bottom points ``d..2d-1``, stored as a *match
tuple* ``m`` with ``m[i] = j``, ``m[j] = i`` (an involution without fixed
points).  Multiplication stacks diagrams (the first on top), replacing each
closed loop by the ring's loop value.

Coefficients live in a pluggable :class:`TLRing` -- a field of univariate
rational functions (:class:`knots.algebra.fastpoly.QuRat`) together with its
loop value:

- :data:`RING_DELTA`: the field ``Q(delta)`` with loop value ``delta`` itself.
  The natural home of the Jones-Wenzl recursion (whose coefficients are
  ratios of Chebyshev polynomials in ``delta``).
- :data:`RING_A`: the field ``Q(A)`` with loop value
  ``delta = -A**2 - A**-2``.  The home of Kauffman-bracket representations
  (``sigma_i -> A . 1 + A**-1 . e_i``) and of cabled colored-Jones traces.

``TLElement`` is a ring-linear combination of basis diagrams, stored as
``{match_tuple: coefficient}``.
"""

from __future__ import annotations

from dataclasses import dataclass

from flint import fmpq_poly

from knots.algebra.fastpoly import QuRat

# A basis diagram: match tuple over points 0..2d-1 (0..d-1 top, d..2d-1 bottom).
Match = tuple[int, ...]


def identity_diagram(d: int) -> Match:
    return tuple(list(range(d, 2 * d)) + list(range(d)))


def cupcap_diagram(d: int, i: int) -> Match:
    """The TL generator ``e_i`` (0-indexed): a cup on top ``(i, i+1)`` and a
    cap on the bottom, identity on the other strands."""
    m = list(range(d, 2 * d)) + list(range(d))
    m[i], m[i + 1] = i + 1, i
    m[d + i], m[d + i + 1] = d + i + 1, d + i
    return tuple(m)


# ---------------------------------------------------------------------------
# diagram composition (stack `top` over `bot`, gluing top's bottom row to
# bot's top row) and loop counting
# ---------------------------------------------------------------------------

_compose_cache: dict[tuple[Match, Match], tuple[Match, int]] = {}


def compose_diagrams(top: Match, bot: Match) -> tuple[Match, int]:
    """Return ``(result_match, n_closed_loops)`` of the stacked diagram."""
    key = (top, bot)
    hit = _compose_cache.get(key)
    if hit is not None:
        return hit

    d = len(top) // 2
    res = [-1] * (2 * d)
    seen_mid = [False] * d

    def follow(in_top: bool, pt: int) -> int:
        """Walk from an endpoint to its partner; returns the result index."""
        while True:
            if in_top:
                j = top[pt]
                if j < d:
                    return j  # result top point j
                m = j - d
                seen_mid[m] = True
                in_top, pt = False, m
            else:
                j = bot[pt]
                if j >= d:
                    return j  # result bottom point (already d + strand)
                seen_mid[j] = True
                in_top, pt = True, d + j

    for i in range(d):
        if res[i] < 0:
            j = follow(True, i)
            res[i], res[j] = j, i
    for i in range(d, 2 * d):
        if res[i] < 0:
            j = follow(False, i)
            res[i], res[j] = j, i

    loops = 0
    for start in range(d):
        if seen_mid[start]:
            continue
        loops += 1
        m = start
        while True:
            seen_mid[m] = True
            m2 = bot[m]  # bot arc: stays in the middle row on a closed loop
            seen_mid[m2] = True
            m = top[d + m2] - d  # top arc back to the middle row
            if m == start:
                break

    out = (tuple(res), loops)
    _compose_cache[key] = out
    return out


def closure_loops(diagram: Match, d: int) -> int:
    """Number of loops when top ``i`` is joined to bottom ``i`` for all ``i``
    (the Markov-trace closure)."""
    seen = [False] * (2 * d)
    loops = 0
    for start in range(2 * d):
        if seen[start]:
            continue
        loops += 1
        p = start
        while not seen[p]:
            seen[p] = True
            q = diagram[p]
            seen[q] = True
            p = q + d if q < d else q - d  # closure arc
    return loops


# ---------------------------------------------------------------------------
# coefficient rings
# ---------------------------------------------------------------------------


class TLRing:
    """A coefficient field for TL_d: :class:`QuRat` values in one variable,
    plus the loop (circle) value ``delta`` expressed in that variable."""

    __slots__ = ("name", "loop", "_loop_powers")

    def __init__(self, name: str, loop: QuRat):
        self.name = name
        self.loop = loop
        self._loop_powers: list[QuRat] = [QuRat.one(), loop]

    def loop_power(self, k: int) -> QuRat:
        powers = self._loop_powers
        while len(powers) <= k:
            powers.append(powers[-1] * self.loop)
        return powers[k]

    def zero(self) -> QuRat:
        return QuRat.zero()

    def one(self) -> QuRat:
        return QuRat.one()

    def __repr__(self) -> str:
        return f"TLRing({self.name})"


#: Q(delta), loop value the variable delta itself.
RING_DELTA = TLRing("Q(delta)", QuRat.x())

#: Q(A), loop value delta = -A**2 - A**-2 = -(A**4 + 1)/A**2.
RING_A = TLRing("Q(A)", QuRat(fmpq_poly([-1, 0, 0, 0, -1]), fmpq_poly([0, 0, 1])))


# ---------------------------------------------------------------------------
# TL elements
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TLElement:
    d: int
    coeffs: dict  # Match -> QuRat
    ring: TLRing = RING_DELTA

    @classmethod
    def zero(cls, d: int, ring: TLRing = RING_DELTA) -> "TLElement":
        return cls(d, {}, ring)

    @classmethod
    def identity(cls, d: int, ring: TLRing = RING_DELTA) -> "TLElement":
        return cls(d, {identity_diagram(d): ring.one()}, ring)

    @classmethod
    def generator(cls, d: int, i: int, ring: TLRing = RING_DELTA) -> "TLElement":
        return cls(d, {cupcap_diagram(d, i): ring.one()}, ring)

    @classmethod
    def from_diagram(cls, d: int, diagram: Match, coeff=None, ring: TLRing = RING_DELTA) -> "TLElement":
        return cls(d, {diagram: coeff if coeff is not None else ring.one()}, ring)

    # -- linear structure ----------------------------------------------------
    def __add__(self, other: "TLElement") -> "TLElement":
        out = dict(self.coeffs)
        for diag, c in other.coeffs.items():
            acc = out.get(diag)
            s = c if acc is None else acc + c
            if s.is_zero():
                out.pop(diag, None)
            else:
                out[diag] = s
        return TLElement(self.d, out, self.ring)

    def __sub__(self, other: "TLElement") -> "TLElement":
        return self + other.scale(-1)

    def scale(self, factor) -> "TLElement":
        if isinstance(factor, int):
            if factor == 0:
                return TLElement.zero(self.d, self.ring)
            factor = QuRat.from_int(factor)
        return TLElement(
            self.d, {diag: c * factor for diag, c in self.coeffs.items()}, self.ring
        )

    # -- multiplication (self on top of other) ---------------------------------
    def __mul__(self, other):
        if not isinstance(other, TLElement):  # scalar
            return self.scale(other)
        if self.d != other.d:
            raise ValueError("TL dimension mismatch")
        ring = self.ring
        out: dict = {}
        for d1, c1 in self.coeffs.items():
            for d2, c2 in other.coeffs.items():
                prod, loops = compose_diagrams(d1, d2)
                c = c1 * c2
                if loops:
                    c = c * ring.loop_power(loops)
                acc = out.get(prod)
                s = c if acc is None else acc + c
                if s.is_zero():
                    out.pop(prod, None)
                else:
                    out[prod] = s
        return TLElement(self.d, out, ring)

    __rmul__ = scale

    # -- trace / predicates ----------------------------------------------------
    def closure_value(self) -> QuRat:
        """Markov trace: connect top ``i`` to bottom ``i`` for all ``i``; each
        diagram contributes ``coeff * delta**(#loops)``."""
        total = self.ring.zero()
        for diag, c in self.coeffs.items():
            total = total + c * self.ring.loop_power(closure_loops(diag, self.d))
        return total

    def is_zero(self) -> bool:
        return all(c.is_zero() for c in self.coeffs.values())
