"""Oriented traversal of a PD diagram and the descending-diagram strategy.

Shared by the skein-recursion invariants (HOMFLY, Kauffman F).  A *descending*
diagram -- one in which, traversing each component from a basepoint, every
crossing is first met on the strand we keep on top -- is always an unlink.  The
recursion repeatedly switches the first crossing met "the wrong way" (reducing
the number of such crossings) and smooths it (reducing the crossing count),
terminating at an unlink whose value is known.

Orientation/leg conventions follow :mod:`knots.diagrams.pd`:

    under-strand  a -> c   (legs 0 -> 2)
    over-strand   d -> b   if sign = +1   (legs 3 -> 1)
                  b -> d   if sign = -1   (legs 1 -> 3)
"""

from __future__ import annotations

from knots.diagrams.pd import PDCode


def _in_partner(sign: int) -> dict[int, int]:
    """Map each *in*-leg position to the *out*-leg the strand exits."""
    return {0: 2, 3: 1} if sign == 1 else {0: 2, 1: 3}


def _is_in_leg(sign: int, pos: int) -> bool:
    return pos in ((0, 3) if sign == 1 else (0, 1))


def _under_first_visit(pos: int) -> bool:
    """True if this leg lies on the under-strand (positions 0, 2)."""
    return pos in (0, 2)


def _label_legs(pd: PDCode) -> dict[int, list[tuple[int, int]]]:
    out: dict[int, list[tuple[int, int]]] = {}
    for ci, c in enumerate(pd.crossings):
        for pos, lab in enumerate(c.legs):
            out.setdefault(lab, []).append((ci, pos))
    return out


def _next_in_leg(pd: PDCode, label_legs, out_leg: tuple[int, int]) -> tuple[int, int]:
    """Follow the arc leaving ``out_leg`` to the in-leg it connects to."""
    ci, pos = out_leg
    label = pd.crossings[ci].legs[pos]
    for leg in label_legs[label]:
        if leg != out_leg:
            return leg
    # a self-arc (kink): the arc returns to the same crossing's other leg
    return out_leg


def trace_components(pd: PDCode) -> list[list[tuple[int, int]]]:
    """Return the components as ordered lists of visited *in*-legs.

    Components are ordered by their smallest arc label; each starts at its
    smallest-labelled in-leg (a deterministic, relabel-stable choice)."""
    label_legs = _label_legs(pd)
    in_legs = [
        (ci, pos)
        for ci, c in enumerate(pd.crossings)
        for pos in range(4)
        if _is_in_leg(c.sign, pos)
    ]
    visited: set[tuple[int, int]] = set()
    components: list[list[tuple[int, int]]] = []

    # canonical start order: by the arc label at the in-leg
    def leg_label(leg):
        ci, pos = leg
        return pd.crossings[ci].legs[pos]

    for start in sorted(in_legs, key=leg_label):
        if start in visited:
            continue
        comp: list[tuple[int, int]] = []
        cur = start
        while cur not in visited:
            visited.add(cur)
            comp.append(cur)
            ci, pos = cur
            out_pos = _in_partner(pd.crossings[ci].sign)[pos]
            cur = _next_in_leg(pd, label_legs, (ci, out_pos))
        components.append(comp)
    return components


def first_bad_crossing(pd: PDCode) -> int | None:
    """Index of the first crossing met on its *under*-strand at first visit
    (traversal order), or ``None`` if the diagram is descending."""
    seen: set[int] = set()
    for comp in trace_components(pd):
        for ci, pos in comp:
            if ci not in seen:
                seen.add(ci)
                if _under_first_visit(pos):
                    return ci
    return None


def is_descending(pd: PDCode) -> bool:
    return first_bad_crossing(pd) is None


def canonical_key(pd: PDCode):
    """A relabel-stable key for memoization."""
    label_legs = _label_legs(pd)
    relabel: dict[int, int] = {}
    nxt = 1
    for comp in trace_components(pd):
        for ci, pos in comp:
            out_pos = _in_partner(pd.crossings[ci].sign)[pos]
            lab = pd.crossings[ci].legs[out_pos]
            if lab not in relabel:
                relabel[lab] = nxt
                nxt += 1
            in_lab = pd.crossings[ci].legs[pos]
            if in_lab not in relabel:
                relabel[in_lab] = nxt
                nxt += 1
    crossings = tuple(
        sorted(
            (relabel.get(c.a, 0), relabel.get(c.b, 0), relabel.get(c.c, 0), relabel.get(c.d, 0), c.sign)
            for c in pd.crossings
        )
    )
    return (crossings, pd.n_free_loops)
