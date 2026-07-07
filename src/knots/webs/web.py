"""MOY webs: planar trivalent graphs with edges labelled 1 or 2 (guide 5.6).

For HOMFLY only the labels 1 and 2 occur.  Each trivalent vertex is of type
``(1, 1, 2)`` -- two 1-edges and one 2-edge -- implementing a wedge map
``V (x) V -> Lambda^2 V`` (or its dual).  We store the web by its *ports*:

    vert_one[v] = (p, p')   the two label-1 ports of vertex v
    vert_two[v] = p''       the label-2 port of vertex v
    link1[p]    = q          1-edges as an involutive matching on label-1 ports
    link2[p]    = q          2-edges as an involutive matching on label-2 ports
    circles_1, circles_2     counts of bare (vertex-free) 1- and 2-circles

This is exactly the data a closed sl_N web reduces on: a graph in which every
vertex has degree-2 in label-1 edges and degree-1 in label-2 edges.

``build_state_web`` turns a PD code together with a choice of ``I`` (identity =
oriented smoothing) or ``H`` (the H-web) at each crossing into such a closed web.
For a braid crossing the oriented smoothing is the identity 2-tangle, and ``H``
is the disoriented smoothing routed through a 2-edge between two new trivalent
vertices.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from knots.diagrams.pd import PDCode, _pairing


@dataclass
class Web:
    vert_one: dict[int, tuple[int, int]] = field(default_factory=dict)
    vert_two: dict[int, int] = field(default_factory=dict)
    port_vert: dict[int, int] = field(default_factory=dict)
    link1: dict[int, int] = field(default_factory=dict)
    link2: dict[int, int] = field(default_factory=dict)
    circles_1: int = 0
    circles_2: int = 0

    @property
    def vertices(self) -> list[int]:
        return list(self.vert_one.keys())

    def is_vertexless(self) -> bool:
        return not self.vert_one


class _UF:
    def __init__(self):
        self.p: dict = {}

    def find(self, x):
        self.p.setdefault(x, x)
        r = x
        while self.p[r] != r:
            r = self.p[r]
        while self.p[x] != r:
            self.p[x], x = r, self.p[x]
        return r

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx != ry:
            self.p[ry] = rx


def build_state_web(pd: PDCode, state: tuple[str, ...]) -> Web:
    """Build the closed web for a state assigning ``'I'`` or ``'H'`` to each
    crossing of ``pd``."""
    uf = _UF()

    # 1) arcs: legs sharing a label are 1-connected
    by_label: dict[int, list[tuple[int, int]]] = {}
    for ci, c in enumerate(pd.crossings):
        for pos, lab in enumerate(c.legs):
            by_label.setdefault(lab, []).append((ci, pos))
    for legs in by_label.values():
        for k in range(1, len(legs)):
            uf.union(legs[0], legs[k])

    web = Web(circles_1=pd.n_free_loops)
    next_port = 0

    def new_port(vid: int) -> int:
        nonlocal next_port
        p = next_port
        next_port += 1
        web.port_vert[p] = vid
        return p

    next_vid = 0
    one_ports: list[int] = []  # label-1 ports created (to resolve via UF)

    for ci, (c, choice) in enumerate(zip(pd.crossings, state)):
        pairs = _pairing("0" if choice == "I" else "oo", c.sign)
        if choice == "I":
            # oriented smoothing: directly join each leg-pair (1-strands)
            for i, j in pairs:
                uf.union((ci, i), (ci, j))
        else:  # H: two trivalent vertices joined by a 2-edge
            vtop, vbot = next_vid, next_vid + 1
            next_vid += 2
            tp1, tp2, tp3 = new_port(vtop), new_port(vtop), new_port(vtop)
            bp1, bp2, bp3 = new_port(vbot), new_port(vbot), new_port(vbot)
            web.vert_one[vtop] = (tp1, tp2)
            web.vert_two[vtop] = tp3
            web.vert_one[vbot] = (bp1, bp2)
            web.vert_two[vbot] = bp3
            one_ports += [tp1, tp2, bp1, bp2]
            # attach the two legs of pair 0 to vtop, pair 1 to vbot
            (i0, j0), (i1, j1) = pairs
            uf.union((ci, i0), tp1)
            uf.union((ci, j0), tp2)
            uf.union((ci, i1), bp1)
            uf.union((ci, j1), bp2)
            # the 2-edge between the two vertices
            web.link2[tp3] = bp3
            web.link2[bp3] = tp3

    # 2) resolve 1-strands: each union class becomes either a 1-edge (2 ports)
    #    or a bare 1-circle (0 ports).
    leg_class_ports: dict[int, list[int]] = {}
    for legs in by_label.values():
        for leg in legs:
            leg_class_ports.setdefault(uf.find(leg), [])
    for p in one_ports:
        leg_class_ports.setdefault(uf.find(p), []).append(p)

    for root, ports in leg_class_ports.items():
        if len(ports) == 0:
            web.circles_1 += 1
        elif len(ports) == 2:
            a, b = ports
            web.link1[a] = b
            web.link1[b] = a
        else:
            raise ValueError(f"web build: 1-strand class with {len(ports)} ports (expected 0 or 2)")

    return web
