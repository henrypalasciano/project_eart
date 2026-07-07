"""A small standard library of knots and links as braid words (guide section 7.2).

Every entry stores a braid word; the closure is the named knot/link.  We use the
chirality convention of the guide (section 3.4): the right-handed trefoil is the
closure of ``sigma_1^3``.  Braid words for the 6-crossing knots are validated by
their knot determinant and full Jones polynomial in the test suite
(``tests/test_library.py``), per the guide's instruction to verify rather than
trust tabulated data.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from knots.diagrams.braid import BraidWord


@dataclass(frozen=True)
class KnotEntry:
    name: str
    braid: BraidWord
    n_components: int
    determinant: int | None = None  # |V(-1)|, for knots; None for links/unknot
    aliases: tuple[str, ...] = field(default_factory=tuple)


def _b(word: str, n: int | None = None) -> BraidWord:
    return BraidWord.parse(word, n)


# ---------------------------------------------------------------------------
# Trivial / torus families
# ---------------------------------------------------------------------------
def torus_2_n(n: int) -> BraidWord:
    """The ``(2, n)`` torus link, closure of ``sigma_1^n`` in ``B_2``.

    ``n`` odd -> knot, ``n`` even -> 2-component link.  ``n > 0`` right-handed.
    """
    return BraidWord(2, tuple(1 for _ in range(abs(n))) if n >= 0 else tuple(-1 for _ in range(-n)))


def torus_3_n(n: int) -> BraidWord:
    """The ``(3, n)`` torus knot/link, closure of ``(sigma_1 sigma_2)^n`` in ``B_3``."""
    return BraidWord(3, tuple([1, 2] * abs(n)) if n >= 0 else tuple([-1, -2] * (-n)))


# ---------------------------------------------------------------------------
# The catalogue (filled progressively; 6_* validated in tests)
# ---------------------------------------------------------------------------
_ENTRIES: dict[str, KnotEntry] = {}


def _add(entry: KnotEntry) -> None:
    _ENTRIES[entry.name] = entry
    for a in entry.aliases:
        _ENTRIES[a] = entry


_add(KnotEntry("unknot", BraidWord(1, ()), n_components=1, determinant=1, aliases=("0_1",)))
_add(KnotEntry("unlink_2", BraidWord(2, ()), n_components=2))
_add(KnotEntry("unlink_3", BraidWord(3, ()), n_components=3))

# Right-handed (sigma_1^3) is the guide default; the left-handed is its mirror.
_add(KnotEntry("3_1", _b("1 1 1"), n_components=1, determinant=3, aliases=("trefoil", "3_1_right")))
_add(KnotEntry("3_1_left", _b("-1 -1 -1"), n_components=1, determinant=3))
_add(KnotEntry("4_1", _b("1 -2 1 -2"), n_components=1, determinant=5, aliases=("figure_8", "fig8")))
_add(KnotEntry("5_1", _b("1 1 1 1 1"), n_components=1, determinant=5, aliases=("cinquefoil",)))
_add(KnotEntry("5_2", _b("1 1 1 2 -1 2"), n_components=1, determinant=7))

# Hopf links and the (2,4) torus link
_add(KnotEntry("hopf+", _b("1 1"), n_components=2, aliases=("hopf", "hopf_plus", "L2a1+")))
_add(KnotEntry("hopf-", _b("-1 -1"), n_components=2, aliases=("hopf_minus", "L2a1-")))
_add(KnotEntry("solomon", _b("1 1 1 1"), n_components=2, aliases=("L4a1", "(2,4)-torus")))

# 6-crossing knots: braid words validated by determinant + full Jones in tests.
# 6_1 has braid index 4 (a 4-braid, 7 crossings); 6_2, 6_3 are 3-braids.
# (Identified as 6_1 by: 6 crossings, alternating -> Jones span = 6, det = 9,
#  Alexander = 2t - 5 + 2/t; cross-checked in tests/test_library.py.)
_add(KnotEntry("6_1", _b("1 1 2 -1 -3 2 -3", 4), n_components=1, determinant=9))
_add(KnotEntry("6_2", _b("1 1 1 -2 1 -2", 3), n_components=1, determinant=11))
_add(KnotEntry("6_3", _b("1 1 -2 1 -2 -2", 3), n_components=1, determinant=13))


def get(name: str) -> KnotEntry:
    """Look up a catalogue entry by name or alias."""
    if name not in _ENTRIES:
        raise KeyError(f"unknown knot/link {name!r}; known: {sorted(set(e.name for e in _ENTRIES.values()))}")
    return _ENTRIES[name]


def braid(name: str) -> BraidWord:
    """The braid word for a named knot/link."""
    return get(name).braid


def names() -> list[str]:
    return sorted({e.name for e in _ENTRIES.values()})
