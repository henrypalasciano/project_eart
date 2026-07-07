"""Phase 2 acceptance tests: diagrams layer (guide sections 5.3-5.5)."""

from __future__ import annotations

import pytest

from knots.diagrams.braid import BraidWord, braid_to_pd
from knots.diagrams.pd import Crossing, PDCode


# --------------------------------------------------------------------------
# BraidWord parsing & group ops
# --------------------------------------------------------------------------
def test_parse_formats():
    assert BraidWord.parse("1 1 1").word == (1, 1, 1)
    assert BraidWord.parse("sigma1 sigma1 sigma1").word == (1, 1, 1)
    assert BraidWord.parse("[1, 1, 1]").word == (1, 1, 1)
    assert BraidWord.parse("1 -2 1").word == (1, -2, 1)
    assert BraidWord.parse("1 1 1").n_strands == 2
    assert BraidWord.parse("1 -2 1").n_strands == 3


def test_writhe():
    assert BraidWord.parse("1 1 1").writhe() == 3
    assert BraidWord.parse("1 -2 1 -2").writhe() == 0
    assert BraidWord.parse("1 1").writhe() == 2


def test_group_ops():
    b = BraidWord.parse("1 2 -1")
    assert (b * b.inverse()).word == (1, 2, -1, 1, -2, -1)
    assert b.inverse().word == (1, -2, -1)
    assert BraidWord(2, (1,)).power(3).word == (1, 1, 1)


def test_closure_components():
    assert BraidWord.parse("1 1 1").closure_n_components() == 1          # trefoil = knot
    assert BraidWord.parse("1 1").closure_n_components() == 2            # Hopf = 2 comp
    assert BraidWord.parse("1 -2 1 -2").closure_n_components() == 1      # fig-8 = knot
    assert BraidWord(3, ()).closure_n_components() == 3                  # 3-unlink
    # sigma1 sigma2 sigma1 permutation has 2 cycles
    assert BraidWord.parse("1 2 1").closure_n_components() == 2


# --------------------------------------------------------------------------
# braid_to_pd
# --------------------------------------------------------------------------
def test_braid_to_pd_trefoil():
    pd = braid_to_pd(BraidWord.parse("1 1 1"))
    assert pd.n_crossings == 3
    assert pd.writhe() == 3
    assert pd.n_components() == 1
    assert pd.n_edges == 6
    # each arc label appears exactly twice
    from collections import Counter

    counts = Counter(x for c in pd.crossings for x in c.legs)
    assert all(v == 2 for v in counts.values())


def test_braid_to_pd_unknot_and_unlink():
    unknot = braid_to_pd(BraidWord.parse("1"))  # closure of sigma_1
    assert unknot.n_crossings == 1
    assert unknot.n_components() == 1
    unlink = braid_to_pd(BraidWord(3, ()))  # trivial 3-braid
    assert unlink.n_crossings == 0
    assert unlink.n_free_loops == 3
    assert unlink.n_components() == 3


def test_braid_to_pd_hopf_and_fig8():
    hopf = braid_to_pd(BraidWord.parse("1 1"))
    assert hopf.n_crossings == 2 and hopf.writhe() == 2 and hopf.n_components() == 2
    fig8 = braid_to_pd(BraidWord.parse("1 -2 1 -2"))
    assert fig8.n_crossings == 4 and fig8.writhe() == 0 and fig8.n_components() == 1


# --------------------------------------------------------------------------
# crossing switch / resolution / loop counting
# --------------------------------------------------------------------------
def test_switch_involution_and_sign():
    c = Crossing(1, 3, 4, 2, +1)
    assert c.switched().sign == -1
    assert c.switched().switched() == c


def test_mirror_writhe():
    pd = braid_to_pd(BraidWord.parse("1 1 1"))
    assert pd.mirror().writhe() == -3


def test_unknot_resolution_loops():
    # closure of sigma_1: oriented (Seifert) smoothing -> 2 circles; the other
    # planar smoothing -> 1 circle.  (Used to pin the bracket convention.)
    unknot = braid_to_pd(BraidWord.parse("1"))
    assert unknot.resolve_crossing(0, "A").n_circles() == 2  # A = X = oriented (sign +)
    assert unknot.resolve_crossing(0, "B").n_circles() == 1
    assert unknot.resolve_crossing(0, "0").n_circles() == 2  # oriented
    assert unknot.resolve_crossing(0, "oo").n_circles() == 1


def test_trefoil_seifert_circles():
    pd = braid_to_pd(BraidWord.parse("1 1 1"))
    # all-oriented (Seifert) state of sigma_1^3 -> 2 Seifert circles
    assert pd.state_loops(["0", "0", "0"]) == 2
    # all-A state == all-oriented for positive crossings
    assert pd.state_loops(["A", "A", "A"]) == 2


def test_state_loops_matches_chained_resolution():
    pd = braid_to_pd(BraidWord.parse("1 -2 1 -2"))
    import itertools

    for kinds in itertools.product("AB", repeat=pd.n_crossings):
        chained = pd
        for i in range(pd.n_crossings):
            # always resolve crossing 0 of the shrinking diagram, in order
            pass
        # compare state_loops with a fresh chained resolution
        d = pd
        # resolve from last to first so indices stay valid
        order = list(range(pd.n_crossings))
        for idx in reversed(order):
            d = d.resolve_crossing(idx, kinds[idx])
        assert d.n_circles() == pd.state_loops(list(kinds))


def test_resolve_requires_crossing_free_for_n_circles():
    pd = braid_to_pd(BraidWord.parse("1 1"))
    with pytest.raises(ValueError):
        pd.n_circles()


def test_knotatlas_pd_import():
    # standard KnotAtlas PD codes (left-handed trefoil, figure-eight)
    tref = PDCode.from_knotatlas([[1, 4, 2, 5], [3, 6, 4, 1], [5, 2, 6, 3]])
    assert tref.n_components() == 1
    assert tref.writhe() == -3  # KnotAtlas 3_1 is the left-handed trefoil
    fig8 = PDCode.from_knotatlas([[4, 2, 5, 1], [8, 6, 1, 5], [6, 3, 7, 4], [2, 7, 3, 8]])
    assert fig8.n_components() == 1
    assert fig8.writhe() == 0
