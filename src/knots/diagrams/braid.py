"""Braid words and their closures (guide sections 5.3, 5.5).

A braid in ``B_n`` is a word in ``sigma_1, ..., sigma_{n-1}`` and their inverses,
stored as a tuple of signed integers (``+k`` = ``sigma_k``, ``-k`` =
``sigma_k**-1``).  ``BraidWord.to_pd`` builds the PD code of the trace closure,
with crossing signs ``+1`` for ``sigma_k`` and ``-1`` for ``sigma_k**-1``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from knots.diagrams.pd import Crossing, PDCode


@dataclass(frozen=True)
class BraidWord:
    """An element of ``B_{n_strands}`` as a tuple of signed generator indices."""

    n_strands: int
    word: tuple[int, ...]

    # -- parsing ------------------------------------------------------------
    @classmethod
    def parse(cls, s: str, n_strands: int | None = None) -> "BraidWord":
        """Parse ``'sigma1 sigma1 sigma1'``, ``'1 1 1'``, ``'[1, 1, 1]'`` or
        ``'1 -2 1'``.  A leading ``sigma``/``s``/``σ`` and ``_`` are ignored;
        each token is a signed integer."""
        if isinstance(s, (list, tuple)):
            word = tuple(int(x) for x in s)
        else:
            tokens = re.split(r"[\s,]+", s.strip().strip("[](){}"))
            word_list = []
            for tok in tokens:
                if not tok:
                    continue
                m = re.search(r"-?\d+", tok.replace("σ", "").replace("_", ""))
                if m is None:
                    raise ValueError(f"cannot parse braid token {tok!r}")
                word_list.append(int(m.group()))
            word = tuple(word_list)
        if not word and n_strands is None:
            n_strands = 1
        if n_strands is None:
            n_strands = max(abs(g) for g in word) + 1
        return cls(n_strands, word)

    # -- group operations ---------------------------------------------------
    def __mul__(self, other: "BraidWord") -> "BraidWord":
        n = max(self.n_strands, other.n_strands)
        return BraidWord(n, self.word + other.word)

    def inverse(self) -> "BraidWord":
        return BraidWord(self.n_strands, tuple(-g for g in reversed(self.word)))

    def mirror_word(self) -> "BraidWord":
        """The mirror image: switch every crossing (negate each generator)."""
        return BraidWord(self.n_strands, tuple(-g for g in self.word))

    def power(self, k: int) -> "BraidWord":
        if k < 0:
            return self.inverse().power(-k)
        return BraidWord(self.n_strands, self.word * k)

    # -- invariants ---------------------------------------------------------
    def writhe(self) -> int:
        return sum(1 if g > 0 else -1 for g in self.word)

    def permutation(self) -> list[int]:
        """The underlying permutation of ``{0, ..., n-1}`` (position i at the
        top goes to ``perm[i]`` at the bottom)."""
        perm = list(range(self.n_strands))
        for g in self.word:
            k = abs(g) - 1
            perm[k], perm[k + 1] = perm[k + 1], perm[k]
        return perm

    def closure_n_components(self) -> int:
        """Number of components of the trace closure = number of cycles of the
        braid permutation."""
        perm = self.permutation()
        seen = [False] * self.n_strands
        cycles = 0
        for i in range(self.n_strands):
            if not seen[i]:
                cycles += 1
                j = i
                while not seen[j]:
                    seen[j] = True
                    j = perm[j]
        return cycles

    # -- conversion ---------------------------------------------------------
    def to_pd(self) -> PDCode:
        return braid_to_pd(self)


def braid_to_pd(braid: BraidWord) -> PDCode:
    """Trace closure of a braid as a PD code (guide section 5.5).

    Strands flow downward.  Columns are 0-indexed; generator ``sigma_k`` acts on
    columns ``k-1`` and ``k``.  Each crossing is built in the canonical compass
    convention of :mod:`knots.diagrams.pd`:

        sigma_k  (+) :  Crossing(TL, BL, BR, TR, +1)
        sigma_k**-1  :  Crossing(TR, TL, BL, BR, -1)

    where TL/TR are the incoming (top) labels and BL/BR the fresh outgoing
    (bottom) labels.  Closure identifies the final bottom label of each column
    with that column's initial top label.
    """
    n = braid.n_strands
    top = list(range(1, n + 1))
    strands = list(top)  # current dangling label per column
    next_label = n + 1
    crossings: list[Crossing] = []
    touched = [False] * n

    for g in braid.word:
        k = abs(g)
        left, right = k - 1, k
        touched[left] = touched[right] = True
        tl, tr = strands[left], strands[right]
        bl, br = next_label, next_label + 1
        next_label += 2
        if g > 0:
            crossings.append(Crossing(tl, bl, br, tr, +1))
        else:
            crossings.append(Crossing(tr, tl, bl, br, -1))
        strands[left], strands[right] = bl, br

    # closure: identify bottom label of each column with its top label
    relabel = {strands[col]: top[col] for col in range(n)}
    crossings = [c.with_labels(relabel) for c in crossings]

    n_free = sum(1 for col in range(n) if not touched[col])
    return PDCode(tuple(crossings), n_free_loops=n_free)
