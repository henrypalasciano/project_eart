# Quantum knot polynomial invariants: implementation guide

> A self-contained specification for building a Python library that computes
> the Jones, HOMFLY, sl(N), colored Jones, and Kauffman F polynomials from
> link diagrams, following the unified skein-theoretic / web-calculus pipeline.

This document is the **complete project plan**. It is written to be read
linearly: each section assumes the previous one. Sections 1–3 fix scope,
math, and conventions; sections 4–6 specify architecture, data structures,
and per-invariant algorithms; sections 7–9 cover testing, the CLI, and the
phased roadmap; section 10 lists references and validation values.

The trefoil ↔ HOMFLY-via-MOY-webs computation is treated as the **central
case study**: it is the most elaborate of the four pipelines and exercises
nearly every component of the codebase. All other invariants are
implemented as analogues or specializations of the same machinery.

---

## Table of contents

1. [Project overview](#1-project-overview)
2. [The unified skein-theoretic framework](#2-the-unified-skein-theoretic-framework)
3. [Mathematical conventions](#3-mathematical-conventions)
4. [Project architecture](#4-project-architecture)
5. [Core infrastructure](#5-core-infrastructure)
6. [Invariant implementations](#6-invariant-implementations)
7. [Testing and validation](#7-testing-and-validation)
8. [Command-line interface](#8-command-line-interface)
9. [Phased implementation roadmap](#9-phased-implementation-roadmap)
10. [References and reference values](#10-references-and-reference-values)

---

## 1. Project overview

### 1.1 What we are building

A Python 3.11+ library, installable as `knots`, that takes a knot or link
specified as a **braid word** or **PD code** and returns one of five
polynomial invariants:

| Invariant | Variables | Algebraic origin |
|---|---|---|
| Kauffman bracket / Jones | `A` (or `q`) | `U_q(sl_2)`, standard rep |
| HOMFLY-PT | `a, z` | `U_q(sl_N)`, standard rep, all N |
| sl(N) | `q` | `U_q(sl_N)`, standard rep, fixed N |
| Colored Jones `J_n` | `q` | `U_q(sl_2)`, irreducible rep `V_n` |
| Kauffman F (Dubrovnik) | `a, z` | `U_q(so_N) / U_q(sp_{2N})`, vector rep |

The library should:
- compute each invariant symbolically as a Laurent polynomial,
- agree with published values for `3_1`, `4_1`, `5_1`, `5_2`, `6_1`, `6_2`,
  `6_3`, and the Hopf link in both chiralities,
- expose a clean CLI (`knots jones 'σ1 σ1 σ1'`, etc.) and a Python API,
- be readable, with full type hints and docstrings, and at least one
  worked-out Jupyter notebook reproducing the trefoil HOMFLY-via-webs
  computation step by step.

### 1.2 Why a single project

The four constructions in the supplied LaTeX document share a structure:

```
knot / link diagram
    │
    ▼   replace each crossing by a local linear combination
        of simpler diagrams (smoothings, webs, projectors,
        or representation-channel projectors)
    │
    ▼   reduce all closed diagrams using local rules
        (circle removal, digon / bigon collapse, etc.)
    │
    ▼   evaluate the resulting scalar
        (a Laurent polynomial in the relevant variables)
    │
    ▼   normalize for framing (multiply by a writhe-dependent
        prefactor) to get an ambient-isotopy invariant
```

The same data flow is implemented for every invariant; only the local
rewrite rule, the closed-diagram evaluator, and the framing prefactor
change. The architecture mirrors this directly (§4).

### 1.3 The trefoil ↔ HOMFLY case study

The clearest exercise of the full pipeline is the HOMFLY polynomial of the
right-handed trefoil `3_1`, computed via MOY web calculus.

- Input: braid word `σ_1 σ_1 σ_1` (a 2-strand braid with three positive
  crossings), with closure giving `3_1`.
- Local rewrite (the **skein rule**): at each crossing,
  ```
  X_+  =  q · I  −  H
  ```
  where `I` is the identity 2-strand tangle and `H` is the H-web (two
  trivalent vertices joined by a 2-labeled edge).
- Closed-diagram reductions: stacked H's create digons, and the digon
  relation gives `H · H = [2] · H`, hence `H^k = [2]^{k−1} · H` for `k ≥ 1`.
- Closed evaluations:
  - `cl(I) = [N]^2` (two disjoint 1-circles),
  - `cl(H) = [N][N−1]` (theta graph `θ(1,1,2)`).
- Result before framing:
  `⟨σ_1^3⟩ = q^3 [N]^2 + (1 − q^2 − q^{−2}) [N][N−1]`.
- After substituting `[N−1] = q[N] − a`, `z[N] = a − a^{−1}`,
  `q^2 + q^{−2} = z^2 + 2`, and dividing by `[N]`:
  `⟨σ_1^3⟩ / [N] = 2a − a^{−1} + a z^2`.
- Framing correction with writhe `w = +3`:
  `P(3_1)(a, z) = a^{−3} (2a − a^{−1} + a z^2) = −a^{−4} + 2a^{−2} + a^{−2} z^2`.

Every line of this computation is reproduced by the library in symbolic
arithmetic. The Jupyter notebook in `examples/` should walk a reader
through it diagrammatically.

---

## 2. The unified skein-theoretic framework

### 2.1 What is common across the four invariants

Each invariant is built from three ingredients:

1. **A category of diagrams.** Oriented or unoriented planar tangles with
   strands labeled by representations (or by integers, in MOY's case).
   Closed diagrams are knot/link diagrams; open diagrams are tangles.
2. **Local rewrites.** Rules that express a crossing (or a closed
   sub-diagram) as a `ℚ(q, …)`-linear combination of simpler diagrams.
3. **An evaluation on closed diagrams.** Once all crossings are removed,
   we are left with a closed planar graph whose value is a Laurent
   polynomial in the chosen variables.

A polynomial invariant is then the value of the closed input diagram, up
to a framing correction.

### 2.2 The four pipelines side by side

```
Kauffman bracket / Jones
    crossing  ──►  A·smooth_0 + A^{-1}·smooth_∞
    closed    ──►  product of disjoint circles
    circle    ──►  multiply by δ = −A^2 − A^{-2}
    framing   ──►  V_K(q) = (−A)^{-3w(K)} ⟨K⟩ |_{A = q^{-1/4}}

HOMFLY via MOY webs (sl_N parametrized by N; recovered as N → a via universal HOMFLY)
    crossing  ──►  q^{±1}·I − H              (sign depends on orientation)
    closed    ──►  closed web; reduce via MOY rules
    circle    ──►  k-circle = [N choose k]_q   (1-circle = [N]_q)
    digon     ──►  (1,1)-digon  =  [2] · (single 2-edge)
    framing   ──►  P_K(a, z) = a^{-w(K)} ⟨K⟩ / [N]_q,   z = q − q^{-1}

sl(N) polynomial via R-matrices
    crossing  ──►  R or R^{-1} on V ⊗ V where V = ℂ^N
    closed    ──►  evaluate as a quantum trace on V^{⊗ braid-width}
    framing   ──►  multiply by a writhe-dependent unit of q

Colored Jones via Jones–Wenzl
    cabling   ──►  V_n-colored strand → n−1 parallel strands with f_{n−1}
    crossing  ──►  Kauffman bracket on cabled diagram
    projector ──►  apply f_{n−1} recursion to simplify
    framing   ──►  twist correction depending on the color

Kauffman F (Dubrovnik) polynomial
    crossing  ──►  F_+ + F_-  =  z · (F_0 + F_∞)            (skein relation)
    closed    ──►  product of disjoint circles
    circle    ──►  loop value μ = (a − a^{-1})/z + 1
    framing   ──►  F_K(a, z) = a^{-w(K)} · ⟨K⟩  (where ⟨K⟩ is the regular-isotopy invariant)
```

Implementation-wise, each pipeline factors through three pluggable pieces:

```python
class SkeinPipeline:
    def resolve_crossing(self, crossing, sign): ...     # local rewrite
    def evaluate_closed(self, closed_diagram): ...      # closed evaluator
    def framing_correction(self, value, writhe): ...    # framing fix
```

This abstraction is implemented in `knots.skein.base` (see §4.4).

### 2.3 Why webs are the most general

MOY webs sit at the most expressive end of this spectrum: they encode the
representation-theoretic decomposition `V ⊗ V ≅ S^2 V ⊕ Λ^2 V` (and its
higher analogues) diagrammatically, with explicit trivalent vertices
implementing the wedge maps `Λ^a V ⊗ Λ^b V → Λ^{a+b} V`. Every other
invariant in this project either is a specialization of MOY (sl(N), Jones,
HOMFLY) or has a closely analogous web-style formulation (Kauffman F via
unoriented BMW webs; colored Jones via cabled Temperley–Lieb diagrams).

Implementing MOY web calculus carefully therefore unlocks the other
invariants with relatively little additional work.

---

## 3. Mathematical conventions

> **Convention discipline matters.** Most published formulas for these
> invariants use slightly different conventions. The values in this guide
> all use the conventions below; **do not deviate** without updating both
> the formulas and the test tables.

### 3.1 Quantum integers, factorials, binomials

For a formal variable `q`:

```
[n]_q   = (q^n − q^{-n}) / (q − q^{-1})          (quantum integer)
[n]_q!  = [1]_q · [2]_q · ... · [n]_q              (quantum factorial)
[N k]_q = [N]_q! / ([k]_q! · [N−k]_q!)             (quantum binomial)
```

So `[1] = 1`, `[2] = q + q^{-1}`, `[3] = q^2 + 1 + q^{-2}`,
`[4] = q^3 + q + q^{-1} + q^{-3}`. Useful identities:

```
[2][N] = [N+1] + [N−1]
[N k]_q = [N−1 k]_q + q^{N−k} · [N−1 k−1]_q
       = [N−1 k]_q · q^k + [N−1 k−1]_q · q^{−(N−k)}     (depending on convention)
```

In HOMFLY computations, `N` is symbolic and `[N]` is replaced by
`(a − a^{-1}) / (q − q^{-1})` once we want a `(q, a)`-polynomial.

### 3.2 Variables and substitutions

Adopt these variables and substitutions throughout:

| Variable | Use |
|---|---|
| `q` | sl(N), colored Jones, internal HOMFLY |
| `a` | HOMFLY framing variable; `a = q^N` recovers sl(N) |
| `z` | HOMFLY/Kauffman; `z = q − q^{-1}` |
| `A` | Kauffman bracket variable; `A^2 + A^{-2} = −δ` |
| `t` | Jones polynomial variable; `t = q^2 = A^{-4}` |

Translations between conventions:

```
Jones from HOMFLY:  V_K(t) = P_K(a = t^{-1}, z = t^{1/2} − t^{-1/2})
sl(N) from HOMFLY:  X_K(N; q) = P_K(a = q^N, z = q − q^{-1})

Jones from Kauffman bracket:
    ⟨L⟩|_{A = q^{-1/4}}  → bracket polynomial in q^{1/4}
    V_K(t) = (−A)^{-3 w(K)} ⟨K⟩ |_{A^{-4} = t}
```

Always carry **rational** exponents when needed (e.g. `q^{1/4}` for
Kauffman ↔ Jones translation). The Laurent polynomial module must
support fractional exponents (§5.1).

### 3.3 Sign conventions for crossings

For oriented invariants, a crossing is **positive** (`σ_i` in the braid
group, sign `+1`) iff the strand going from lower-left to upper-right
passes **over** the strand going from upper-left to lower-right. Writhe
is the signed crossing count summed over all crossings of an oriented
diagram. Conventions per invariant:

- **Jones**: skein `t^{-1} V(L_+) − t V(L_-) = (t^{1/2} − t^{-1/2}) V(L_0)`,
  `V(unknot) = 1`.
- **HOMFLY-PT**: skein `a P(L_+) − a^{-1} P(L_-) = z P(L_0)`,
  `P(unknot) = 1`.
- **sl(N)**: skein
  `q^N P(L_+) − q^{-N} P(L_-) = (q − q^{-1}) P(L_0)`,
  `P(unknot) = [N]_q`.
- **Colored Jones `J_n`**: skein only applies on uncolored / cable level;
  the natural normalization is `J_n(unknot) = [n]_q`.
- **Kauffman F (Dubrovnik form)**: skein
  `F(L_+) + F(L_-) = z (F(L_0) + F(L_∞))`,
  `F(unknot) = 1`, with regular-isotopy version using
  `μ = (a − a^{-1})/z + 1` for split unions with extra unknots.

### 3.4 Reference table for the trefoil

To make conventions concrete, here are the values our library must
produce for the **right-handed trefoil** `3_1` (writhe `+3`, three
positive crossings, the closure of `σ_1^3` in `B_2`).

> **Chirality warning.** Standard knot tables (KnotInfo, KnotAtlas, Rolfsen)
> list values for the *left*-handed trefoil under the name `3_1`. The
> right-handed trefoil is its mirror. To go from right- to left-handed
> values: substitute `a → a^{-1}` (HOMFLY), `t → t^{-1}` (Jones),
> `q → q^{-1}` (sl(N), Kauffman bracket). Decide once which chirality is
> default in the library — *the recommendation is to follow the published
> tables and use left-handed as default*, while still being able to compute
> either by passing the explicit braid word.

| Invariant | Right-handed (σ_1^3) | Left-handed (mirror) |
|---|---|---|
| HOMFLY `P(3_1)(a, z)` | `−a^{-4} + 2 a^{-2} + a^{-2} z^2` | `−a^{4} + 2 a^{2} + a^{2} z^2` |
| Jones `V(3_1)(t)` | `−t^4 + t^3 + t` | `−t^{-4} + t^{-3} + t^{-1}` |
| sl(2) `X_2(3_1)(q)`, via `a = q^2` | `−q^{-8} + q^{-6} + q^{-2}` | `−q^{8} + q^{6} + q^{2}` |
| sl(3) `X_3(3_1)(q)`, via `a = q^3` | `−q^{-12} + q^{-8} + q^{-4}` | `−q^{12} + q^{8} + q^{4}` |
| sl(4) `X_4(3_1)(q)`, via `a = q^4` | `−q^{-16} + q^{-10} + q^{-6}` | `−q^{16} + q^{10} + q^{6}` |
| Colored Jones `J_3(3_1; q)` | (compute and verify against KnotAtlas) | mirror |
| Kauffman F `F(3_1)(a, z)` | (compute and verify) | mirror |

**Sanity identities** the tests should pin down:

- The sl(N) values above are obtained from HOMFLY by `a → q^N`,
  `z → q − q^{-1}` (and the result is automatically a Laurent polynomial in `q`).
- `V(3_1)(t)` is obtained from HOMFLY by `a → t^{-1}`,
  `z → t^{1/2} − t^{-1/2}`.
- `V(K)(t)` (Jones in standard `t` variable) and `X_2(K)(q)`
  (sl(2) via `a = q^2`) are related by `t = q^{-2}` (so
  `V(3_1)(t) = X_2(3_1)(q = t^{-1/2})`).

### 3.5 Sl(N), Jones, and HOMFLY: how the numerics agree

A clean numerical sanity check that the implementation should pass at
every phase, applied to the right-handed trefoil `3_1`:

```
HOMFLY:    P(3_1)(a, z)   =  −a^{-4} + 2 a^{-2} + a^{-2} z^2
sl(2):     X_2(3_1)(q)    =  P(3_1)(a = q^2,  z = q − q^{-1})
                           =  −q^{-8} + q^{-6} + q^{-2}
sl(3):     X_3(3_1)(q)    =  P(3_1)(a = q^3,  z = q − q^{-1})
                           =  −q^{-12} + q^{-8} + q^{-4}
Jones:     V(3_1)(t)      =  P(3_1)(a = t^{-1},  z = t^{1/2} − t^{-1/2})
                           =  −t^4 + t^3 + t
```

These four lines are exactly the conversions
`knots.algebra.conversions.homfly_to_sln` and
`knots.algebra.conversions.homfly_to_jones` must perform. Hard-code
the trefoil case as the gold-standard test.

---

## 4. Project architecture

### 4.1 Layered design

The codebase is organized in **five layers**. Each layer depends only on
the layers below it:

```
Layer 5  CLI, examples, notebooks                     ── knots.cli
Layer 4  Invariants (Jones, HOMFLY, sl(N), …)         ── knots.invariants
Layer 3  Skein engines (web reduction, R-matrix, JW)  ── knots.skein, knots.webs, knots.rmatrix
Layer 2  Diagrams (braid words, PD codes, Gauss)      ── knots.diagrams
Layer 1  Polynomial algebra & quantum integers        ── knots.algebra
```

This ordering is also the **phased build order** (§9).

### 4.2 Module breakdown

```
src/knots/
├── __init__.py
├── algebra/
│   ├── laurent.py        # LaurentPoly: Laurent polys with rational exponents
│   ├── quantum.py        # quantum integers, factorials, binomials
│   └── conversions.py    # variable substitutions between conventions
├── diagrams/
│   ├── braid.py          # BraidWord
│   ├── pd.py             # PDCode (list of X[a,b,c,d] crossings)
│   ├── gauss.py          # GaussCode (signed crossing sequence)
│   ├── conversions.py    # braid ↔ PD ↔ Gauss
│   └── invariants.py     # writhe, components, crossing number, etc.
├── webs/
│   ├── web.py            # Web: planar graph with labeled edges & trivalent vertices
│   ├── reductions.py     # MOY local rules: circle, digon, square, …
│   └── evaluation.py     # closed web → Laurent polynomial
├── skein/
│   ├── base.py           # SkeinPipeline protocol
│   ├── kauffman_bracket.py
│   ├── moy.py            # MOY web skein (drives HOMFLY)
│   └── kauffman_f.py     # unoriented BMW-like skein
├── rmatrix/
│   ├── sl_n.py           # explicit sl(N) R-matrix on V ⊗ V
│   ├── colored.py        # R-matrix on V_n ⊗ V_m for colored Jones
│   ├── quantum_trace.py  # quantum trace on V^{⊗ k}
│   └── braid_action.py   # braid → endomorphism of V^{⊗ braid-width}
├── projectors/
│   ├── temperley_lieb.py # TL algebra basis & multiplication
│   └── jones_wenzl.py    # JW projector recursion
├── invariants/
│   ├── jones.py          # Jones (via bracket) + colored Jones wrapper
│   ├── homfly.py         # HOMFLY (via MOY-webs or skein-tree)
│   ├── sl_n.py           # sl(N) (specialize HOMFLY, or R-matrix)
│   ├── colored_jones.py  # n-colored Jones (via JW + bracket)
│   └── kauffman_f.py     # Kauffman F polynomial
├── library/
│   ├── knots.py          # PD codes / braid words for 3_1, 4_1, …, 8_n
│   ├── links.py          # Hopf, Whitehead, Borromean, …
│   └── values.py         # reference polynomial values for testing
└── cli.py                # argparse-based command-line interface
tests/                    # pytest tests, one file per module
examples/
├── trefoil_homfly_walkthrough.ipynb
├── jones_table.ipynb     # reproduce a table of Jones polynomials
└── README.md
```

### 4.3 Dependencies

Pin these in `pyproject.toml`:

```
python = ">=3.11"
sympy  = ">=1.13"     # symbolic Laurent polynomials
numpy  = ">=2.0"      # only in rmatrix layer
networkx = ">=3.3"    # web graph backing
attrs  = ">=24.0"     # frozen dataclasses for diagrams (optional)
typer  = ">=0.12"     # CLI (alternative: argparse)
pytest = ">=8.0"      # tests
pytest-xdist          # parallel tests
hypothesis            # property tests (optional but recommended)
```

No SageMath dependency — we want a pip-installable, self-contained
library. SnapPy or other heavy knot-theory packages are not required
(but the library should accept their PD-code format).

### 4.4 The `SkeinPipeline` protocol

A small protocol formalizes the shared structure:

```python
# knots/skein/base.py
from __future__ import annotations
from typing import Protocol
from knots.algebra.laurent import LaurentPoly
from knots.diagrams.pd import PDCode

class SkeinPipeline(Protocol):
    """A skein-theoretic invariant.

    A concrete invariant is realized by providing:
      - `resolve` for the local rewrite at one crossing,
      - `evaluate_closed` for closed-diagram evaluation,
      - `normalize` for the framing correction.
    """

    def resolve(self, pd: PDCode, crossing_idx: int) -> list[tuple[LaurentPoly, PDCode]]:
        """Replace one crossing by a sum: returns [(weight, simplified_PD), ...]."""

    def evaluate_closed(self, pd: PDCode) -> LaurentPoly:
        """`pd` has no crossings: evaluate the resulting closed diagram."""

    def normalize(self, raw: LaurentPoly, writhe: int) -> LaurentPoly:
        """Apply writhe-dependent framing correction (and unknot normalization)."""

def run_pipeline(pipeline: SkeinPipeline, pd: PDCode) -> LaurentPoly:
    """Recursive driver: pick a crossing, resolve, recurse, combine."""
    if pd.n_crossings == 0:
        return pipeline.evaluate_closed(pd)
    branches = pipeline.resolve(pd, crossing_idx=0)
    return sum(w * run_pipeline(pipeline, child) for w, child in branches)
```

This driver is naïvely exponential (`2^n` for binary resolutions); §5.6
explains memoization and §6 explains how MOY and R-matrix approaches
sidestep the blowup for moderate `n`.

---

## 5. Core infrastructure

This section specifies the building blocks of layers 1–2. They can be
implemented and tested without touching any knot invariants.

### 5.1 `LaurentPoly` (algebra layer)

`LaurentPoly` is the foundational object. It must support:

- arbitrary symbol names (e.g. `q`, `a`, `z`, `A`, `t`),
- **rational** exponents (e.g. `q^{1/4}` for Jones ↔ bracket conversion),
- arithmetic: `+`, `−`, `*`, `**` (non-negative integer powers),
- equality up to canonical form,
- substitution of one variable by an expression in other variables.

Recommended implementation: a thin wrapper around `sympy.Poly` for the
"Laurent" extension. Internally, store a `sympy.Expr` in
`sympy.simplify`d canonical form, parameterized by a list of allowed
symbols.

```python
# knots/algebra/laurent.py
from __future__ import annotations
import sympy as sp
from dataclasses import dataclass

@dataclass(frozen=True)
class LaurentPoly:
    """Symbolic Laurent polynomial in a fixed set of symbols.

    Internally an expanded sympy expression. Equality is checked after
    `expand` + `together` + `cancel` to canonicalize.
    """
    expr: sp.Expr
    symbols: tuple[sp.Symbol, ...]

    @classmethod
    def variable(cls, name: str, *, with_symbols: tuple[sp.Symbol, ...] | None = None) -> LaurentPoly:
        s = sp.Symbol(name)
        symbols = with_symbols if with_symbols is not None else (s,)
        return cls(s, symbols)

    @classmethod
    def constant(cls, value, *, symbols: tuple[sp.Symbol, ...]) -> LaurentPoly:
        return cls(sp.sympify(value), symbols)

    def __add__(self, other: LaurentPoly | int | sp.Expr) -> LaurentPoly: ...
    def __mul__(self, other: LaurentPoly | int | sp.Expr) -> LaurentPoly: ...
    def __pow__(self, n: int) -> LaurentPoly: ...
    def __neg__(self) -> LaurentPoly: ...
    def __eq__(self, other) -> bool:
        if not isinstance(other, LaurentPoly):
            return NotImplemented
        diff = sp.expand(self.expr - other.expr)
        return sp.simplify(diff) == 0

    def subs(self, mapping: dict[sp.Symbol, sp.Expr | LaurentPoly]) -> LaurentPoly: ...
    def canonical(self) -> LaurentPoly:
        return LaurentPoly(sp.expand(sp.together(self.expr)), self.symbols)
```

The most error-prone bit is **equality** under different but mathematically
equal forms (`q + q^{-1}` vs. `(q^2 + 1) / q`). The `canonical` method must
be applied before any equality comparison. Tests in
`tests/test_laurent.py` should include:

- `q · q^{-1} == 1`,
- `(q − q^{-1}) · (q + q^{-1}) == q^2 − q^{-2}`,
- `(1 / (q − q^{-1})) · (q − q^{-1}) == 1` (rationals OK),
- `q^{1/4} · q^{3/4} == q`,
- substitution: `a^2 + a^{-2}` with `a → q^N` and `N = 2` gives `q^4 + q^{-4}`.

### 5.2 Quantum integers (algebra layer)

```python
# knots/algebra/quantum.py
from knots.algebra.laurent import LaurentPoly
import sympy as sp

def quantum_int(n: int, q: sp.Symbol) -> LaurentPoly:
    """[n]_q = (q^n − q^{-n}) / (q − q^{-1}). Returns a polynomial in q.

    For n ≥ 0 we expand as q^{n-1} + q^{n-3} + ... + q^{-(n-1)}.
    For n < 0, [n]_q = −[−n]_q.
    """
    if n < 0:
        return -quantum_int(-n, q)
    if n == 0:
        return LaurentPoly.constant(0, symbols=(q,))
    terms = sum(q**(n - 1 - 2*k) for k in range(n))
    return LaurentPoly(terms, (q,))

def quantum_factorial(n: int, q: sp.Symbol) -> LaurentPoly: ...
def quantum_binomial(N: int, k: int, q: sp.Symbol) -> LaurentPoly: ...

def universal_quantum_int(N_symbol: sp.Symbol, q: sp.Symbol, a: sp.Symbol) -> LaurentPoly:
    """The 'universal' [N]_q for HOMFLY: (a − a^{-1}) / (q − q^{-1})."""
    return LaurentPoly((a - 1/a) / (q - 1/q), (q, a))
```

Tests:
- `quantum_int(2, q)` equals `q + q^{-1}`.
- `quantum_int(3, q)` equals `q^2 + 1 + q^{-2}`.
- `quantum_binomial(4, 2, q)` equals `q^4 + q^2 + 2 + q^{-2} + q^{-4}`.

### 5.3 Braid words (diagrams layer)

A braid in `B_n` is a word in `σ_1, …, σ_{n−1}` and their inverses. Store
as a list of signed integers.

```python
# knots/diagrams/braid.py
from __future__ import annotations
from dataclasses import dataclass

@dataclass(frozen=True)
class BraidWord:
    """An element of the braid group B_n, encoded as a list of signed ints.

    word[i] = +k means σ_k, -k means σ_k^{-1}, for 1 ≤ k ≤ n−1.
    The braid acts on n strands.
    """
    n_strands: int
    word: tuple[int, ...]

    @classmethod
    def parse(cls, s: str) -> BraidWord:
        """Parse 'σ1 σ1 σ1' or '1 1 1' or '[1, 1, 1]' formats."""
        ...

    def writhe(self) -> int:
        return sum(1 if c > 0 else -1 for c in self.word)

    def closure_n_components(self) -> int:
        """Number of components of the trace closure."""
        # Compute the permutation π of {1, ..., n_strands} induced by the
        # braid, and return the number of cycles of π.
        ...

    def to_pd(self) -> PDCode: ...
    def __mul__(self, other: BraidWord) -> BraidWord: ...
    def inverse(self) -> BraidWord: ...
```

The conversion `BraidWord → PDCode` (`to_pd`) deserves explicit
pseudo-code; see §5.5.

### 5.4 PD codes (diagrams layer)

A PD (planar diagram) code is a list of 4-tuples, one per crossing:

```
X[a, b, c, d]
```

Convention: edges are labeled by consecutive positive integers; at each
crossing, `a` and `c` are the **understrand** entering/leaving, and
`b, d` are the **overstrand** entering/leaving. The exact angular
convention varies; we use the convention from the KnotInfo / KnotAtlas
PD code format (matches `snappy` and `sage.knot_theory`).

```python
# knots/diagrams/pd.py
from __future__ import annotations
from dataclasses import dataclass

@dataclass(frozen=True)
class Crossing:
    a: int  # incoming under
    b: int  # outgoing over (positive crossing) / incoming over (negative)
    c: int  # outgoing under
    d: int  # incoming over (positive) / outgoing over (negative)

    def sign(self) -> int:
        """+1 if positive crossing, −1 if negative."""
        ...

@dataclass(frozen=True)
class PDCode:
    crossings: tuple[Crossing, ...]
    n_edges: int       # total number of arc labels used

    @property
    def n_crossings(self) -> int:
        return len(self.crossings)

    def writhe(self) -> int:
        return sum(c.sign() for c in self.crossings)

    def n_components(self) -> int: ...
    def resolve_crossing(self, idx: int, resolution: str) -> PDCode:
        """`resolution` ∈ {'I', 'H', '0', '∞', '+', '−'}.

        Returns a new PDCode (or web — see below) with the chosen
        local replacement applied. The exact set of allowed resolutions
        depends on the invariant.
        """
        ...
```

The key operation `resolve_crossing` returns a new PD code with one fewer
crossing (for `I`, `0`, `∞` smoothings) or a `Web` (for `H`-resolutions
in the MOY case — webs are the right representation once non-trivial
trivalent vertices appear).

### 5.5 Braid → PD code

The conversion is mechanical. Strands of a braid on `n` strands are
labeled `1, …, n` at the top and `n+1, …, 2n` at the bottom. Each `σ_k`
(or `σ_k^{-1}`) consumes the current labels at positions `k` and `k+1`
and produces fresh labels. Pseudocode:

```python
def braid_to_pd(braid: BraidWord) -> PDCode:
    n = braid.n_strands
    current = list(range(1, n + 1))        # top labels
    next_label = n + 1
    crossings = []
    for sigma in braid.word:
        k = abs(sigma) - 1                  # 0-indexed position
        sign = +1 if sigma > 0 else -1
        below_left  = next_label;     next_label += 1
        below_right = next_label;     next_label += 1
        a = current[k]                      # under-in
        d = current[k+1]                    # over-in (positive)
        c = below_left if sign > 0 else below_right
        b = below_right if sign > 0 else below_left
        # Build crossing with correct orientation/sign convention.
        crossings.append(Crossing(a=a, b=b, c=c, d=d))
        current[k]   = below_right
        current[k+1] = below_left
    # Closure: glue current[k] (bottom) to k (top) for each k.
    # In PD format, this is realized by relabeling edges so that
    # closure pairs share a label.
    closure_relabel = {current[k]: (k + 1) for k in range(n)}
    crossings = apply_relabeling(crossings, closure_relabel)
    return PDCode(tuple(crossings), n_edges=next_label - 1)
```

Write thorough tests:
- `σ_1` on 2 strands: closure is the unknot, PD has 1 crossing, writhe `+1`.
- `σ_1^3` on 2 strands: closure is the right-handed trefoil, writhe `+3`,
  3 crossings, 1 component.
- `σ_1 σ_2 σ_1` on 3 strands: closure is the Hopf link... actually the
  trefoil too; check carefully.

### 5.6 Webs (skein layer for MOY)

A **web** is a planar graph with labeled, oriented edges and trivalent
vertices where labels satisfy `a + b = c` (one of the three labels equals
the sum of the other two).

```python
# knots/webs/web.py
from __future__ import annotations
from dataclasses import dataclass, field
import networkx as nx

@dataclass
class Web:
    """Planar graph with labeled oriented edges & trivalent vertices.

    Backed by a networkx MultiDiGraph. Each edge carries a `label`
    (positive int) and an `orientation` (carried implicitly by edge
    direction). Each internal vertex is trivalent and satisfies
    label-conservation: sum of incoming labels = sum of outgoing.

    Optional planar embedding: dict[vertex, cyclic ordering of incident edges].
    """
    graph: nx.MultiDiGraph
    embedding: dict[int, list[int]] = field(default_factory=dict)

    def is_closed(self) -> bool:
        """True if no boundary half-edges."""
        ...

    def find_circle(self) -> tuple[int, int] | None:
        """Find a connected component that is a simple oriented cycle
        with a single label. Return (label, cycle_length) or None."""
        ...

    def find_digon(self) -> tuple[int, int, int, int] | None:
        """Find a digon: two trivalent vertices joined by two parallel
        edges. Return (v1, v2, label_a, label_b) or None."""
        ...

    def find_square(self) -> ... | None:
        """Find a 4-cycle of trivalent vertices for the MOY square rule."""
        ...

    def apply_circle_removal(self, label: int) -> tuple[LaurentPoly, Web]:
        """Remove one closed k-circle; return its quantum-binomial value
        and the resulting (smaller) web."""
        ...

    def apply_digon_reduction(self, ...) -> tuple[LaurentPoly, Web]: ...
    def apply_square_reduction(self, ...) -> ...: ...
```

Implementing the **planarity** of the embedding correctly is the crux:
the local reduction rules depend on the cyclic order of edges around each
vertex (which faces are inside / outside the digon, etc.). The
`embedding` dict stores, for each vertex, the cyclic list of incident
edges in clockwise order in the plane.

When converting from a PD code (after picking a state of resolutions),
the planar embedding is inherited from the PD code's implicit planarity.

### 5.7 MOY local reductions

```python
# knots/webs/reductions.py
"""MOY local rules for sl_N web evaluation.

References: Murakami–Ohtsuki–Yamada 1998, Cautis–Kamnitzer–Morrison 2014.

The rules (with N treated either as an integer or as a formal symbol
through the substitution [N] = (a − a^{-1})/(q − q^{-1})):

    1. circle removal:
            ⟨k-circle⟩  =  [N choose k]_q

    2. digon (parallel-edge) reduction with labels (a, b) meeting at
       two (a+b)-labeled trivalent vertices:
            ⟨(a, b)-digon⟩  =  [a+b choose a]_q  ·  single (a+b)-edge

    3. square (four-cycle) reduction (used when labels at the four
       corners form a "square move" configuration):
            ⟨square⟩  =  sum of two digon-reduced shapes,
       with explicit coefficients in [N]_q-style binomials.

For HOMFLY only labels 1 and 2 occur, so the rules simplify:

    ⟨1-circle⟩ = [N]
    ⟨2-circle⟩ = [N choose 2] = [N][N−1]/[2]
    ⟨(1,1)-digon⟩ = [2] · (single 2-edge)
"""

def reduce_step(web: Web, N: int | None = None) -> tuple[LaurentPoly, Web] | None:
    """Apply one MOY reduction; return (coefficient, smaller_web)
    or None if no further reductions apply."""
    ...

def evaluate_web(web: Web, N: int | None = None) -> LaurentPoly:
    """Reduce a closed web to a Laurent polynomial.
    If N is a positive integer, returns a sl(N) polynomial in q.
    If N is None, returns the universal HOMFLY value in (q, a)."""
    coeff = LaurentPoly.constant(1, ...)
    while True:
        step = reduce_step(web, N=N)
        if step is None:
            break
        c, web = step
        coeff = coeff * c
    # At this point `web` should be empty (no edges, no vertices).
    assert web.is_closed() and len(web.graph.nodes) == 0, "Web did not fully reduce"
    return coeff
```

For the trefoil case study, only rules 1 and 2 fire. Implement those
first; rule 3 can be added in a later phase if you decide to support
arbitrary closed webs from links of higher crossing number.

---

## 6. Invariant implementations

Each invariant lives in its own module, builds on shared infrastructure,
and is tested independently against the values in §10. Treat HOMFLY
(§6.2) as the **primary case study** — it exercises the most machinery
and is the model for the others.

### 6.1 Kauffman bracket and Jones polynomial

**Use as a warm-up.** The Kauffman bracket is the cleanest skein
invariant and the easiest end-to-end test of the architecture.

**Local rule** (oriented strands, but bracket itself is unoriented):

```
X = A · (smoothing 0) + A^{-1} · (smoothing ∞)
```

**Closed evaluation**: a disjoint union of `n` unknotted circles
evaluates to `δ^{n−1}` where `δ = −A^2 − A^{-2}` (so a single unknot
gives `1`).

**Framing correction → Jones**:

```
V_K(q) = (−A)^{−3 w(K)} · ⟨K⟩(A) |_{A = q^{-1/4}}
```

**Algorithm** (recursive on PD code):

```python
# knots/invariants/jones.py
def kauffman_bracket(pd: PDCode) -> LaurentPoly:
    """⟨K⟩(A). Recursive smoothing."""
    if pd.n_crossings == 0:
        n = pd.n_circles()
        return LaurentPoly( (-A**2 - A**(-2))**(n - 1), symbols=(A,) )
    smooth_0  = pd.resolve_crossing(0, '0')
    smooth_inf = pd.resolve_crossing(0, '∞')
    return A * kauffman_bracket(smooth_0) + A**(-1) * kauffman_bracket(smooth_inf)

def jones(pd: PDCode) -> LaurentPoly:
    w = pd.writhe()
    raw = kauffman_bracket(pd)
    out = ((-A)**(-3 * w)) * raw
    return out.subs({A: q**(-sp.Rational(1, 4))}).canonical()
```

**Tests**:
- `kauffman_bracket(unknot)` = `1`.
- `kauffman_bracket(σ_1)` (1-crossing trefoil-like): check both
  resolutions sum correctly.
- `jones(3_1_right)` = `−q^{-4} + q^{-3} + q^{-1}`.
- `jones(4_1)` = `q^2 − q + 1 − q^{-1} + q^{-2}`.
- `jones(unlink_2)` = `−q − q^{-1}` (or convention's value).

**Memoization**: the recursion has `2^n` leaves; memoize on canonical PD
code hashes. For knots up to ~12 crossings, this is fast enough.

### 6.2 HOMFLY via MOY web calculus — the case study

This is the most important section. The implementation must reproduce
the trefoil computation in §1.3 line by line. The strategy:

1. Parse input as a braid word or PD code.
2. Compute the writhe `w(K)`.
3. For each crossing, prepare its two MOY resolutions: `q^{±1} · I` and
   `−H`. The sign on the identity matches the crossing sign.
4. Enumerate **states**: a state assigns either `I` or `H` to each
   crossing. There are `2^n` states. For each:
   - Compute the state weight: product of `q^{sign}` for each `I`-choice
     and `−1` for each `H`-choice.
   - Build the resulting closed web. Edges between consecutive crossings
     that both resolved to `I` are straight strands; edges adjacent to an
     `H` resolution gain a trivalent vertex and a 2-labeled edge.
   - Evaluate the closed web using MOY reductions.
5. Sum `state_weight · web_value` over all states.
6. Divide by the unknot value `[N]` (formally
   `(a − a^{-1}) / (q − q^{-1})`).
7. Multiply by `a^{-w}` for the framing correction.
8. Translate to `(a, z)` with `z = q − q^{-1}` for the final HOMFLY form.

#### 6.2.1 Algorithm in pseudocode

```python
# knots/invariants/homfly.py
def homfly_via_webs(pd: PDCode) -> LaurentPoly:
    """HOMFLY polynomial in (a, z), computed via MOY web calculus.

    Steps:
        - enumerate states (one per crossing: I or H)
        - build the corresponding closed web
        - evaluate via MOY reductions (with [N] symbolic = (a−a^{-1})/(q−q^{-1}))
        - sum, normalize, substitute z = q − q^{-1}
    """
    n = pd.n_crossings
    w = pd.writhe()

    total = LaurentPoly.constant(0, symbols=(q, a))
    for state in itertools.product(['I', 'H'], repeat=n):
        # 1. state weight
        weight = LaurentPoly.constant(1, symbols=(q, a))
        for ci, choice in enumerate(state):
            sign = pd.crossings[ci].sign()
            if choice == 'I':
                weight = weight * (q ** sign)
            else:  # 'H'
                weight = weight * (-1)

        # 2. build the closed web for this state
        web = build_state_web(pd, state)

        # 3. evaluate
        value = evaluate_web(web, N=None)   # N=None → universal HOMFLY

        total = total + weight * value

    # 4. unknot normalization
    unknot_value = (a - a**(-1)) / (q - q**(-1))
    bracket = total / unknot_value

    # 5. framing correction
    framed = (a**(-w)) * bracket

    # 6. translate (q, a) → (a, z)
    return framed.subs({(q - q**(-1)): z}).canonical()
    # in practice, substitute q^k + q^{-k} = function of z and a, see notes
```

The trickiest step is **(2)**, building the closed web from a state.
There are two clean approaches:

**(a) Direct PD→Web construction.** Walk the PD code, replacing each
crossing with either two non-intersecting arcs (`I`) or the H-web
fragment (`H`), and gluing edge labels to maintain planarity.

**(b) Tangle-composition approach.** Treat each crossing as a 2-strand
tangle. Compose tangles vertically (for braids) or via the PD adjacency
graph (for general diagrams), with H replaced by the appropriate
trivalent web fragment.

For braid closures, (b) is cleaner; for general PD codes, (a) is more
direct. Implement (a) first; (b) is a nice-to-have specialization.

#### 6.2.2 The (q, a) → (a, z) conversion

After the unknot normalization, the result is a rational function in
`(q, a)` of the form

```
P_K(q, a)  =  (Laurent polynomial in q^{±1}, a^{±1}) / (no denominator)
```

because the unknot factor `(a − a^{-1}) / (q − q^{-1})` exactly divides
the numerator (this is a theorem; if your computation produces a
denominator, there is a bug).

After cancellation, every remaining `q` appears symmetrically as
`q^k + q^{-k}` or `q − q^{-1}`. The substitution rules are:

```
z = q − q^{-1}
q + q^{-1}     = √(z^2 + 4)  ← do NOT substitute this; it leads to
                                 surds. Instead use the identity below.
q^2 + q^{-2}   = z^2 + 2
q^3 + q^{-3}   = z^3 + 3z
q^k + q^{-k}   = Chebyshev-style: (q + q^{-1})·(prev) − (prev prev)
```

A robust strategy:
1. After cancellation, write the result as a polynomial in `a` whose
   coefficients are polynomials in `q + q^{-1}` and `q − q^{-1}`.
2. Substitute `q − q^{-1} → z` and then expand `q^k + q^{-k}` as a
   polynomial in `z` using the Chebyshev recurrence above (only **even**
   `q-q^{-1}`-symmetric forms appear after cancellation, so this is
   always possible).

Implement this as `knots.algebra.conversions.qa_to_az`. Test that the
trefoil example reproduces `−a^{-4} + 2 a^{-2} + a^{-2} z^2`.

#### 6.2.3 Validation against the worked-out trefoil

The notebook `examples/trefoil_homfly_walkthrough.ipynb` must reproduce,
**explicitly**, the following intermediate values:

| Step | Expression |
|---|---|
| After enumerating states of `σ_1^3` | 8 states; `I^3 = I`, three with one `H`, etc. |
| After MOY reduction of states | `q^3 · cl(I) − 3 q^2 · cl(H) + 3 q · cl(H^2) − cl(H^3)` |
| Apply `H^2 = [2] H`, `H^3 = [2]^2 H` | `q^3 · cl(I) + (−3q^2 + 3q[2] − [2]^2) · cl(H)` |
| Simplify coefficient | `q^3 [N]^2 + (1 − q^2 − q^{-2}) [N][N−1]` |
| Apply `[N−1] = q[N] − a` | `[N] · (z[N] + a(q^2 + q^{-2} − 1))` |
| Apply `z[N] = a − a^{-1}` | `[N] · (2a − a^{-1} + a z^2)` |
| Divide by `[N]` | `2a − a^{-1} + a z^2` |
| Multiply by `a^{-3}` | `−a^{-4} + 2 a^{-2} + a^{-2} z^2` |

The notebook should also produce SVG figures of the key webs to
illustrate each step (the same figures we drew in the answer; reusing
the same coordinate system makes it easy to keep them consistent).

### 6.3 sl(N) polynomial — two routes

The sl(N) polynomial can be obtained in two ways. Implement **both** and
use them as cross-checks.

**Route A: Specialize HOMFLY.** Once `homfly_via_webs` is working,
```
sl_N(K; q) = P_K(a = q^N, z = q − q^{-1})
```
gives the sl(N) polynomial in `q`, normalized so that the unknot
evaluates to `[N]_q`. This is one substitution and a re-canonicalize.

**Route B: Direct R-matrix on braid closures.** For input given as a
braid `β ∈ B_n`:
1. Build the R-matrix `R: V ⊗ V → V ⊗ V` where `V = ℂ^N`, explicitly:

   ```
   R(e_i ⊗ e_j) =
       q (e_i ⊗ e_i),                   if i = j
       (e_j ⊗ e_i),                     if i < j
       (e_j ⊗ e_i) + (q − q^{-1})(e_i ⊗ e_j),   if i > j
   ```

   (This is the "standard" sl(N) R-matrix, normalized so that the
   quantum dimension of V is `[N]_q`.)

2. Build `ρ(β): V^{⊗ n} → V^{⊗ n}` as a product of R-matrices applied
   at the appropriate strand positions, with `R^{-1}` for `σ_i^{-1}`.

3. Compute the **quantum trace**:

   ```
   tr_q(f)  =  ∑_{i_1, ..., i_n}  q^{∑ (N+1 − 2 i_k)}  ⟨e_{i_1...i_n}, f e_{i_1...i_n}⟩
   ```

   i.e. weight each diagonal entry of `ρ(β)` by `∏_k q^{N+1−2i_k}`.

4. Apply framing: multiply by an appropriate power of `q` (the standard
   convention multiplies by `q^{(N − 1/N) w(β) − (N−1)(n−1)/N}` or
   similar — pick a convention, document it, and test against Route A
   at `N = 2, 3, 4`).

**Implementation note.** Use `sympy.Matrix` for the R-matrix (so that
entries are symbolic in `q`). For `n = 2, 3` and `N ≤ 4`, matrices are
small (`N^n × N^n`). For larger braids, this gets slow — but most test
knots fit in `n ≤ 5`, so we are fine.

**Tests for Route B**:
- Quantum dimension of `V`: `tr_q(I_V) = [N]_q`.
- R-matrix sanity: `R · R^{-1} = I`.
- Yang–Baxter: `(R ⊗ I)(I ⊗ R)(R ⊗ I) = (I ⊗ R)(R ⊗ I)(I ⊗ R)` on
  `V^{⊗ 3}`.
- sl(2) of `σ_1^3`: matches Route A and matches Jones via the
  appropriate normalization.
- sl(3) of `σ_1^3`: matches Route A.

### 6.4 Colored Jones via Jones–Wenzl projectors

#### 6.4.1 Setup

For a knot `K` colored by the `n`-dimensional irreducible representation
`V_n` of `U_q(sl_2)`, the colored Jones polynomial `J_n(K; q)` can be
computed by:

1. **Cable** the diagram: replace each strand by `n−1` parallel strands.
2. **Insert** the Jones–Wenzl projector `f_{n−1}` somewhere on the cable.
3. **Evaluate** the resulting (uncolored) cabled diagram via the
   Kauffman bracket, applying `f_{n−1}` simplifications.

The Jones–Wenzl projector `f_n ∈ TL_n` (Temperley–Lieb algebra) is
defined recursively by Wenzl's formula:

```
f_0 = ∅          (empty diagram on 0 strands)
f_1 = 1          (the identity on 1 strand)
f_n = f_{n-1}  −  ([n−1] / [n]) · f_{n-1} · U_{n-1} · f_{n-1}
```

where `U_{n-1}` is the standard TL generator (cup-cap between strands
`n−1` and `n`).

#### 6.4.2 Implementation strategy

```python
# knots/projectors/temperley_lieb.py
class TLBasis:
    """Basis of TL_n: non-crossing matchings on 2n points (n at top, n at bottom).

    Each basis element is encoded as a tuple of pairs giving the matching.
    """
    n: int
    elements: tuple[tuple[tuple[int, int], ...], ...]

@dataclass(frozen=True)
class TLElement:
    """Element of TL_n: dict {basis_diagram → coefficient}."""
    n: int
    coeffs: dict[tuple, LaurentPoly]

    def multiply(self, other: TLElement) -> TLElement:
        """Diagram-by-diagram multiplication; stacks the diagrams and
        replaces each closed loop by δ = −A^2 − A^{-2}.
        """
        ...

# knots/projectors/jones_wenzl.py
def jones_wenzl(n: int) -> TLElement:
    """f_n ∈ TL_n by Wenzl recursion. Cached."""
    if n == 0: return TLElement(0, {(): LaurentPoly.constant(1, ...)})
    if n == 1: return TLElement(1, {((0, 0),): LaurentPoly.constant(1, ...)})
    prev = jones_wenzl(n - 1)
    U_prev_idx = ...   # the diagram U_{n-1}
    coefficient = quantum_int(n - 1, ...) / quantum_int(n, ...)
    return prev_extended - coefficient * (prev_extended @ U @ prev_extended)
```

#### 6.4.3 Colored Jones algorithm

```python
# knots/invariants/colored_jones.py
def colored_jones(pd: PDCode, n: int) -> LaurentPoly:
    """J_n(K; q): n-colored Jones polynomial of the knot K."""
    cabled_pd = cable(pd, n - 1)        # replace each strand by n−1 parallel
    # Insert one Jones–Wenzl projector on the cable; for a knot this is
    # equivalent to weighting by f_{n−1} on a single strand cross-section.
    f = jones_wenzl(n - 1)
    bracket = bracket_with_projector(cabled_pd, projector=f)
    twist_correction = ...               # framing twist for colored cables
    return twist_correction * bracket
```

The implementation is substantially more involved than the previous
invariants: cabling can multiply the crossing count by `(n−1)^2` per
original crossing, so even small `n` produces large diagrams. **Use
algebraic simplification of `f_{n−1}` first** before computing the
Kauffman bracket of the cabled diagram, to keep things tractable.

**Tests**:
- `J_2(K; q) = V_K(q)` (the ordinary Jones polynomial).
- `J_n(unknot; q) = [n]_q`.
- `J_3(3_1; q)` matches published values (KnotAtlas).

### 6.5 Kauffman F polynomial

The Kauffman F (Dubrovnik) polynomial uses an **unoriented** skein with
**four** local pieces per crossing.

**Local rule** (regular-isotopy invariant, often called `Λ`):

```
Λ(L_+) + Λ(L_-)  =  z · (Λ(L_0) + Λ(L_∞))
```

**Reidemeister I**: under a single positive curl, `Λ` scales by `a`;
under a single negative curl, by `a^{-1}`. The framed `F` is then
recovered by:

```
F_K(a, z) = a^{−w(K)} · Λ_K(a, z)
```

**Closed evaluation**: each disjoint unknotted circle (beyond the first)
multiplies the value by

```
μ = (a − a^{-1}) / z + 1
```

**Algorithm** (recursive):

```python
# knots/invariants/kauffman_f.py
def kauffman_lambda(pd: PDCode) -> LaurentPoly:
    """Regular-isotopy Kauffman polynomial."""
    if pd.n_crossings == 0:
        n = pd.n_circles()
        return mu**(n - 1)
    # pick a crossing and apply the skein:
    #     Λ(L_+) = z·Λ(L_0) + z·Λ(L_∞) − Λ(L_-)
    # plus its mirror.  Use whichever crossing sign is present at idx 0.
    ...

def kauffman_f(pd: PDCode) -> LaurentPoly:
    w = pd.writhe()
    return (a ** (-w)) * kauffman_lambda(pd)
```

The skein is non-deterministic — for each crossing, you can rewrite L_+
in terms of L_- and the two smoothings, or vice versa. The recursion
terminates because each "smoothing" replacement strictly reduces the
crossing count.

**Tests**:
- `F(unknot) = 1`.
- `F(unlink_2) = μ`.
- `F(3_1)(a, z)` matches the table in §10.
- `F(4_1)(a, z)` matches the table in §10.
- `F` invariant under Reidemeister III (test on small diagrams that
  differ by an R3 move).

---

## 7. Testing and validation

### 7.1 Test pyramid

- **Unit tests** for every public function in every module
  (`tests/test_<module>.py`).
- **Property tests** with `hypothesis`:
  - Invariance under Reidemeister moves (small examples).
  - `homfly(σ_1^k)` agrees with the known formula for the `(2, k)`
    torus knot for `k = 1, 3, 5, 7`.
  - Mirror symmetry: `P_{mirror(K)}(a, z) = P_K(a^{-1}, z)`.
  - Reverse orientation: `V_K(q)` should be invariant under reversing
    component orientations (because Jones for a knot is independent of
    orientation).
- **Reference tests** against the table of §10.
- **Cross-invariant tests**: e.g. `sl_2 ∘ homfly` = Jones polynomial.

### 7.2 The standard library of test knots

`knots.library.knots` ships with PD codes and braid words for at least:

```
3_1, 4_1, 5_1, 5_2, 6_1, 6_2, 6_3, 7_1, 7_2, …, 7_7, 8_1, …, 8_5
Hopf link (positive and negative)
Whitehead link
Borromean rings
(2, n)-torus knots and (3, n)-torus knots up to crossing number 12
```

Each entry stores both braid-word and PD-code representations, plus
known values for all invariants this library computes.

### 7.3 Reference polynomial table

A standalone module `knots.library.values` records reference values
(strings, not LaurentPoly objects, to avoid bootstrapping issues). At
test time, parse them with `sympy.sympify` and compare to computed
values using the canonical-form equality from `LaurentPoly.__eq__`.

```python
# knots/library/values.py
REFERENCE = {
    "3_1_right": {
        "jones":   "−q^{-4} + q^{-3} + q^{-1}",        # use sympy.Rational exponents
        "homfly":  "−a^{-4} + 2 a^{-2} + a^{-2} z^2",
        "sl_3":    "q^{-2} + q^{-6} − q^{-8} + q^{-10} − q^{-14}",
        "kauffman_f": "...",
    },
    "4_1": {
        "jones":   "q^2 − q + 1 − q^{-1} + q^{-2}",
        "homfly":  "−1 + a^2 + a^{-2} − z^2",
        ...
    },
    ...
}
```

(Use ASCII `**` and `-` rather than Unicode in actual source — Unicode
is only for the spec.)

### 7.4 Performance budget

The full test suite (Phases 1–7) should run in under 60 seconds on a
modern laptop. Per-invariant rough budgets:

- Jones up to 10 crossings: well under 1s/knot.
- HOMFLY via webs up to 10 crossings: under 5s/knot.
- sl(N) via R-matrix on braids of width ≤ 4: under 5s/braid.
- Colored Jones `J_3` up to 6 crossings: under 30s/knot.
- Colored Jones `J_4`: can be slow; mark these tests with
  `@pytest.mark.slow` and exclude from default runs.

---

## 8. Command-line interface

`knots` should expose a single CLI binary that wraps the library.
Suggested interface (using `typer`):

```
$ knots jones --braid "1 1 1"
−q^{-4} + q^{-3} + q^{-1}

$ knots homfly --braid "1 1 1"
−a^{-4} + 2 a^{-2} + a^{-2} z^2

$ knots sln --braid "1 1 1" -N 3
q^{-2} + q^{-6} − q^{-8} + q^{-10} − q^{-14}

$ knots colored-jones --braid "1 1 1" --color 3
... (computed value)

$ knots kauffman --pd "[[1,4,2,5],[3,6,4,1],[5,2,6,3]]"
... (computed value)

$ knots all --braid "1 1 1"           # all five invariants
jones:        ...
homfly:       ...
sl_2:         ...
sl_3:         ...
sl_4:         ...
J_3:          ...
kauffman_f:   ...
```

Flags:
- `--braid 'w'`: braid word in `σ_i` notation (`"1 -2 1"`) or `σ` notation.
- `--pd '[[…], …]'`: PD code in KnotAtlas format.
- `--knot 3_1`: look up in the standard library.
- `--latex`: emit LaTeX-formatted output.
- `--variable q`/`--variable t`: choose Jones variable.

---

## 9. Phased implementation roadmap

Build the project in **eight phases**. Each phase is self-contained —
the tests at the end of a phase must pass before moving on.

### Phase 1: Algebra layer — `knots.algebra`

- Implement `LaurentPoly` with rational exponents, full arithmetic,
  substitution, and canonical form.
- Implement `quantum_int`, `quantum_factorial`, `quantum_binomial`,
  `universal_quantum_int`.
- Implement conversion utilities: `bracket_to_jones`, `homfly_to_jones`,
  `homfly_to_sln`, `qa_to_az`.

**Acceptance**: `tests/test_algebra.py` passes; includes the identities
in §5.1, §5.2.

### Phase 2: Diagrams — `knots.diagrams`

- `BraidWord` class with parsing, writhe, closure components.
- `PDCode` class with crossing manipulation, writhe, component count.
- `BraidWord.to_pd()` conversion.
- A small `knots.library.knots` of seed examples: unknot, Hopf link,
  trefoil, figure-8 (both as braid words and PD codes).

**Acceptance**: round-trip tests (braid → PD → braid, where reasonable),
plus invariants of the closure (writhe, number of components) match by
hand.

### Phase 3: Jones polynomial — `knots.invariants.jones`

- Recursive Kauffman bracket on PD codes (with memoization).
- Writhe-corrected Jones polynomial.
- Standard tests: unknot, trefoil, figure-8, Hopf, `5_1`, `5_2`.

**Acceptance**: matches §10 reference values for these 6 knots/links.

### Phase 4: Webs and MOY reductions — `knots.webs`

- `Web` data structure with planar embedding.
- PD-code-state → Web constructor (the function `build_state_web`).
- MOY local rules: circle removal, (1,1)-digon collapse.
- Closed-web evaluator with `N` symbolic.

**Acceptance**: hand-computed closed webs (single 1-circle, single
2-circle, theta graph `θ(1,1,2)`, two disjoint 1-circles) all evaluate to
the correct quantum binomials.

### Phase 5: HOMFLY via web calculus — `knots.invariants.homfly` ⭐

This is the showpiece. Build the full pipeline of §6.2.

- State enumeration over crossings.
- State → web construction.
- Web evaluation (Phase 4).
- Universal-HOMFLY assembly.
- `(q, a) → (a, z)` conversion in `qa_to_az`.
- Writhe normalization.

**Acceptance**:
- `homfly(3_1_right)` `=` `−a^{-4} + 2 a^{-2} + a^{-2} z^2`.
- `homfly(4_1)` matches the reference value.
- `homfly(unknot)` = `1`.
- Jupyter notebook `examples/trefoil_homfly_walkthrough.ipynb`
  reproduces the §6.2.3 intermediate values.

### Phase 6: sl(N) polynomial — `knots.invariants.sl_n` and `knots.rmatrix`

- Specialize HOMFLY: `sl_n(K, q, N) = homfly(K).subs(a=q^N, z=q−q^{-1})`.
- Implement Route B (R-matrix on braid closures) independently.
- Yang–Baxter and other consistency tests on the R-matrix itself.
- Cross-validation: Route A vs Route B for sl(2), sl(3), sl(4) on test
  knots.

**Acceptance**: Route A and Route B agree on all standard knots.

### Phase 7: Colored Jones — `knots.invariants.colored_jones`

- Temperley–Lieb basis and multiplication.
- Wenzl's recursion for `f_n`.
- Cabling of PD codes.
- Bracket-with-projector evaluator.

**Acceptance**: `J_2(K) = V(K)` for the test library, `J_3(3_1)`
matches published.

### Phase 8: Kauffman F polynomial — `knots.invariants.kauffman_f`

- Recursive Dubrovnik-skein expansion.
- Loop value `μ`, framing correction.
- Reidemeister III invariance test.

**Acceptance**: matches the table in §10 for `3_1` and `4_1`; Reidemeister
III invariance holds on small examples.

### Phase 9 (polish)

- CLI (`knots.cli`).
- The `knots all` driver.
- Examples notebook(s).
- Documentation polish, README, `examples/README.md`.

---

## 10. References and reference values

### 10.1 Bibliography

Primary references:

- Murakami, H.; Ohtsuki, T.; Yamada, S. **"Homfly polynomial via an
  invariant of colored plane graphs"**, *L'Enseignement Mathématique*,
  44 (1998), 325–360. — the original MOY web calculus.
- Cautis, S.; Kamnitzer, J.; Morrison, S. **"Webs and quantum skew Howe
  duality"**, *Math. Ann.*, 360 (2014), 351–390. — modern formulation.
- Kauffman, L. **"State models and the Jones polynomial"**, *Topology*,
  26 (1987), 395–407.
- Kauffman, L. **"An invariant of regular isotopy"**, *Trans. AMS*, 318
  (1990), 417–471. — original Kauffman polynomial.
- Reshetikhin, N.; Turaev, V. **"Ribbon graphs and their invariants
  derived from quantum groups"**, *Comm. Math. Phys.*, 127 (1990),
  1–26. — quantum-group framework.
- Kirillov, A.; Reshetikhin, N. **"Representations of the algebra
  `U_q(sl(2))`, q-orthogonal polynomials, and invariants of links"**,
  1989. — colored Jones via R-matrices.

Online resources:

- The Knot Atlas: <http://katlas.org/wiki/Main_Page> — PD codes and
  invariant values for all knots up to 12 crossings.
- KnotInfo: <https://knotinfo.math.indiana.edu/> — searchable database.

### 10.2 Reference values (the test target set)

All values use the conventions of §3. Where a knot has a chirality
choice, both right-handed and left-handed values are listed. `K*`
denotes the mirror of `K`. The left-handed `3_1` is the convention used
by KnotInfo, KnotAtlas, and the Rolfsen table.

**Unknot**:

| Invariant | Value |
|---|---|
| Jones `V` | `1` |
| HOMFLY `P` | `1` |
| sl(N) `X_N` (normalized to unknot = 1) | `1` |
| Colored `J_n` (normalized to unknot = `[n]_q`) | `[n]_q` |
| Kauffman `F` | `1` |

**2-component unlink**:

| Invariant | Value |
|---|---|
| Jones `V` | `−t^{1/2} − t^{-1/2}` (or `−q − q^{-1}` in `q` with `t = q^2`) |
| HOMFLY `P` | `(a − a^{-1}) / z` |
| Kauffman `F` | `μ = (a − a^{-1})/z + 1` |

**Right-handed trefoil** (closure of `σ_1^3`, writhe `+3`):

| Invariant | Value |
|---|---|
| HOMFLY `P` | `−a^{-4} + 2 a^{-2} + a^{-2} z^2` |
| Jones `V(t)` | `−t^4 + t^3 + t` |
| sl(2) `X_2(q)` via `a = q^2` | `−q^{-8} + q^{-6} + q^{-2}` |
| sl(3) `X_3(q)` via `a = q^3` | `−q^{-12} + q^{-8} + q^{-4}` |
| sl(4) `X_4(q)` via `a = q^4` | `−q^{-16} + q^{-10} + q^{-6}` |
| Colored `J_3` | (compute and store; cross-validate with KnotAtlas) |
| Kauffman `F` | (compute and store; cross-validate with KnotAtlas) |

**Left-handed trefoil** = mirror of the right-handed: substitute
`a → a^{-1}` (HOMFLY), `t → t^{-1}` (Jones), `q → q^{-1}` (sl(N)). So
`V(3_1_left)(t) = −t^{-4} + t^{-3} + t^{-1}` and so on.

**Figure-eight knot `4_1`** (writhe `0`, amphichiral — so the polynomial
is symmetric under the mirror substitution):

| Invariant | Value |
|---|---|
| HOMFLY `P` | `a^2 + a^{-2} − 1 − z^2` |
| Jones `V(t)` | `t^2 − t + 1 − t^{-1} + t^{-2}` |
| sl(2) `X_2(q)` | (compute from HOMFLY at `a = q^2`) |
| sl(3) `X_3(q)` | (compute from HOMFLY at `a = q^3`; should be symmetric under `q ↔ q^{-1}`) |
| Kauffman `F` | (compute and store) |

**Right-handed knot `5_1`** = right-handed `(2, 5)` torus knot, closure
of `σ_1^5`, writhe `+5`. **Closed-form recipe** (use as a generated
test):

```
For the 2-strand braid closure σ_1^k:
    σ_1^k = q^k · I  +  ((-1)^k q^{-k} - q^k) / [2]_q  ·  H

    in the 2-strand tangle algebra. Closing and applying
    [N-1] = q[N] - a gives a closed-form HOMFLY value
    parametrized by k (and writhe k).
```

The implementation should derive and verify the values for `5_1`, `7_1`,
`9_1` from this recipe and check they agree with the state-sum
computation.

**Knot `5_2`** (writhe `+5` in standard presentation): not a torus
knot; **compute via** `homfly(braid='1 1 1 2 -1 2')` (the standard
braid-word representation, or equivalently `5_2` from
`knots.library.knots`) and cross-validate against KnotInfo.

**Positive Hopf link `H+`** (closure of `σ_1^2`, writhe `+2`, 2 components):

| Invariant | Value |
|---|---|
| HOMFLY `P` | `(a^{-1} − a^{-3}) / z + a^{-1} z` |
| Jones `V(t)` | `−t^{5/2} − t^{1/2}` (right-handed; KnotInfo's `L2a1` may be the mirror) |
| Kauffman `F` | (compute) |

All HOMFLY values above were derived from the formula
`P(K)(a, z) = a^{-w(K)} · ⟨K⟩ / [N]_q` with `⟨K⟩` from the web-calculus
state sum (§6.2). Cross-check each one numerically before promoting it
to a hard-coded test value. The two most reliable derivations are:

1. *Hopf link by hand*: see Appendix A — the worked example contains
   each intermediate algebraic step.
2. *Trefoil by hand*: see §6.2.3 — the seven-step intermediate table.

Trust those two; verify everything else against them and against KnotInfo.

---

## Appendix A: A worked tiny example — Hopf link HOMFLY

To make sure the pipeline is wired up correctly, here is a complete
worked HOMFLY computation for the positive Hopf link, which has just
**two** positive crossings and is therefore much shorter than the
trefoil.

**Setup.** The positive Hopf link is the closure of `σ_1^2` in `B_2`.
Two positive crossings, writhe `w = +2`, two components.

**State enumeration.** Two crossings → `2^2 = 4` states:

| State | Weight | Resulting closed diagram |
|---|---|---|
| `(I, I)` | `q · q = q^2` | `σ_1^0` = identity 2-strand = closure is 2 unlinked circles |
| `(I, H)` | `q · (−1) = −q` | one crossing remains as identity, the other replaced by H |
| `(H, I)` | `(−1) · q = −q` | symmetric |
| `(H, H)` | `(−1) · (−1) = 1` | two H's stacked = H² (with a digon between) |

**Web evaluations.**

- `cl(I, I)`: two unknotted disjoint circles → `[N]^2`.
- `cl(I, H) = cl(H, I)`: theta graph `θ(1,1,2)` → `[N][N−1]`.
- `cl(H, H)`: stack two H's then close. The stacked `H · H = [2] · H` by
  the digon relation, and `cl(H) = [N][N−1]`, so this evaluates to
  `[2] · [N][N−1]`.

**Assembly**.

```
⟨σ_1^2⟩  =  q^2 · [N]^2  +  (−q − q) · [N][N−1]  +  [2] · [N][N−1]
         =  q^2 · [N]^2  +  (−2q + q + q^{-1}) · [N][N−1]
         =  q^2 · [N]^2  +  (q^{-1} − q) · [N][N−1]
         =  q^2 · [N]^2  −  z · [N][N−1].
```

**Normalize**. Divide by `[N]`:

```
⟨σ_1^2⟩ / [N]  =  q^2 [N]  −  z (q [N] − a)             (using [N−1] = q[N] − a)
              =  (q^2 − qz) [N]  +  a z
              =  (q · q − q · (q − q^{-1})) [N] + a z
              =  (q · q^{-1}) [N] + a z
              =  [N] + a z
              =  (a − a^{-1}) / z  +  a z.
```

**Framing**. Multiply by `a^{-w} = a^{-2}`:

```
P(Hopf+)(a, z)  =  a^{-2} ((a − a^{-1})/z + a z)
              =  (a^{-1} − a^{-3}) / z  +  a^{-1} z.
```

Sanity check against a published value: KnotInfo lists
`P(Hopf+)(v, z) = v / z − v^3 / z + v z` in `(v, z)` variables with
`v = a^{-1}`. With `v = a^{-1}`: `v/z − v^3/z + v z = a^{-1}/z − a^{-3}/z + a^{-1} z`.
**Matches.** ✓

This little example is an excellent extra unit test. Add it to
`tests/test_homfly.py`.

---

## Appendix B: Implementation tips and gotchas

1. **Always canonicalize before equality.** `q + q^{-1}` and
   `(q^2 + 1)/q` are equal mathematically but not as `sympy.Expr`
   objects. Run `sympy.simplify` (or your own `canonical`) before
   comparing.

2. **The `(q, a) → (a, z)` conversion** is the most subtle step in the
   HOMFLY pipeline. Develop and test `qa_to_az` against the trefoil
   computation BEFORE wiring it into the main pipeline. Otherwise
   bugs will manifest as "polynomial is correct but in the wrong
   variables" which is hard to diagnose.

3. **State explosion**: for a knot with `n` crossings, the naive HOMFLY
   pipeline computes `2^n` states. For `n = 12` this is `4096` states —
   slow but feasible. Above that, you need smarter algorithms (Hecke
   algebra trace, or web-level memoization across states). The library
   should support `n ≤ 12` out of the box and document the limitation.

4. **Planar embeddings**: when building a web from a state, the planar
   embedding (cyclic order of edges around each vertex) determines
   which reductions apply. Keep this data attached to the `Web` object
   from the start. Reconstructing planarity post-hoc is error-prone.

5. **Half-integer exponents**: the Jones polynomial conversion involves
   `q^{1/4}` if you go through the Kauffman bracket. Don't try to avoid
   this with substitutions like `q → q^4`; just support rational
   exponents in `LaurentPoly` from the start.

6. **Convention drift**: every textbook uses slightly different
   conventions. Pick the conventions in §3 and tag every formula in
   code comments with `# convention: §3.X`. When in doubt, fall back to
   the four reference computations: `P(unknot) = 1`, `V(3_1) = −q^{-4}
   + q^{-3} + q^{-1}`, `P(3_1) = −a^{-4} + 2a^{-2} + a^{-2} z^2`,
   `J_2(K) = V(K)`. These are the conventions baked into the test suite.

7. **Memoization**: many recursions revisit the same diagram. Memoize
   on a canonical PD-code hash (sort crossings + canonicalize edge
   labels). For braid-based inputs, memoize on the braid word.

8. **Testing partial results**: write tests that pin down intermediate
   values (e.g. "the bracket of the unsimplified trefoil web sum is
   `q^3 [N]^2 + (1 − q^2 − q^{-2}) [N][N−1]`"), not just final outputs.
   When something breaks, you want to know **which** step is wrong.

9. **Numerical sanity**: as a last-line check, the implementation should
   be able to numerically evaluate any of the polynomials by
   substituting `q = 1.5` (or any other generic real number) and
   confirm that the result is the same regardless of which route is
   taken (Route A vs Route B for sl(N), HOMFLY-then-specialize vs
   direct, etc.).

10. **Diagrammatic output**: at every step where the algorithm makes a
    diagrammatic choice (which crossing to resolve next, which web
    reduction to apply), log the choice and the resulting state as
    structured JSON. This makes the `trefoil_homfly_walkthrough.ipynb`
    notebook trivial to generate — the notebook is just a pretty-print
    of the log, with one SVG per step.

---

## Appendix C: Suggested first commit

Before any algorithms, the very first commit should set up:

1. `pyproject.toml` (Python 3.11+, dependencies as in §4.3).
2. `src/knots/__init__.py` with `__version__ = "0.1.0"`.
3. `tests/test_smoke.py`:
   ```python
   def test_import():
       import knots
       assert knots.__version__ == "0.1.0"
   ```
4. `README.md` (a short one-pager pointing at this document).
5. A GitHub Actions workflow (`.github/workflows/test.yml`) running
   `pytest` on every push.

Then Phase 1 begins.

---

*End of guide.*
