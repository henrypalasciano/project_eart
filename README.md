# knots

Compute quantum knot/link polynomial invariants from braid words or PD codes:

- **Jones** (via the Kauffman bracket state sum)
- **HOMFLY-PT** (via MOY web calculus — the central case study — *and* an independent classical skein engine)
- **sl(N)** (by specializing HOMFLY, *and* independently via the sl(N) R-matrix + quantum trace)
- **colored Jones** `J_n` (via Temperley–Lieb / Jones–Wenzl projectors and cabling)
- **Kauffman F** (Dubrovnik) (via the unoriented skein)

All invariants share one pipeline:

```
knot/link diagram
  -> local diagrammatic rewrites at each crossing
  -> reduce closed diagrams via local rules
  -> evaluate the resulting scalar (a Laurent polynomial)
  -> framing correction -> ambient-isotopy invariant
```

The complete specification, mathematical conventions, and reference values live in
[`KNOT_POLYNOMIALS_GUIDE.md`](KNOT_POLYNOMIALS_GUIDE.md); the source LaTeX overview is
[`Knots.tex`](Knots.tex).

## Install / develop

```bash
uv sync --extra dev --extra validation   # create the environment
uv run pytest                            # run the test suite (~106 tests, <10s)
```

The `validation` extra installs `database_knotinfo` (the KnotInfo/LinkInfo
database snapshot) used by the systematic external validation
(`knots.validation`, `examples/knotinfo_validation.ipynb`).

## Quick start

```python
from knots import BraidWord, jones, homfly, sl_n, colored_jones, kauffman_f

tref = BraidWord.parse("1 1 1")     # right-handed trefoil = closure of sigma_1^3

jones(tref)            # -t**4 + t**3 + t
homfly(tref)           # -a**-4 + 2 a**-2 + a**-2 z**2     (as (a**2*z**2 + 2*a**2 - 1)/a**4)
sl_n(tref, 2)          # -q**-8 + q**-6 + q**-2
sl_n(tref, 3)          # -q**-12 + q**-8 + q**-4
colored_jones(tref, 3) # [3]-colored Jones (unknot -> [3]_q)
kauffman_f(tref)       # Kauffman F (Dubrovnik) in (a, z)
```

CLI:

```bash
knots jones   --braid "1 1 1"
knots homfly  --knot 4_1
knots sln     --braid "1 1 1" -N 3
knots all     --knot 3_1            # all invariants at once
knots homfly  --braid "1 1 1" --latex
```

## Architecture (five layers)

```
Layer 5  knots.cli, examples/                       CLI + notebooks
Layer 4  knots.invariants                           jones, homfly, sl_n, colored_jones, kauffman_f
Layer 3  knots.skein, knots.webs,                   web reduction, R-matrix, Jones-Wenzl,
         knots.rmatrix, knots.projectors            descending-diagram skein
Layer 2  knots.diagrams                             BraidWord, PDCode, braid -> PD
Layer 1  knots.algebra                              LaurentPoly (rational exponents), quantum integers,
                                                    FLINT-backed exact arithmetic (knots.algebra.fastpoly)
```

## Performance

The compute cores (skein recursions, MOY state sum, R-matrix quantum trace,
Temperley–Lieb / Jones–Wenzl algebra) run on exact FLINT arithmetic
([`python-flint`](https://python-flint.readthedocs.io)) — Laurent polynomials
and rational functions over Q in C — with sympy kept only at the public API
boundary (`LaurentPoly`).  Compared to the original all-sympy engines
(measured on the same machine; see `benchmarks/bench.py` and the validation
notebook):

| computation | sympy | FLINT | speedup |
|---|---|---|---|
| `colored_jones(5_2, 3)` | 42.7 s | 0.044 s | ~970x |
| `colored_jones(3_1, 3)` | 0.51 s | 0.009 s | ~57x |
| `kauffman_f(6_2)` | 0.31 s | 0.007 s | ~45x |
| `homfly_skein(6_1)` | 0.21 s | 0.007 s | ~30x |
| `homfly_via_webs(T(2,7))` | 0.90 s | 0.043 s | ~21x |
| `sl_n_rmatrix(6_1, N=4)` | 0.31 s | 0.017 s | ~18x |
| full test suite | 61 s | <9 s | ~7x |

Structural wins on top of the backend swap: the Kauffman bracket of a braid
uses a Temperley–Lieb transfer matrix instead of the `2^n` state sum, and the
colored-Jones trace multiplies the Jones–Wenzl projector in first
(`tr(P rho P) = tr(rho P)`), keeping every intermediate JW-compressed.
Previously infeasible values (`J_4`, `J_5`, 10-crossing Kauffman F, …) now
take milliseconds to seconds.

## Correctness

Every invariant is anchored on the guide's hand-computed values (trefoil §6.2.3, Hopf
Appendix A) and cross-validated by **genuinely independent algorithms**:

- HOMFLY via MOY webs **==** HOMFLY via the classical skein (on the (2, n) torus family);
- sl(N) by specializing HOMFLY **==** sl(N) via the R-matrix quantum trace (N = 2, 3, 4);
- Jones via the Kauffman bracket **==** Jones derived from HOMFLY;
- colored `J_2` (Jones–Wenzl) **==** the sl(2) polynomial;

plus R-matrix Yang–Baxter/`R R⁻¹ = I` checks, Reidemeister/Markov-move invariance of the
Kauffman F polynomial, mirror relations, and the Alexander polynomial identifying `6_1`.

On top of the internal cross-checks, the library is validated **systematically against
KnotInfo/LinkInfo** (`knots.validation`): for every tabulated knot and link in range we
compute Jones, HOMFLY-PT, Kauffman, Conway, Alexander, and the determinant *from
KnotInfo's own braid word* and match the row's tabulated values (up to documented
convention translations).  The colored Jones polynomial is checked against the
**Rosso–Jones formula** for `(2, 2p+1)` torus knots up to color `n = 5`.  The full
executed report is [`examples/knotinfo_validation.ipynb`](examples/).

See [`examples/trefoil_homfly_walkthrough.ipynb`](examples/) for the trefoil HOMFLY-via-webs
computation reproduced step by step.
