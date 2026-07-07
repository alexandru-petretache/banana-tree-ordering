# Reproducibility artifact

Companion code for

> **A Computational Test for Total Orderability of Graph Families by
> Degree-Based Topological Indices** (SYNASC 2026, PhD Special Session)

A single self-contained script, `reproduce.py`, regenerates **every**
quantitative claim in the paper from scratch and prints a `PASS`/`FAIL`
line for each. The script exits `0` if and only if all checks pass.

## What it verifies

| Section | Claim | Paper reference |
|---|---|---|
| **[A]** | the tuned exponential root `t* = 0.723694…`, `β* = 0.32339…`, and the `B(6,4)=B(8,3)` collision at `n=25` | Thm. 2 |
| **[B]** | `n = 25` is the *smallest* order at which any separation polynomial of `B(n)` acquires a root in `(0,1)` | Sec. III |
| **[C]** | first-collision minimality: `d²` at `n=31` (value 190), `d³` at `n=301` (value 49350), `(d−1)³` at `n=13` | Thm. 1, Table I |
| **[D]** | Table I verdicts: the (D)-condition margins `−1/4, −3/4, −19/16, −0.055, −0.059`; the failures; and the "orders but uncertified" sweep to `n≤1000` (`d⁴, d⁵, √d, d^{3/2}, d ln d, ln d, d·2^d, d^{−1/10}`) | Table I |
| **[E]** | Cor. 2: firecracker and comb are type P — no separation-polynomial root in `(0,1)` — verified two independent ways (Descartes sign-count certificate to `n=2000`; exact Sturm-sequence root count to `n=300`) | Cor. 2 |
| **[F]** | the generalized-banana fixed polynomial: `m`-independent difference vector, balance, `Δ₁=2`, `P″(1)=−2`, and its root `t₀ = 0.9327273125…` isolated by sign-safe bisection | Sec. VII |
| **[G]** | the certified thresholds `β*_pow = 0.224546…` and `β*_exp = 0.762689…` as roots of their closed-form equations | Prop. 2 |

## How to run

```bash
pip install mpmath        # the only dependency
python3 reproduce.py
```

Runtime is about 40–60 s (the exact Sturm cross-check in [E] dominates).

## Method notes

- **Exact arithmetic throughout.** Degree multisets, separation-polynomial
  coefficients, and the Sturm root counts use Python's exact `fractions.Fraction`;
  transcendental quantities (`t*`, `t₀`, the (D)-condition margins, the
  `β*` thresholds) use `mpmath` at 50 decimal digits. The uncertified sweep in
  [D] uses exact integers for integer-valued indices and 50-digit `mpmath`
  (40-digit collision keys) for the rest — matching the paper's stated
  precision.
- **Two independent root tests.** `[E]` certifies "no root in `(0,1)`" both by
  the paper's own Descartes argument (≤ 2 sign changes, both consumed by the
  tree double root at `t=1`) and by an independent exact Sturm-sequence count on
  the open interval. Agreement of the two guards against an error in either.
- **No hidden inputs.** Every number checked against the paper is written as a
  literal in the check, and every graph family is generated from its
  definition, so the artifact is falsifiable: changing a paper claim without
  changing the mathematics makes a check `FAIL`.

## Files

- `reproduce.py` — the script (single file, no local imports)
- `README.md` — this file
