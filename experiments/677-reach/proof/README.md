# What Lean checks in study 677

[Study](../README.md) · [Short proof and example](NOTE.md) · [Exact statement](Statement677.lean) · [Sources](../../../SOURCES.md#study-677)

**Pick the wait and the band first.** Let K be a nonnegative integer. Prepare a complex wave using integer frequencies from −K through K. Give mode j the phase factor exp(−ij²t) over the real wait t. Which windings can follow an initial winding of zero?

| Wait | Possible readings |
| --- | --- |
| t is an integer multiple of π | Only 0 |
| Every other t | Every integer from −K through K, inclusive |

[Study677.study677](Statement677.lean) is an equivalence. For each K, t and target n, it asks whether **there exist** coefficients giving the two readings. One coefficient list determines both endpoints. Different targets may require different lists. This includes K = 0, negative waits and waits arbitrarily close to a return.

`Reads` requires a nonzero value at every position and a continuous complex logarithm along the real line. Its change over one lap must be 2πi times the reported integer. The zero function fails this test. A wave with zero net turns can pass it. Zeros between the two observation times are allowed.

## How the parts fit

1. [Revival](Revival.lean) constructs and compares continuous lifts. At t = mπ, j² and j have the same parity, so the effect is a translation. Changing the start of the lap preserves winding.
2. [Attainment](Attainment.lean) builds a launch for each sign and target. At exact resonance an extra first harmonic keeps the even curve away from zero. Compactness allows a small sine perturbation. At readout the resulting curve deforms to the desired mode without touching zero.
3. [Range677](Range677.lean) turns the wave into a polynomial by multiplying by the Kth power of the circle coordinate. Counting roots inside the disk and subtracting K gives both bounds. The construction supplies the reverse inclusion.
4. [Statement677](Statement677.lean) expands the Fourier sums and relates the two definitions of reading. It also checks the sign convention and the distinction between π/2 and π for K = 1.

The check covers the **qualitative free equation**. The explicit size and switching rule in the [quantitative argument](NOTE.md#an-explicit-choice-near-a-return), loss of precision, cost estimates, cubic stability estimate and saved simulations are outside this statement. A [second Lean proof](../../../followups/shared/) uses these four files to address the stronger shared-measurement question.

## Replay from source

Use [Lean 4.28.0](https://github.com/leanprover/lean4/releases/tag/v4.28.0) and [Mathlib v4.28.0](https://github.com/leanprover-community/mathlib4/releases/tag/v4.28.0) at `8f9d9cff6bd728b17a24e163c9402775d9e6a365`. Use the package revisions in its [Lake manifest](https://github.com/leanprover-community/mathlib4/blob/8f9d9cff6bd728b17a24e163c9402775d9e6a365/lake-manifest.json). The check uses Python 3.12 with the standard library. No proof objects, compiler or library caches are distributed here.

If the matching compiler is on PATH and the compiled Mathlib and dependency directories are already on LEAN_PATH, run from the Particle Numbers root, offline.

```sh
python3 -B experiments/677-reach/proof/check.py
```

Alternatively, use a matching Mathlib checkout with its Lake environment. The following example starts in the Particle Numbers root. Replace the checkout path. Use the matching toolchain from the Mathlib checkout. The cache step can download libraries and dependencies. Skip it if the imports are already built. Keep the pinned manifest.

```sh
proof="$PWD/experiments/677-reach/proof"
cd /path/to/mathlib4
git rev-parse HEAD
lake env lean --version
lake exe cache get Mathlib.Analysis.Complex.CoveringMap Mathlib.Topology.Homotopy.Lifting Mathlib.Analysis.Convex.Contractible Mathlib.Tactic.Ring Mathlib.Tactic.Positivity Mathlib.Tactic.Linarith Mathlib.Analysis.Complex.Polynomial.Basic
lake env python3 -B "$proof/check.py"
```

[check.py](check.py) reads the four files in the order above, collects the Mathlib imports and sends the combined bodies to Lean on standard input. Local proof imports are removed so an old compiled copy cannot supply a theorem. The script checks the reports from `#print axioms` for all 62 theorem declarations, allowing only `propext`, `Classical.choice` and `Quot.sound`. A successful run ends with `Study677.study677 and all 62 declaration checks passed.` These declarations include supporting lemmas. The check trusts Lean and its imported libraries. It does not rebuild Mathlib or certify that these definitions describe a physical experiment.
