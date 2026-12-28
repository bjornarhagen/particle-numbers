# How much can two exact measurements miss?

[Follow-up guide](../../FOLLOWUPS.md) · [Formal statement](SharedWaves.lean) · [Earlier range theorem](../../experiments/677-reach/proof/) · [Credits](../../SOURCES.md#follow-up-methods)

Imagine a function that takes a waiting time, a frequency limit, a brightness curve and a table of powers indexed by signed frequency. The winding starts at zero. Can the function always return the winding after the wait?

**At a wait of π/2, even exact inputs can leave at least three possible answers, −1, 0 and 1.** Different waves give the function the same inputs. Each full wave still has a unique answer whenever the winding is defined. The missing information is in the complex coefficients.

## What Lean checks

For any real wait t outside the integer multiples of π and any nonnegative integer N, there is a finite band and a finite family of launches with these properties.

* Each coefficient list c vanishes outside one common band −K through K. Every launch has winding zero.
* At each fixed position x, every launch has exactly the same squared magnitude. Each signed frequency j also has the same power across the family. The circle cannot be realigned separately for each wave.
* At that same wait, every family member has one defined winding. Together they cover **at least** every integer from −N to N.

The band and the common measurements may depend on N and t. Different targets can require different family members. At an integer multiple of π the evolution is a translation, so only zero can follow zero. For N = 0 a constant wave works at every wait.

The free equation acts on the same coefficients at the two times.

$$
f(x)=\sum_{j=-K}^{K} c_j e^{ijx},\qquad
g(x)=\sum_{j=-K}^{K} c_j e^{-ij^2t}e^{ijx}.
$$

Both waves must avoid zero at every position. [Study677.Reads](../../experiments/677-reach/proof/Statement677.lean) uses the change of a continuous logarithm over one lap. A change of 2πi gives one positive turn. Zeros **between** observations are allowed. This definition uses the entire circle.

In [SharedWaves.lean](SharedWaves.lean), start with `SharedRange` for the order of the choices. Then read `shared_waves`, `only_zero`, `clock_iff` and `zero_range`. The examples `half_pi` and `no_pi` distinguish the two clocks. The statements `deterministic` and `no_predictor` distinguish knowing the coefficients from knowing the two measurements. Even a deterministic prediction rule chosen for a particular nonreturn wait fails on some band and launch.

## Three different guarantees

| Question | What the argument supplies |
| --- | --- |
| [Study 677](../../experiments/677-reach/) | Fix K first and keep only the starting winding. At a nonreturn wait all 2K+1 labels occur across launches. |
| [Written fixed-grid argument](../clock/PROOF.md) | Keep both measurements too. Group sites and choose one sign per group. A separate estimate gives a sufficient bandwidth and a small amplitude. |
| [Shared theorem](SharedWaves.lean) | The qualitative interval with both measurements fixed, using one sign per site and a common sufficiently small amplitude. Lean checks existence. |

In particular the last row does **not** take K = N. It does not certify the written bandwidth or amplitude estimates, occupied band edges, minimum precision, completeness of any particular class, finite numerical examples, cubic interactions or logic gates.

### Why a different construction works

1. [SharedClock](SharedClock.lean) chooses d from 2N+1 and 2N+2 so that d³t is outside the multiples of π. If both failed, the two consecutive cubes would force t itself to be a return. Fourier sums let the construction target one grid site at a time.
2. [SharedPacket](SharedPacket.lean) adds sign factors of the form 1 + iεsh(x) with h real and s equal to ±1. Their brightness is independent of s. Frequency separation and the matching signs of overlapping terms preserve the power at each signed frequency.
3. [SharedGrid](SharedGrid.lean) compares the perturbed curve with a polynomial whose roots move inward or outward. Compactness protects the deformation for sufficiently small positive perturbations. Positive real response counts inward here. The earlier grouped argument names its signs the other way around.
4. [SharedBuild](SharedBuild.lean) arranges N inward sites at launch with a common correction of order ε². At readout the order ε changes choose a subset S. One sufficiently small ε works for all the subsets. Shifting frequencies by −N gives starting winding zero and final winding |S|−N.

The project drew on the [earlier sign factors](../waves/CLOCKS.md), the [clock audit](../clock/AUDIT.md) and the formal winding definitions from 677. The written arguments and finite examples enter as background. The Lean proof builds its own witnesses.

## Replay from source

Use Python 3.12, [Lean 4.28.0](https://github.com/leanprover/lean4/releases/tag/v4.28.0) and Mathlib v4.28.0 at `8f9d9cff6bd728b17a24e163c9402775d9e6a365` with its [pinned dependencies](https://github.com/leanprover-community/mathlib4/blob/8f9d9cff6bd728b17a24e163c9402775d9e6a365/lake-manifest.json). The [677 setup instructions](../../experiments/677-reach/proof/README.md#replay-from-source) cover every external import. Keep the directory structure so the script can find those four earlier sources.

From the Particle Numbers root with the matching compiler on PATH and compiled dependencies on LEAN_PATH, run offline.

```sh
python3 -B followups/shared/check.py --negative-control
```

Alternatively, start at that same root and use an already prepared matching Mathlib checkout.

```sh
proof="$PWD/followups/shared/check.py"
cd /path/to/mathlib4
lake env python3 -B "$proof" --negative-control
```

[check.py](check.py) joins the four earlier and five new sources in dependency order and keeps only the external Mathlib imports. No compiled project proofs are needed. It checks the axiom reports for 62 earlier and 67 new declarations. Only `propext`, `Classical.choice` and `Quot.sound` are allowed. These counts include supporting lemmas.

The optional control repeats the check with one deliberately incorrect use of the π/2 witness at π. A successful run exits zero and reports both lines below.

```text
Checked 129 theorem reports including 67 shared-measurement declarations.
Negative control passed. Lean rejected the wrong wait.
```

The separate theorem `no_pi` proves the impossibility at π for N = 1. The rejection alone would only show that one proof has the wrong type. As with 677, this check trusts Lean and the imported libraries.
