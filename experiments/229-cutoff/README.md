# 229 · The price of a finite launch bandwidth

For [156's continuum wave](../156-persist/), let M be the largest Fourier index allowed in a smooth imaginary velocity change. The actual angular frequency of mode M is M/4. Measure that velocity change by the half-order norm with allowance ρ. To reach winding below −2, the least possible cutoff satisfies

    ρ⁴ log M_min(ρ) → C²,       2.81797 < C² < 2.87568.

Here log is natural and C is the [225 half-order peak cost](../225-halforder/). The same growth law holds for any particular finite unit-step walk from 0 to −1 that visits a winding below −2, with distinct simple events.

**Halving a sufficiently small allowance multiplies the leading term of log M by 16.** Equivalently, the smaller allowance needs roughly the sixteenth power of the original cutoff on this logarithmic scale. Even a cutoff growing as any fixed power of 1/ρ will eventually fall short. This is an asymptotic statement. It gives no numerical guarantee for a specified finite ρ.

## Why it takes so many modes

The [227 proof](../227-transition/) requires two large velocity values at the particular sites feeding the moving event. At order one half, modes through M contribute only about 8 log M to the squared norm of a single point evaluation. The average at two separated sites has about half that strength. Meanwhile some of the available launch norm must go toward changing how those two values affect the field. Optimizing this split gives the threshold above.

The [upper proof](PLAN.md#choose-space-for-the-finer-pulses) leaves room above a first group of harmonics to set the order of the crossings with narrower pulses. It then explicitly removes all harmonics beyond the allowed cutoff. The real and imaginary parts need separate error estimates because only the imaginary part has the direct velocity term. These estimates keep the timing errors smaller than the intended time differences. The cutoff applies only at launch. The subsequent nonlinear evolution is unrestricted.

## What an extra peak cap costs

Impose a peak limit c/ρ and write r=(c/C)². At order one half, the limiting bandwidth cost **divided by C²** becomes

| r | Normalized bandwidth cost |
| ---: | ---: |
| 5/4 | 25/16 |
| 4/3 | 4/3 |
| 3/2 | 9/8 |
| 2 or more | 1 |

Below r=2 and above r=1 the factor is r²/[4(r−1)]. At r=1 any successful sequence needs ρ⁴ log M to diverge. Existence at that exact cap is open. Below r=1 even unlimited bandwidth cannot overcome the peak constraint for sufficiently small ρ.

[Thresholds](thresholds.csv) also covers orders approaching one half from above. The column g is the ratio of the scaled excess order to the [227 threshold](../227-transition/). At g=3/4, the first tested r with finite bandwidth cost was 3/2. At g=1 all five require unbounded ρ⁴ log M on any successful sequence. The label `infinite` excludes a finite limiting cost only. For the exact obstruction and boundary cases see the [plan](PLAN.md#predictions).

## Replay and scope

All 96 [comparisons](controls.csv) passed. These cover the derived thresholds, logarithm enclosures and [scale controls](scales.csv). They do not simulate the extreme bandwidth launches. The existence result depends on the analytic estimates and on 227's requirements.

Use `python run.py 229` for a new build and `python experiments/229-cutoff/check.py --details` to verify the tables. The checker inverts the constrained budget independently and recomputes the logarithm series by Horner evaluation.
