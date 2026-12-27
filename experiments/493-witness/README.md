# 493 · A tiny ripple makes five turns read as four

**The failure survives an error bound on the full
wave equation.** The camera at x=0 sees eight peaks
above the marker, then a ninth below. The
[single-marker reader](../490-ripples/) returns four.
The launch has exactly five turns.

We selected this case after [492's numerical
search](../492-break/). The new result is a check
of the continuous wave between samples and of the
effect of all omitted Fourier modes.

## What changed

On the ring of radius 2½ start with the angle

    5θ + .000003 sin(5θ).

Keep the usual unit length and inward velocity.
The added angle never exceeds three millionths
of a radian in magnitude. It repeats five times
around the ring and adds zero net turns. This
is an allowed smooth launch. It falls far below
the million-turn starting point of the proof in
490. The [pure-wave result](../489-order/) at five
turns assumes an evenly wound launch.

## Why the ninth return changes sides

The ripple introduces a component that is the
same everywhere around the ring, called the
**spatial mean**. To see where it comes from, put
z=5θ and δ=.000003. The initial field starts as

    exp(iz) + (δ/2)[exp(2iz)−1] + terms of order δ².

The mean starts close to −.0000015. The wave
equation allows that component to grow. When
the field is small the linearized mean equation
is a″+a′/2−a=0, which has a growing solution.
The nonlinear force couples the mean to the
oscillating components. We kept that force in
both calculations. The [measured mean](controls.csv)
exceeds .000645 at time 12 and .01460 at time 16.

At the ninth peak, near time 15.69561, the
camera sees the following signed contributions.
At this position the field stays real by symmetry.

| Part of the field | Approximate value |
| --- | ---: |
| Five-turn component | −.0219338 |
| Spatial mean | +.0115134 |
| All other components together | −.0000002 |
| Total | −.0104206 |

The positive mean cancels over half of the
negative five-turn component. Brightness is the
square of the total, about **.00010859**, below
the marker exp(−5π/2) ≈ .00038820. Subtracting
the mean from that same reading before squaring
would give about **.000481**, above the marker.
This comparison keeps the evolution fixed.
Removing the mean from the dynamics could change
the other components too.

## Does another reader get it right?

Yes. At this same camera [485's earlier
rule](../485-lap/) with [487's .007 high
gate](../487-small/#post-plan-deduction-about-the-high-gate)
gives five. The first five peaks clear their
thresholds. Peak six has height about .007942.
That is above .007 and below the stopping
threshold of about .014204. The field alternates
sign between peaks, so the intervening zeros
also clear the low gate. The original .01 high
gate misses peak six. This earlier rule needs
more brightness calibration than a single mark.

This is a counterexample to one reader. It does
not establish ambiguity for every reader or at
every camera position.

## Verification

The [proof and checks](PLAN.md) track the
nonlinear wave through time 16. Two polynomial
integrations use different equations, mode
cutoffs, step sizes and peak searches. Each
bounds its error by substituting its approximation
into the full equation, retaining terms outside
the computed frequency range. The uniform field
error bounds through time 16 are below 1.7 × 10⁻¹⁹
and 6 × 10⁻²² respectively.

Both calculations checked every interval for
possible stationary points of the field.
They agreed on all nine [peaks](tests.csv)
and five [control readings](controls.csv).
All planned comparisons passed. This is a
computer-assisted argument using rational
bounds. It has no formal proof-assistant check.

Run from this directory using standard Python.

```sh
python3 -B witness.py
python3 -B check.py --details
```

The first program rewrites the two tables.
The second independently computes the wave and
checks every entry. Omit `--details` for the
short report.
