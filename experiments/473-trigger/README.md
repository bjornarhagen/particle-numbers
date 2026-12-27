# 473 · Let the first drop set the clock

**Three cameras can count the starting turns without
knowing an upper limit.** Switch them on at launch.
Each records the first time the brightness drops to
half its starting value. The cameras may trigger at
different times.

This works for counts from one million upward on
[the damped ring](../457-nodes/). We keep the same
inward push and allow smooth changes to the starting
angles within the derivative bounds of 457. The
price is continuous observation from time zero and
increasing precision for earlier events.

## Read the timestamps

Place the cameras a third of a lap apart. Each watches
the raw squared length of its arrow. For a timestamp τ,
calculate

    2.5 × [π/(4τ) − 4/π − 1/4].

Average the three results, then round to the nearest
integer. Use time in the equation's units.

Why the corrections? More turns make the arrows
shrink faster. In a simple cosine motion the squared
length first reaches half at an angle of π/4. But the
push has already sent the arrows inward, so they
arrive earlier. After separating out damping, the
velocity accounts for the 4/π term. Damping itself
accounts for the 1/4. Leaving out both adds about
**3.81 turns** before rounding.

## One site can give the wrong count

Try one million turns and a starting angle change
of .26 sin(2θ) radians. Here θ measures angle around
the ring from the first camera. This ripple makes
the turns a little tighter there. In one
[allowed set of reports](tests.csv), the results
before rounding are approximately

| Estimate | Turns |
| --- | ---: |
| First site | 1,000,000.520008 |
| Three-site average | 1,000,000.000008 |
| Average without the corrections | 1,000,003.808107 |

The first camera alone is one turn high. Averaging
helps because the extra angle's slope averages to
zero around the ring. The [three-site bound](../471-early/PLAN.md#why-averaging-three-works)
controls what remains. Two opposite cameras can
give **exactly the same first times** at neighboring
counts when we change the ripple between launches.
The [proof](PLAN.md#how-could-this-fail) uses a
continuous change of ripple height.

## What does an early trigger cost?

Allow position errors of .005 in distance around
the ring. At elapsed time t, allow error .005t
in the continuously monitored brightness and
.005t² in the timestamp. Here are sufficient
clock accuracies from the [controls](controls.csv).

| Count | Approximate event time | Absolute time error that fits |
| ---: | ---: | ---: |
| 10⁶ | 1.96 × 10⁻⁶ | 2⁻⁴⁶ |
| 10¹² | 1.96 × 10⁻¹² | 2⁻⁸⁶ |
| 10¹⁸ | 1.96 × 10⁻¹⁸ | 2⁻¹²⁶ |

Adjacent counts can have the same reports with
clock errors of .26t² or brightness errors of .21t,
even on a ring with no ripple. The two powers of t
in the budgets matter. A single fixed clock resolution
cannot provide the guarantee for unbounded counts.
Nor can a fixed positive delay before the first look.

## What we checked

The [early motion estimate](PLAN.md#a-local-picture-up-to-the-event)
bounds the true nonlinear wave. We generated synthetic
timestamps within those bounds and checked that each
could come from a real first crossing with the allowed
errors. The [driver](trigger.py) finds the crossing
in scaled time. The [checker](check.py) works in
reciprocal time and uses a different brightness formula.

Both agreed on all 225 cases and five controls.
The three-site average was always correct. The first
camera alone missed 90 times, and dropping the two
corrections caused 225 errors. All forecasts passed.

    python run.py 473
    python -B experiments/473-trigger/check.py --details
