# 437 · The smallest error that can change the result

At .45 the wave ends with two turns.
At .55 it ends with one. In both
cases a **smallest launch error**
exists that loses the prescribed
final profile. For a sufficiently
long preparation, we can get a
different permanent count for
arbitrarily little extra cost.

There is a distinction at the exact
minimum. The minimizing error sends
the wave to a nonuniform profile.
It might keep the original count.
If we insist on a uniform profile
with a different absolute count, we
can approach the same minimum from
above but never attain it.

These claims hold for errors in the
field and velocity that preserve the
[reflection and norm conventions](PLAN.md#fixed-ring-two-protected-settings).
We measure their size with the norm
H in (2), at launch. Only the initial
state can change. The evolution is
exact. The results apply to all
sufficiently large preparation times
T. [434](../434-finite/) separately
gives a safe radius starting at T=94.

## How to measure the distance

The launch adds two small motions to
a stationary wave with two dips.
The shared motion pushes both dips
out. The alternating motion pushes
one out and the other in. At setting
a the launch amplitudes are

    shared         (1−a) exp(−λT)
    alternating        a exp(−ΛT).

Both rates are about .46645. The
alternating motion grows slightly
faster. This matters even though
Λ−λ is only about 1.72·10⁻⁷.

Let Σ be the finite set of settings
s where the [limiting waves](../410-boundaries/)
end in nonuniform profiles. The
[bracket in 430](../430-bracket/)
puts at least one such setting
strictly between .45 and .55. We
do not yet know their locations.

For either starting weight a=.45
or a=.55, use the following rule.

1. For each s in Σ compute the
   signed shift

       h(s) = s [(1−a)/(1−s)]^(Λ/λ) − a.

   This moves onto the limiting wave
   at s while keeping the shared
   amplitude fixed by a time shift.
2. Take the smallest |h(s)| over
   **all** of Σ, including any
   settings outside the bracket.
   Call it d.
3. The minimum error is asymptotic
   to

       L_B d exp(−ΛT),      L_B ≈ 2.48667118.

   Here L_B is the H norm of one
   unit of alternating motion. The
   ratio to this expression tends
   to one as T grows.

The fastest mode also gives the
[direction of the error](PLAN.md#why-the-metric-singles-out-the-fast-mode).
Every nearly cheapest error, after
multiplication by exp(ΛT), approaches
the set of these nearest signed
shifts times the alternating state.
Other components cost extra in H.
A negative final alternating
coefficient would exchange the two
dips. For an odd uniform winding
it also reverses the sign at zero.
At either anchor even reaching zero
alternating coefficient already
costs too much to be closest.

## Why a different count costs as little

At the first point where a launch
leaves the basin of its prescribed
profile, the wave must settle on a
nonuniform profile. The [proof of
attainment](PLAN.md#can-the-exact-cost-be-attained)
uses decay of the freely moving
part of the field to show that a
cheapest such launch exists.

Each possible nonuniform profile
has [departures to two different
absolute counts](PLAN.md#which-complete-departures-do-we-need).
A nearby launch can follow the
approach to that profile, wait
near it and then follow the chosen
departure. This works even if changing
a alone only touches the boundary and
comes back to the same outcome.
It requires freedom to perturb the
reflected state.

## Three settings close to half

| Setting | Meaning |
| ---: | --- |
| .49999999953812 to .49999999953813 | The same cost in alternating amplitude to reach this setting from either anchor |
| .5 | Equal coefficients before the two exponential factors |
| .50000404356253 to .50000404356254 | Equal amplitudes at launch when T=94 |

The first row balances the two
costs at a shift of about .1000000183.
Thus at least one anchor has
L_B d ≤ .248667163639. We can also
[put the whole interval on this
one limiting motion](PLAN.md#erase-all-changes-with-one-choice-of-ratio)
with that same leading upper bound
on the worst scaled cost. All final
profiles then agree. A common
nonuniform profile is allowed.

The third setting cancels the two
initial field contributions at the
second dip. Their velocities still
differ. This setting reaches .55
only after about 1,166,239 time
units of preparation.

None of these comparisons locates
a switch or decides how many turns
survive at .5.

## Checks

The [generator](distance.py) and
[checker](check.py) agreed on all
18 [bounds](costs.csv) and 21
[comparisons](balance.csv). All
forecasts passed. The comparisons
use hypothetical locations spaced
10⁻¹⁰ apart around .5. The largest
of the smaller costs occurred five
steps below .5. Both tables use
units of 10⁻¹⁴.

Run `python3 -B experiments/437-distance/check.py --details`
from the project root. The two routes
use [427's certified input](../427-drift/coefficients.csv)
and different series for the powers
and logarithms. The [plan](PLAN.md)
gives the proofs and the table keys.
