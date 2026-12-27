# 267 · One axis suffices if the state is cyclic

**Compare the probability of m=0 with 1/8.** This decides how many times the phase of a cyclic state turns on the great circle perpendicular to that axis. Take the [254 angular wave](../254-octupole/)

    f=x²+ω y²+ω² z²,     ω=(−1+i√3)/2,

allow any rotation or conjugation and normalize. Orient the circle by the right-hand rule about the measurement axis. Let D be the probability of +2 minus the probability of −2.

| Probability of zero | Result |
| --- | --- |
| Below 1/8 | Two turns, positive if D>0 and negative if D<0 |
| Exactly 1/8 | The path hits a zero. Winding is undefined. |
| Above 1/8 | Zero turns |

For example, use normals proportional to (t,1,1) with the displayed wave. At t=1 the central probability is zero and the phase turns twice backward. At t=2 it is 1/8 and two points of the circle have no phase. At t=3 it is 32/121 and the phase makes no net turn.

## Why one probability can decide it

The three absolute components of the unit normal must form a triangle for the phase to turn. The product in Heron's formula for its area reduces to (1−8P₀)/3, where P₀ is the central probability. The [exact calculation](PLAN.md#what-one-axis-keeps) also recovers the squared components, up to permutation, as three roots of a cubic. The other probabilities supply the sign.

Lower angular moments can lose the answer even here. For normals in the positive octant with squared components (5,5,32)/42 and (20,20,2)/42 the first three moments are identical. Only the second normal gives a turn. The fourth moment equals 6+4P₀.

## How it breaks

Take the larger class of pure degree-two states with zero mean angular momentum vector. [Two states in this class](PLAN.md#a-false-cyclic-match) can agree on every probability along the chosen normal. Both give P₀=9/80 and D=−√(133/6480). The cyclic state makes two turns backward. The other makes none. Examples exist arbitrarily close to a cyclic state whose circle contains a zero. A match to the five probabilities cannot by itself confirm cyclic symmetry.

Two more limited guarantees survive.

* **With zero mean angular momentum**, D²>1/18 guarantees two turns with the sign of D. This strict cutoff is sharp using D² alone. At equality the circle can hit a zero. No-turn examples approach that value.
* **With independent evidence of proximity to the cyclic family**, use the [error bound](PLAN.md#imperfect-data). Suppose a normalized state differs from a cyclic one by at most δ in root mean square over the sphere, with both root mean squares one after choosing a common phase convention. If each reported probability is within η of its true value, require |1−8P₀|>24δ+8η on the reported values. For a nonzero winding also require |D|>2δ+2η to give the sign.

## What sphere is this?

For a d orbital the angle labels a direction in space at fixed radius. For the spin-2 representation in [Xiao and colleagues, Fig. 1 and Methods](https://www.nature.com/articles/s41467-022-32362-5), five spinor components specify an angular function on a sphere of **internal directions** at one spatial point. Their cyclic representative has probabilities 1/3 and 2/3 at +2 and −1. The ideal internal function then turns twice forward.

That calculation cannot establish a spatial vortex winding or what state an experimental preparation achieved. Their [rotation test](https://www.nature.com/articles/s41467-022-32362-5#Fig3) examines phase information missing from one set of populations. The four points of a Majorana constellation also differ from the eight zeros of the angular function here.

## Exact checks

Both implementations agreed on [1,160 orientations](orbits.csv) and [14 controls](controls.csv). The endpoint test with δ=.01 and η=.001 issued **6,368 correct decisions**, abstained 2,912 times and gave no incorrect decisions. The grid and eight error patterns per orientation are deterministic tests. Their counts do not estimate a success probability. All forecasts passed.

In the orientation table χ=−1 means conjugation. The s columns add the two probabilities with that absolute m. Divide the d columns by √(3N), with N=x²+y²+z² for the integer normal, to get their positive-minus-negative differences. A blank w denotes an undefined winding. The last column counts decisions out of eight. The controls give the three compared counts for error rows, the two windings and P₀ for conjugation, and D² and the two P₀ values for the moment pair. The false and edge rows give the parameter, P₀ and D².

Run `python run.py 267` and `python -B experiments/267-cyclic/check.py --details`. The [driver](cyclic.py) projects in the measurement frame. The [checker](check.py) computes four moments by differentiating rotations of the quadratic forms.
