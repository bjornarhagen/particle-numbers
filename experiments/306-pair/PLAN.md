# 306 · Which turns can occur between two guaranteed readings?

[299](../299-transient/) tried to show that every winding
is possible at each of a class of late times on the
[293](../293-forecast/) ring. The test failed at many of
them. This time we try to prove that the actual set of
answers is smaller there.

## Predictions after seeing the signs in 299

Use the notation of 299. Start the damped wave flat with

    u(0,x) = 1,       u_t(0,x) = i [2 sin(x/4)+sin(x/2)+P_x(x)].

The smooth real primitive P is periodic on the 8π ring, with
ε=(mean |P|³)^(1/3). Keep the starting coefficients through
any finite d≥2 unchanged. At times 4π,8π,… the winding
is −1 for ε≤2⁻⁴². Each launch eventually keeps that value.

Fix τ outside 2πℤ. At T=8πk+τ ask for the set of **defined**
windings. Put θ=(2π+τ)/4. Use the two integrals J(θ),J(θ+π)
from 299. For every sufficiently large k, then for every
sufficiently small positive upper bound on ε, predict these
**exact sets**. The bound can depend on T.

| First sign | Opposite sign | Q₊, Q₋ near x₀ in 299 | Possible windings |
| --- | --- | --- | --- |
| Same nonzero sign | Same | Opposite | Every integer by 299 |
| Negative | Positive | Both positive | −1, 0, +1 |
| Positive | Negative | Both negative | Every integer ≤−1 |

No assertion is made if a J is zero. We impose no limit on
the peak height or on the energy in the pulses. Undefined
winding at a zero is a separate possibility by 293.

For example choose τ=8−2π and τ=8+2π, corresponding to
grid index 256 and its opposite. The saved intervals put
these in the second and third rows respectively. This is a
test of the broader conjecture from 299 with the same starting
family and quantifiers, now including all possible pulse shapes.

## Allow arbitrary tall peaks

Put α=1/4, G(z)=(17/16−|z|²)z, and let U be the original
solution (P=0). The damped equation is
[(∂_t+α)²−∂_x²]u=G(u). Fix T first and write

    Z = i exp(−αt)[P(x+t)−P(x−t)]/2,      C = u−U−Z.

Then ‖C‖∞=O_T(ε) throughout [0,T]. Indeed ‖Z(t)‖₃≤ε.
While |C|≤1 the spatial integral of |G(U+Z+C)−G(U)| is
bounded by a constant depending on T times
ε+ε²+ε³+‖C(t)‖∞, by expanding the cubic and applying Hölder.
The forced wave formula with zero initial data integrates
over intervals of length ≤2T. As in 299 the integral inequality
gives the asserted bound and closes the assumption for small ε.

For each observation position x put

    f_σ(x) = σ exp(−αT)P(x+σT)/2,      σ=±1.

Define L_σ(x),Q_σ(x) as in 299, replacing x₀ by x in the
paths. At time T,

    Im u = Im U + f₊ + f₋ + O_T(ε),
    Re u_x = Re U_x + Σ_σ [L_σ f_σ + Q_σ f_σ²]
                            + O_T(ε)(1+f₊²+f₋²).                  (1)

The constants are uniform over x and P, with no dependence
on the peak. Use the endpoint formula in 299 for the
derivative of the real part. On the σ path at time r the
leading imaginary displacement is exp(α(T−r))f_σ(x).
The other argument of P sweeps at speed two. Its L³ norm
in r on [0,T] is O_T(ε), uniformly in the starting point,
by counting full periods and a remainder. This also holds
for C on the path. Put both errors into E. In G the cost
of discarding them is at most a fixed multiple depending
on T of (1+f_σ²)|E|+|E|³, by the derivative bound for
the cubic. Integrating gives the remainder in (1) for
ε≤1. The retained term follows from

    Re[G(U+iY)−G(U)] = −Re U (2 Im U Y + Y²).

This excludes the possibility that unrelated distant peaks
overwhelm the quadratic term by hitting the opposite path.

## Two narrow windows

From 299, Re U(T) vanishes at x₀ near 2π and −x₀ near −2π.
Use two small fixed neighborhoods, called upper and lower by
the sign of Im U there. Throughout the upper window take
Re U_x≥1/8 and Im U≥1/2. Use opposite inequalities in the
lower one. These choices follow from the C¹ limit in 299,
keeping |Re U_x|≤1 as well. Away from the two windows
Re U is bounded away from zero, hence Re u keeps its sign
there for sufficiently small ε. At each endpoint the real
part keeps its original sign.

For the last two rows of the table, shrink the windows if
needed. Throughout the upper one the Q coefficients have the
specified signs and magnitudes ≥c exp(αT) for some c>0
independent of k. The weighted integrals in 299 converge
uniformly in x to the corresponding translates of J by
uniform tail decay. In the lower window Q_σ(−x)=−Q_{−σ}(x)
by reflection. In both windows |L_σ|≤C₁T for a fixed C₁,
since U is bounded. After choosing T make the coefficient
implicit in O_T(ε) in (1), including ε, smaller than 1/32.

**Both Q positive in the upper window.** The real part
is strictly increasing there and strictly decreasing below.
Indeed each possible negative contribution of a linear
term combined with its positive quadratic is at worst

    −(C₁T)² / [4(c exp(αT)−1/32)],

which tends to zero. Reverse signs below. Thus there are
exactly two simple zeros of the real part, one per window.
For a regular curve the winding counts positive imaginary
ray crossings with sign minus the sign of the real slope.
This follows by following a continuous argument cut at the
positive imaginary ray. Therefore only −1, 0, +1 can occur.

**Both Q negative in the upper window.** Wherever Im u≤0
in that window, f₊²+f₋²≥1/32 by (1). For
z=√(f₊²+f₋²) the upper bound

    Re u_x ≤ 1+1/32 + √2 C₁ T z − (c exp(αT)−1/32)z²

is negative for all z≥1/√32 once k is sufficiently large.
Divide by z² to see uniformity. In the lower window
Re u_x>0 wherever Im u≥0.

Compare the u arc in each window with the corresponding U arc
traced in reverse, closing the ends by straight segments.
Outside both windows straight deformation is safe by the real
part bound. Thus the two closed corrections add to the change
from −1. For the upper correction count crossings of the **negative**
imaginary ray. Only u contributes, each time moving to the
left, so every contribution is −1. For the lower correction
use the positive ray. Again only u contributes, each time
moving right, also −1. These crossings are isolated and finite
by transversality and compactness whenever u avoids zero.
The result cannot exceed −1.

## Attainment under the same constraints

Take both Q positive above. The unaltered launch gives −1.
To move the upper crossing into the lower half-plane use
a smooth compact pulse with f₊=−3 at a trial center p near
x₀. More precisely center P at p+T with peak −6 exp(αT)
and width h, as in 299. Remove the projection through d.
The pulse at p+2T is away from both windows for h small,
choosing the windows small enough at the start. Thus
Im u(T,p)<0. For the lower crossing the same construction
with the opposite sign at a second trial center q near −x₀
gives Im u(T,q)>0. We use |Im U|<2 at late times.

Each used center must actually be the corresponding zero
of Re u. Let p and q range independently through the two
windows. All shifted images stay away from these windows,
by the nonexceptional residue and the limiting zero locations.
The removed projection is O(h) for fixed d,T and the L³
norm is O(h^(1/3)), uniformly in positions. Equation (1)
and the real-part estimate apply for sufficiently small h.
Thus at the left and right edges Re u(T,p) has opposite
strict signs independently of q. The same holds for
Re u(T,q) independently of p. If using just p, the
intermediate value theorem supplies the required zero.
If using both, the rectangle argument of 293 gives a common
zero of these two real coordinates. The pulse dependence is
continuous for each h, and reversing one coordinate handles
opposite orientations. The untouched crossing, if any, keeps
its original imaginary sign since the displaced copies miss
both windows. The winding is 0 after flipping the upper
crossing alone, +1 after both.

Take both Q negative above. Any additional clockwise loops
can be made in the upper window as in 299. A large negative
value of one incoming profile gives a negative imaginary
part and negative real slope. Zero profiles give a positive
imaginary part and positive real slope. Use lengths giving
horizontal travel two in each part of the scaled coordinates,
start on the right and smooth the transitions. Center and
project as in the proof of 299. The return to the original
field outside uses the same nonexceptional residue. Thus all
integers ≤−1 occur, including −1 with no change.

## Checks fixed before scoring

In `sectors.csv` group the original pairs of [299](../299-transient/)
for l=1,…,402 by signs. For the first time use
τ=l/32−2π, then exchange the signs for τ+4π. Classify
strict signs only, counting an interval touching zero as
unresolved. Use both point intervals and enlarged intervals
for the surrounding cells, excluding the exceptional times
themselves in the latter. Use the same table for each group
of indices below. The results for all indices together are
known. This is a new use of them to count possible outcomes.
No new trajectory is involved.

* With the point intervals require 232 pairs permitting all
  integers, 137 pairs giving different restrictions at the
  two times, 33 unresolved. For enlarged intervals require
  208,132,62 in the same order. Before freezing this plan
  we corrected the first total from 209. The count in the
  full 299 table included the positive pair at l=0, which
  we exclude here. Require the index 256
  example in both, with the orientation stated above.
* **Why 137?** That integer stood out after reading 299.
  Separate the even and odd indices into grids with twice
  the spacing. Predict 68 and 69 strictly opposite point
  pairs in some order and 66 on each grid with the enlarged
  intervals. Include unresolved counts. As a further
  control enlarge each original point interval symmetrically
  by .1 before the sign tests. Predict strictly fewer than
  132 opposite pairs across the original 402. These are new
  guesses without a subgroup pilot. The counts depend on
  grid choice and proof allowances. This test uses no
  electromagnetic parameter.
* For internal sign controls use the slope bounds from (1)
  with |L_σ|≤8 and |Q_σ|≥4096 and the error coefficients
  ≤1/32. Test the positive-slope lower bound and the
  negative-slope upper bound on z≥1/√32 by exact arithmetic,
  including the constant 1/32 under the radical. Treat these
  as illustrative bounds. The large-time proof does not
  require |L_σ|≤8 at late times.
* In a local model use a=b=1, L_σ=0 and both Q equal to +1
  or both −1 in the upper window, with reflected signs below.
  For positive Q check all four choices of flipping imaginary
  signs at the two real zeros. For negative Q test 0 through
  6 extra clockwise rectangles using pulse level −2 on the
  lower leg, zero on the return. Check both displacements
  and total winding relative to the original −1.

Use standard Python in `pair.py` and a separate `check.py`
for the tables and controls. Reject each numerical prediction
at a miss and retain the other rows. The exact sets require
the proofs above and the earlier bounds of 293 and 299.
No explicit smallness radius for (1) or starting time beyond
which these restrictions hold is predicted.
