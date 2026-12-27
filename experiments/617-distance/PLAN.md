# 617 · How far can a passive parity signal travel?

Extend [614](../614-relay/) to every
fixed finite graph distance d≥2.
Use homogeneous real fields and
static reciprocal links with unit
diagonal in G and negative entries
−k on the links. Each of two inputs
connects to node 1, then follow
1,…,d. Node d is the output. Use
the same square-root launch and
resting blank nodes as 614. Read
the sign of y_d²−1 only.

## Construction and predictions

Compress the two inputs to their
symmetric coordinate 0. The hidden
antisymmetric coordinate has squared
frequency 2. Construct the path
G=Id−J on 0,…,d. J has zero
diagonal and positive neighbor
entries r₁,…,r_d. Each physical
input link has k=r₁/√2. Other
k values are the corresponding r.
Use a symmetric spectral measure
at endpoint zero with .495 mass
on each outer eigenvalue ±c₁.
Divide .01 equally over the other
d−1 distinct sites in symmetric
pairs ±cᵢ with zero included when
needed. Use orthogonal polynomials.

For 0<h<√2−1 rational use

    c(h) = 4h(1−h²)/(1+h²)².

Then 1±c are squares of odd ratios
after reduction. Take M the common
odd denominator and T=Mπ/√2. All
linear modes reverse at T. Put
P=∏rᵢ and let R be the limiting
displacement (y_d(T)−1)/a².

* Expect strictly negative R on
  opposite inputs, exactly

      −√2 P [1/det G − 3(−1)^d/det(4Id−G)].

* Take c₁ approaching .6 from below,
  all other positive cᵢ below .2.
  Predict a positive diverging R on
  matching inputs from the near 1:2
  resonance. Include both sum and
  difference frequencies. Test the
  other side too.
* Prove a sign guarantee for all
  sufficiently small amplitudes at
  each fixed design. Seek clock
  tolerance proportional to a^(1/(2d))
  from the missing lower powers of G.
  Bound the worst available signal
  as d grows. Count the cost of
  long common periods and tuning.
  Test deletion of the last link
  and reversal of its sign.

## Tables

Use standard Python. In tests.csv
iterate d=2,…,8, h₁ in order

    1/7, 6/37, 228/1405,
    1/6, 37/228, 1405/8658

with hᵢ=1/(18+2i) for i≥2.
Use exact fractions for construction.
Expect the closest approach on each
side to show the predicted signs.
Use all 42 cases even if the earlier
approaches fail. Append

    M product match opposite flip pole actual

to keys d,case (case=0,…,5).
Product is P. Match and opposite are
R on those launches. Flip is the
opposite response if only the last
coupling changes sign. Pole is the
predicted limiting residue for
(5c₁−3)R using the current eigenvectors.
Actual is (5c₁−3)R.

In controls.csv include direct full
nonlinear trajectories on two shorter
clock designs, without selecting by
coefficient. For d=2 take h₁=1/7.
For d=3 take spectral shifts
1−(7/13)² and 1−(47/65)², giving
T=65π/√2. Expect the resonance-side
challenge in the latter. For a=.0001
and .01 use all four sign pairs and
times T−a^(1/(2d)), T, T+a^(1/(2d)).
For the 48 rows in order

    d a4 s t shift

with a4=10000a, shift=−1,0,1, append

    limit predicted observed read hit

for R, R plus predicted clock leakage,
(y_d−1)/a², (y_d²−1)/a², and the
bit for correct sign at full precision.
Round all real table columns to
10⁻¹² in tests and 10⁻⁸ in controls.

Check the spectral coefficients
independently via a second construction
and a distinct forced-oscillator
calculation. Require agreement below
10⁻¹⁰ times max(1,absolute target)
and check signs even below that scale.
Compare two resolutions of each
nonlinear solver and require scaled
agreement below 10⁻⁵ on control
observables and relative energy drift
below 10⁻⁶. Retain failures and
separate fixed-design asymptotics
from practical performance.
