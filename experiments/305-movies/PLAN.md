# 305 · Can a randomly chosen movie reveal a prime?

Use one pure mode of [27](../27-revivals/), at calibrated gain
and starting phase. Write e(t)=exp(2πit), x in turns and time
in units of one quadratic revival after removing the carrier.
The hidden integer n≥2 gives the movie

    e(nx−νₙt),    νₙ=n²   or   νₙ=2R(√(R²+n²)−R),   R>0.

We also allow the still picture at t=0. Ask for prime versus
composite. The observer may make private random choices and
select each measurement using all previous noisy reports.

**Prediction.** With uniformly bounded expected observation
count and a fixed positive level of independent uniform errors,
no such rule is at least 1/2+γ correct on every n for any fixed
γ>0. In fact any binary label admitting that confidence in this
model can also be read by a single fixed weighted average with
some strictly positive margin. The weight can be complicated.
This is a statement about available information. It gives no
savings in laboratory effort.

## The class of measurements

An observation can integrate products of the arrows and their
conjugates, possibly at different places and times, against
fixed finite complex measures. Products may include fixed
references. Use any finite number of these integrals followed
by continuous processing to obtain one real number. Require
processing continuous on the entire closed product of disks
bounded by the weights' total variations, including its
boundary, even where the ideal wave never goes. Allow
angular reports for a unit arrow with directions modulo one.
Use independent uniform errors on [−ε,ε] for fixed ε>0,
wrapping angular reports modulo one with ε<1/2 there. No
exact intermediate report reaches the observer.

The seed and the preceding reports determine all settings.
Use measurable rules and measure kernels (the measure of each
Borel set is measurable in the settings). At each history
the number of terms, times and gains may be chosen anew,
with finite measures of finite total variation. We need no
common bound on those finite costs. Fix R within a term. The
parameters may depend on the history but receive no separate
information about n. Growing preparations supplied with n,
as in [292](../292-chords/), are outside this model.

## Reduction to a single fixed weight

Use scalar sequences of the form

    A(n)= ∫ e(nu+n²v) dμ(u,v)

on the two-dimensional torus of positions and negative times,
with μ a finite complex measure. Sums, products and conjugation
stay in the class by addition, convolution and reflected
conjugation of measures. Every sequence tending to zero is
uniformly approximable in this class. Indeed each single-index
indicator at k uses density e(−ku) du at v=0. Truncate a
vanishing sequence to finitely many indices.

Quadratic movie integrals already have this form by combining
their phases as in [300](../300-aperture/). For finite radius,

    0 < νₙ−(2Rn−2R²) = 2R³/(√(R²+n²)+n) ≤ R³/n.

Replace each such frequency by 2Rn−2R². Absorb its constant
term in the weight. For each fixed history this gives A plus
a sequence tending to zero by dominated convergence, even
when the integration times have no fixed bound. If only the
finite-radius law is available these approximants all use v=0.

### Why random choices and adaptive settings still fit

Let P(n) be the probability of saying yes. Given any target
uniform accuracy, first cap the number of observations at m.
The worst change is bounded by the uniform expected number
divided by m. Pad shorter paths with unused reports. Absorb
all random choices except measurement errors into a seed z.

At fixed seed and report vector y, all measurements are fixed.
The joint density against seed law times ordinary volume in y
is the product of the m error densities centered on the true
answers for this history. Read wrapped coordinates in [0,1).
Replace each box error density by a continuous nonnegative
probability density with compact support within arbitrarily
small L¹ error δ, for example by averaging small translations.
Use a periodic density for angles. The total probability
changes by at most mδ by telescoping and integrating later
readings first as in [296](../296-look/). Keep a common finite
upper bound C on these densities.

Cut reports to a finite box with uniformly small lost probability.
At each history every ideal scalar answer is bounded over n,
since its integrals have bounded range there and subsequent
processing is continuous. For the first report take the
supremum over n, a measurable finite function of the seed.
Choose a cutoff making the tail small, allowing for the compact
noise support. For the next report restrict earlier coordinates
to their chosen finite boxes. The reference measure there is
finite and the prefix density bounded by C to the power of
the prefix length. Again the set where the supremum exceeds a
growing cutoff has measure tending to zero. Induct finitely.

On this finite path domain also discard histories with too
many integrals or too large total variation, at arbitrarily
small uniform probability cost using the bound Cᵐ. Pad the
remaining histories to a common number of integrals. At each
path the smoothed density times the zero-or-one decision is
a continuous function of the real and imaginary parts of these
integrals, bounded by Cᵐ. Extend it to a common bounding cube
by projecting each complex coordinate to its closed disk.
For a wrapped report the density is
continuous on the unit circle. Extend to the disk by multiplying
the value at the direction by min(1,radius), setting zero at
the origin. This includes a report of the direction of a pure
unit arrow. A discontinuous phase detector for arbitrarily
faint light is a different assumption.

Replace each finite-radius integral by its linear-frequency
approximation with the first b residual terms restored exactly.
The coefficients come from measurable kernels of uniformly
bounded variation for fixed b. The values equal the original
integral through b and the linear approximation thereafter.
They stay in a common compact cube. Approximate the continuous
function on that cube by multivariate Bernstein polynomials
of degree b per coordinate. These are averages of function
values on a grid, with independent binomial probabilities
after rescaling each variable to [0,1]. Their uniform convergence
for each path follows from uniform continuity and variances
at most 1/(4b) for the rescaled binomial counts.

Thus on each path the error tends to zero uniformly in n and
is bounded by 2Cᵐ. Its supremum over n is measurable. Dominated
convergence permits integration over paths. For fixed b the
resulting polynomial is a finite sum of products of the A
above with measurable bounded coefficients. Integrate their
measure kernels over the retained paths. The bounded variations
give a finite measure by Fubini. This proves P can be uniformly
approximated by one A. Take its real part.

If the correct answer has probability ≥1/2+γ everywhere,
approximating within γ/2 gives a fixed measurement deciding
the answer at threshold 1/2. Conversely a fixed measurement
with a positive uniform margin works in this observer model
by measuring its real part with enough gain, or repeating and
averaging independent readings. The representation can require
very large gain or a complicated measure.

## Why no such margin separates primes

Split the measure into points and an atomless remainder as
in [300](../300-aperture/). For the latter the mean of |A|²
tends to zero both along all positive integers and along the
primes. Indeed in the double integral for the square the phase
difference is nα+n²β. Unless both coefficients are rational its
exponential averages to zero. For primes this is the polynomial
case of [Rhin's theorem](https://doi.org/10.4064/aa-23-3-217-248),
stated in [Bergelson et al., theorem 2.1](https://people.math.osu.edu/bergelson.1/BKMS_PrimePowers.pdf#page=7).
Delete terms with zero coefficients before applying the theorem.
Pairs with both differences rational lie on countably many
shifted diagonals of product variation measure zero.

For ordinary integers and irrational β, average H consecutive
shifts of the exponential before summing. This changes the
average by O(H/N) on a range of length N. By Cauchy–Schwarz
the limiting upper bound on its squared magnitude is 1/H.
Indeed the diagonal terms give 1/H and each cross term averages
to zero by geometric summation at an irrational linear frequency.
Let H grow. For rational β and irrational α, split by residues
of the denominator of β and use geometric summation directly.

Retain finitely many point contributions with omitted total
variation <γ/8. Their real sum B differs from the probability
by <3γ/4 except where the atomless contribution has magnitude
≥γ/8. These exceptions have zero density among integers and
zero relative density among primes. Elsewhere B has distance
at least γ/4 from 1/2, with the correct side giving the label.

Write the finitely many phase coefficients in a rational basis
1,θ₁,…,θ_d, taking real representatives. Use a common positive
denominator L for all coordinates. On each residue class modulo
L the sum B is a continuous real function of the angles

    nθⱼ/L, n²θⱼ/L   modulo one,    j=1,…,d.

Along this class these angles are jointly uniform in the limit.
Every nonconstant integer harmonic gives a polynomial with an
irrational nonconstant coefficient even after substituting
n=Lk+r, by rational independence. Apply the preceding ordinary
integer argument and approximate continuous functions by
trigonometric polynomials as in 300. Each open box is therefore
visited with positive density. Removing the exceptions leaves
a dense set. For d=0 the function is already constant.

The continuous function thus avoids the open strip of width γ/2
centered at 1/2 throughout a connected torus. Its side is constant
on each residue class. Every uniformly reliable binary label is
periodic outside the stated sparse exceptions. As in 300,
a good prime p would force p(1+jL) for positive j onto the
prime side as well, too many composites to be exceptions.

## Checks before scoring

1. In `phases.csv` look at x=0,t=1/4 and n=2,…,256. The
   quadratic mode gives directions 0 for even and −1/4 turn
   for odd. At radii R=1/2,1,2 use the linear approximation
   to predict respectively four, two and one distinct directions
   as n varies. Find the first n for which the **unwrapped**
   discrepancy in turns is at most 1/64, checking all later
   cases through 256. Predict 2,16,128 by the exact square
   root formula. At and beyond these cutoffs, predict that
   rounding a reading with additional error ≤1/64 turn to the
   nearest predicted direction recovers respectively n modulo
   four, parity and the trivial label. At R=2 the same report
   zero already fits every n from 128 on with that allowance.
   Use integer comparisons by squaring. Report the counts of
   predicted directions, cutoffs and cases in range.
2. In `decisions.csv` try a two-step rule on the quadratic
   mode. Always measure direction at the origin. Read at 1/4.
   Continue only if the report lies closer to −1/4 than to
   zero on the circle. Otherwise say no. Choose q=3 or 5 by
   a fair coin. At time 1/q say yes if the absolute distance
   from zero is greater than 1/(2q). This favors odd counts
   passing a divisibility test. It omits special treatment of
   small primes. Use independent uniform angular errors with
   ε=1/16,1/8,3/16 turn. Record both conditional branch
   probabilities (if measured), first-step continuation and
   overall yes probability for representatives n=2,…,31.
   Verify repetition for all n through 121, including 19 and
   49. Predict identical probabilities for those two at all
   widths. At 1/16 predict probability one for every prime
   above five and for at least five composites through 121.
   For both larger widths predict strictly less than one for
   19. Use exact interval lengths. Separately form the fixed
   spatial reading at points k/30 with weights

       wₖ = Σ_{r=2}^{31} P(r) e(−rk/30) / 30,   k=0,…,29.

   Require agreement with the adaptive yes probability for
   every n from 2 through 121 to absolute error below 10⁻¹⁰.
   Orthogonality gives exact equality in the ideal calculation.
   This spatial reading is built from all thirty probabilities.

Use standard Python in `movies.py` and independent `check.py`.
Reject each prediction at a contradiction and keep all rows.
Numerical ambiguity leaves the affected check open. The cutoffs
and controls are based on the formulas above. No numerical pilot.
The finite cases check visible patterns and limitations. The
reduction to a fixed measurement and conclusions about all
counts require the analytic argument.
