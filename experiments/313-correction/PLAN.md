# 313 · Why the traveling wave missed

The [307 predictions](../307-forcing/controls.csv) missed
all six traveling field targets of 4/n. Scaling the measured
error by n gave about 6.4 near time 2π. The even standing
errors were far smaller. We use those results to choose
what to explain, with new counts for the tests.

**Prediction.** Most of the traveling error at 2π comes from
the mean arrow turning out of the real line. A phase change
in the original fast wave alone gives far too small an effect.
There is a first correction of order 1/n for both launches.
For the standing wave the entire correction vanishes at the
times when the fast waves line up, including 2π for even n.
For the traveling wave part of the correction survives even
after the fast waves have disappeared.

## The fast correction

Keep the notation of [310](../310-settled/PLAN.md). In
particular u=z+v with z the spatial mean, r=exp(−t/4),
ω=n/4, ψ=nx/4, and the leading approximation is U+Z.
Set τ=ωt. Use integrals with variable upper endpoint t,

    A=∫₀ᵗ U²,      B=∫₀ᵗ U r,
    C=∫₀ᵗ (17/16−2U²−λ r²),

where λ=1 traveling and 3/4 standing. Use each launch's
own U. We predict v=Z+G/ω+O(1/ω²). In the traveling case
write χ=ψ+τ and use

    G/r = −i(C/2) exp(iχ) −i(A/2) exp(−iχ)
          +i(B/4) exp(2iχ).

For the standing wave use

    G/r = (1/4+C/2) sin(τ) exp(iψ)
          − (A/2) sin(τ) exp(−iψ)
          − (B/8) sin(2τ) exp(2iψ).

To see this, replace the mean-zero source for v in 310
by the mean-zero part of D(U+Z). It equals

    (17/16−2U²−|Z|²)Z − U² conj(Z) − U Z².

The source change in L² is O((1+t)exp(−t/8)/ω) uniformly.
First replace v by Z in D(z+v), using 310. The remaining
difference between z and U gains a factor |Z| by removing
the mean, since the pure constant contribution drops out.
By the same X energy estimate with zero initial difference
the resulting field error is O((1+t)² exp(−t/8)/ω²).

For spatial harmonic k≠0 integrate the source against

    [r(t)/r(s)] sin(kω(t−s))/(kω),     0≤s≤t.

In the traveling wave each term has time factor exp(ikωs).
Expanding the sine leaves one constant in s and one term
with frequency 2kω. The constant gives the displayed G.
For the standing wave the term with cos(kωs) contributes
sin(kωt)/2 times its slow integral before division by kω.
Use cos³τ=(3 cosτ+cos3τ)/4 and cos²τ=(1+cos2τ)/2.
The first 1/4 is the initial velocity mismatch in 310.
All remaining oscillatory integrals cost O((1+t)/ω) after
one integration by parts, since U,U′ and r,r′ are bounded.
The outside factor r(t)/ω gives a decaying second-order
remainder in both cases.

## The mean correction

Expand f in 310. To first order

    f = −2|Z|² z + J/ω + O((1+t)⁴ exp(−t/4)/ω²),
    J = −4U Re⟨conj(Z)G⟩ −2U⟨ZG⟩ −⟨Z² conj(G)⟩.

Every remainder contains at least two fast fields, counting
Z, G or the fast remainder. Replacing z by U only in the
correction terms costs another factor 1/ω by 310.

### Standing

By reflection z is real. Each term of J contains sinτ cosτ
or sin(2τ)cos²τ, with smooth bounded slow coefficients
and bounded first derivatives. Write d=z−U. Then

    d″+d′/2+2d = (3−z²−zU−U²−r²)d
                 − r² z cos(2τ) + J/ω + remainder.

Convolve from zero with the damped sine g of 310. The
initial data vanish. The J term integrates to O(1/ω²)
by parts once. Integrate the cosine twice by parts. The
first boundary terms vanish because g(0)=0 and sin(0)=0.
The bounds on z,z′,z″ and integrability of g,g′,g″ give
O(1/ω²) uniformly. Thus d=O(1/ω²) through any fixed S
by Gronwall. At sufficiently large fixed S both U and z
stay close enough to one for the coefficient of d to be
below .13 in absolute value from S on, by 310. Split
only this term of the convolution at S. The earlier part
is O(1/ω²). The later part costs less than .39 times the
supremum of |d| after S. This proves the uniform claim.

### Traveling

The original harmonic correction is purely transverse so
Re⟨conj(Z)G⟩=0. The other two harmonics give

    J = i M,     M = U r² A + r³ B/4.

Let Y(0)=Y′(0)=0 and solve

    Y″+Y′/2 = (1−U²−2r²)Y + M.

On fixed intervals, z=U+iY/ω+O(1/ω²), also for the time
derivative. Indeed the equation of z has a smooth cubic and
the displayed source expansion. Substituting U+iY/ω leaves
an O(1/ω²) residual and the first-order system is Lipschitz
on a bounded set. Direct differentiation gives

    h=U Y′−U′Y = r²(A²/2+B²/8).

This identity avoids dividing by U when it crosses zero.
In the exact angular equation, q′+q/2 has right hand side
UM/ω up to an O((1+t)⁴ exp(−t/4)/ω²) error. Hence q=h/ω
with an error of that same order. For t≥16 put ρ=|z| and
a=|U|. Both are above 1/2. The angular velocity of z then
equals (Y/U)′/ω up to an integrable error of order 1/ω²
by 310 and the decay of h. Thus arg(−z)=Y/(ωU)+O(1/ω²)
uniformly after 16, using the branch near zero.

For ρ−a use the radial argument of 310 from any sufficiently
large fixed S. Both initial differences in radius and radial
speed are O(1/ω²) there since iY is transverse to U. The
term involving q² is O(1/ω²), and so is the radial part of
iM/ω since Im(z)=O(1/ω). The same contraction shows
ρ−a=O(1/ω²). Together these bounds prove the traveling
mean expansion uniformly over all time.

In particular the terminal angle satisfies

    n arg(−z∞) = 4[Y(T)/U(T)+∫_T^∞ h/U²] + O(1/n),   T≥16.

The integral is nonnegative and at most

    4r(T)² [A(T)²+9A(T)+81/2+(|B(T)|+6r(T))²/4].

Indeed |U|≤3/2 implies A(T+s)≤A(T)+9s/4 and
|B(T+s)|≤|B(T)|+6r(T). Integrate the polynomial times
exp(−s/2) and use 1/U²≤4.

## Tests before scoring

No new numerical pilot. The six [307 misses](../307-forcing/)
inform the first target range. The proposed decomposition,
terminal shift and fresh inputs have no fitted parameters.

1. For traveling waves set

       K = 4 √[Y²+r²(C²/4+A²/4+B²/16)].

   By orthogonality n times the root mean square error of
   U+Z tends to K. At 2π predict 6.3<K<6.5, 4Y>5.5 and
   2r|C|<2.5. Predict that the coefficient for the final
   angle, including the tail bound at 16, lies strictly
   between −25 and −4 radians. Failure to resolve the
   sign leaves the terminal direction correction open.
2. In `correction.py` use integer intervals scaled by 2²⁵⁶
   on steps of 1/16 through time 16. Integrate the real
   system for U,U′,r,A,B,Y,Y′ by the interval Taylor
   method of [310](../310-settled/PLAN.md#tests-before-scoring).
   Use terms 0 through 63 and bound term 64 at arbitrary
   intermediate centers by the absolute recurrence. Take
   initial bounds (2,1,1,36,6,64,128) for the latter.
   Indeed A≤36, |B|≤6 by 310, so |M|≤56. With
   H=max(|Y|,|Y′|/2), we have H′≤(5/2)H+28 since
   |1−U²−2r²|≤13/4. Check H≤32 at each step start and
   use (32+12)exp(5/32)<64 within a step. Enclose 2π
   within its step by interval evaluation using Machin's
   formula π=16 arctan(1/5)−4 arctan(1/239) and 64
   terms with alternating series errors. The same method
   gives π/2 and π. Use C=17t/16−2A−2λ(1−r²).
   Save bounds for 4Y, 2r|C|, K at all three times,
   and the terminal coefficient in `phase.csv`. Round
   bounds out to 10⁻⁶ with one extra unit per side.
   Use integer square roots for K.
3. In `fields.csv` save new n=47,50,95,98,191,194 for
   both launches at π/2, π and 2π. These include odd
   primes and composites and even counts where the fast
   standing wave reverses at 2π. Record root mean square
   errors for the old field, the old field with only
   G's original harmonic added at order 1/ω, and the
   full correction. Include both parts of the measured
   mean minus U and of the predicted mean minus U. At
   2π predict the following.
   * Traveling n times the original error lies within
     .2 of K. Keeping only the original harmonic leaves
     more than 80% of that error. The full correction
     leaves less than 25%. The mean has positive imaginary
     part.
   * Even standing n² times original error lies between
     8 and 16. Odd standing n times original error lies
     between 1.4 and 2.3 and the full correction leaves
     less than 40%.
   * For all fresh fields and times n² times corrected
     error stays below 100.
4. Use NumPy and the two methods in [307](../307-forcing/).
   The driver evolves the full damped wave by explicit
   fourth order Runge–Kutta on 32 sites and 128n steps.
   The independent `check.py` replays with the fourth
   order split method on 24 sites and 32n steps. Both
   work on one repeated cell through 2π, saving complex
   field diagnostics before discarding the fields.
   Require absolute agreement within 0.000005 on every
   saved numerical field diagnostic. Leave comparisons
   unresolved if they can change under that allowance.
   The checker also reconstructs both slow trajectories
   by fourth order Runge–Kutta with 4,096 steps to 2π,
   8,192 to time 16. Check the torque identity within
   10⁻⁸ and all analytic coefficient enclosures against
   these independent values. This second integration
   is a numerical cross-check. The certification comes
   from the integer interval code. Read the [307 waves](../307-forcing/waves.csv)
   and [controls](../307-forcing/controls.csv) to verify
   which traveling launch errors exceeded 4/n and record
   their scaled range in the run report. Use no old
   score as a new test.

Keep every miss. The fresh numbers test finite-grid accuracy
at selected counts. A coefficient at infinity alone gives
no explicit n beyond which the leading term dominates, and
there is no claim about finite n from the simulation alone
after time 2π.
