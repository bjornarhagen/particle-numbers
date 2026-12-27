# 337 · Where should the camera look a second time?

[334](../334-rate/) gave the sharp leading accuracy for
one noisy reading. Is there an advantage in choosing the
second setting only **after** seeing the first angle?
Which positions could provide that advantage?

## Predictions

Keep the two populations and settings of 334. Toss a fair
coin, then draw n uniformly from either the primes or the
screened composites in [N,2N). Screen out multiples of
all primes through z=⌊√(10 log₂ N)⌋ from the composites.
The two ideal angles in turns may each be of the form

    n x − t 2R(√(R²+n²)−R),      R>0,      |t|≤N^a

for fixed a≥0, or any polynomial of fixed bounded degree
d≥1 in n. Positions and coefficients are unrestricted.
Add independent uniform errors on I=[−L/2,L/2] modulo one
with **fixed** 0<L<1. Thus L=2ε in 334. Allow the observer
both lists, the free short block of 331, and an independent
private seed. All settings and decisions are measurable.
In the fixed design both settings are chosen before the
reports. With feedback the second can use the first report.
No extra information is available. Either design may ignore
a reading.

For each design we predict the best balanced accuracy is

    1/2 + (C+o(1))/(2z).

Equivalently the maximum probability gap over events,
total variation TV, is (C+o(1))/z. Here are the constants.

* **Fixed settings.** Predict

      C = max(1−L², 2(1−L) max(1−L,L)).

  The two terms correspond to using one prime twice
  and using two different primes.
* **Feedback.** Predict a **strictly larger** constant for
  every L. Define a density K_s on the two circles for
  each rational slope s=A/B with B≥1 and the fraction
  reduced. Start at (Bu,Au) with u uniform modulo one
  and add the two independent errors. Include the full
  uniform density K_*=1 as one more choice. Put

      q_s(x) = ∫_I K_s(x,y) dy,    q(x) = inf_s q_s(x).

  Since the first coordinate is uniform, q_s(x) is the
  conditional chance of returning to the noise arc. We
  predict the sharp constant

      C = (1−L) max(1,2(1−L)) + ∫_I (1−q(x)) dx.             (1)

  We give an explicit approximation by finitely many
  slopes. This matters because a slope helping near the
  middle of I might hurt at the edge.

All constants refer to the large-N limit. A test at
one range or on a restricted menu is a separate question.

## How to get both constants

Use the first two primes p,p′ above z. Both are asymptotic
to z by [331](../331-waits/PLAN.md#which-terms-survive-the-subtraction).
For a lower bound use just the pair of residues modulo
p,p′. As in [334](../334-rate/PLAN.md#one-missing-residue),
up to o(1/z) in TV, the prime law is uniform on pairs of
nonzero residues and the law before removing primes from
the screen is uniform on all pairs. Fourier inversion now
costs at most pp′=O(z²) times errors smaller than every
fixed inverse power of log N. Remove log weights afterwards.
Prime removal multiplies the probability gap by 1+o(1).

Take time zero throughout. Look first at position 1/p.
In the all-residue law the noiseless angle is r/p with
r uniform mod p. The prime law omits r=0. Write
J(x)=1_I(x)/L. To leading order, multiply the **prime
minus all** density difference by z. Integrate its
positive part for z times TV.

**Reuse p.** At the second position use k/p with Bk=A
modulo p, possible for every fixed slope for large N.
The two noiseless angles then have the law of (Bu,Au)
for u uniform on the p-point grid. They converge to the
uniform line used for K_s. For the full uniform choice
take k=⌊√p⌋. For each fixed nonzero integer pair h the
average of e(h₁u+h₂ku), e(v)=exp(2πiv), vanishes
eventually by the geometric sum, proving convergence
to the uniform torus by trigonometric approximation.

The omitted residue gives exactly the box J(x)J(y).
Thus the limiting scaled density difference is

    K_s(x,y) − J(x)J(y).

Indeed the all-residue distribution gives the omitted
component weight 1/p. Weak convergence of the ideal
angles gives L¹ convergence after adding the boxes.
For almost every pair of reports the translated box
boundary has zero mass in the limit, since each marginal
has at most countably many atoms. Use the common density
bound 1/L². The same argument will apply to other weak
limits below.

Since K_s≤1/L the integral in y of the positive part
is 1 outside I and 1−q_s(x) inside. In particular the
full uniform choice gives total 1−L².

**Use p′.** The second position is 1/p′. Omitting zero
in each independent coordinate gives the limit

    2 − J(x) − J(y).

The mixed correction costs O(z/(pp′)) by expanding
the two factors. The positive part integrates to
2(1−L) max(1−L,L), and at x outside I its y integral
is max(1,2(1−L)).

**Choose after seeing x.** Use p′ outside I and select
the smallest q_s(x) among any finite menu inside I.
Break ties in list order. Each branch uses the density
just proved for its fixed setting, restricted to those
x. First let N increase for each finite menu. Then
increase the menus to all rational slopes and the full
uniform choice. Bounded convergence gives (1) as a
lower bound for the limiting optimum.

## Why feedback can strictly help

For s=A/B the density K_s(x,y) depends on x and y
only through the normal coordinate **By−Ax**.
Indeed it is invariant along the line, and the kernel
of that normal coordinate is exactly the line because
A,B are coprime. Equivalently the map onto the normal
circle extends to an integer change of coordinates of
determinant one by Bézout's identity. The density in
that coordinate is the convolution of the laws of B and
−A times independent uniform errors on I. For s=0
one gets J(y). Reflection of y gives q_{−s}=q_s.

For any c≥0 write

    T_c(t)=Σ_{m∈ℤ} max(0,c−|t−m|).

This is periodic with integral c² over one lap. For
0<c<1 it gives the overlap of an arc of length c and
its translate by t. For A>0 we have

    q_s(x) = [∫_{A(x−L/2)}^{A(x+L/2)} T_{BL}(t) dt]
             / (A B² L²).                                  (2)

Given x, first draw the error e uniformly in I. The
possible uniform line parameters are (x−e+j)/B,
j=0,…,B−1, with equal probabilities. The probability
that the second reading lies in I at each such parameter
u is T_L(Au)/L. Multiplication by A permutes the j
modulo B. Summing these overlaps gives
T_{BL}(A(x−e))/B before dividing by B and L, proving
(2) upon integrating e.

Pick B=1 and A=⌊1/L⌋+1, so 1<AL<2. At x=0 the
integral in (2) comprises one period plus an interval
of length AL−1 centered at a minimum of T_L. On [0,1/2]
this function decreases weakly and is nonconstant, so
the extra interval has average strictly below L².
Thus q_s(0)<L and the inequality persists on a
neighborhood. With q_* alone (1) already gives

    (1−L) max(2−L,1+L),

at least the fixed prediction. The extra slope strictly
improves this for every L.

## Reduction for an arbitrary camera

We need an upper bound that works even for discontinuous
choices after the first answer. We give details of what
can be held fixed in this step.

Use [334](../334-rate/PLAN.md#keep-the-whole-likelihood-bounded)
with m=2. As there, work first on one short block
X<n≤X+H with H comparable to N^(3/4), at a fixed seed.
The estimates in 334 replace finite-radius phases by
polynomials and smooth both error boxes by the kernel
of order z². They compare the prime and pre-removal
populations using the two weights W*, W on that block.
The total transfer error in integrated densities before
prime removal is o(1/z). Prime removal multiplies TV
by 1+o(1). Block bounds uniform in the block and seed
therefore suffice.

Let D_N(x,y) be z times the difference of these two
weighted report densities on the block, W* minus W.
At a given first report x all settings are fixed,
so the following argument applies to the **entire**
y row using the same arithmetic choices. In the fixed
design it applies across both variables.

### The periodic angles at this row

Use [the common denominator in 334](../334-rate/PLAN.md#a-common-denominator-for-the-retained-frequencies).
For clarity, the two ideal phases are a vector P(n−X)
of bounded-degree polynomials. The span S of significant
integer frequencies with each coordinate smaller than z²
in absolute value is chosen by their two arithmetic means.
These means use the settings alone. Projecting the
smoothed likelihood to S loses o(1) in D_N uniformly.

Write P=P₀+F, with P₀ rational of common denominator
Q=N^o(1) and zero constant vector. Use the least such
denominator for these particular coefficients. Only
boundedly many distinct primes above z divide Q. For
each retained frequency h the nonconstant coefficients
of h·F at degree j are H^(−j) N^o(1) in magnitude or
less. This also holds for the coordinate F₁ whenever
(1,0) belongs to S by the determinant bound. In dimension
zero take Q=1, P₀=0.

By (1) of 334, up to uniform o(1) in D_N, compute each
law using the following independent terms, then take
the scaled difference.

* Draw n uniformly in the block and take F(n−X).
* Add P₀(v−X) for v modulo Q. Use the residue weights
  W*_Q or W_Q of 334. This is a sum of independent
  terms from each prime power dividing Q by the Chinese
  remainder theorem.
* Add a uniform shift on the subtorus annihilated by
  every integer frequency in S. This implements the
  projection. It is the full torus for S=0, a uniform
  line for a one-dimensional S, and the origin for the
  full span. This follows by testing each harmonic.
* Add independent smoothing shifts and the two original
  uniform errors.

### Only two prime contributions can survive

Call a prime active when it divides Q and is strictly
between z and Y=exp((log X)^(1/10)). These are the
primes at which the two residue laws differ. Start
with W_Q, uniform at each active prime. The stronger
screen conditions on avoiding zero modulo each of them.
Let μ be the law of the sum before the final boxes,
including the smoothing. Let μ_p be the law if just
one active p is instead **required** to divide v.
If J² denotes the product box in two coordinates, then

    D_N = Σ_{active p} (z/p) (μ−μ_p) * J² + o(1).             (3)

Indeed the separate change at p has multiplier
1/(p−1) before scaling. With boundedly many factors
all higher products and replacing p−1 by p cost
O(1/z) after scaling, using the density bound 1/L².
In particular D_N is uniformly bounded.

Consider any sequence of blocks, seeds and rules as N
grows. For fixed settings along a subsequence, pass
further so the number of active primes is fixed and
their z/p converge in [0,1]. Take weak limits of the
individual angle laws in (3). We use only sequential
compactness on the torus. For instance, divide each
axis into nested half-open dyadic intervals and take
a diagonal subsequence on which every cell probability
converges. Choose nested cells with these consistent
limiting probabilities, splitting each occupied parent
in the stated proportions. Their closures determine a
point on the torus. Uniform continuity on the small
cells shows convergence of integrals of every continuous
function to the law of this point. Independent sums
pass to limits by multiplying harmonics and approximating
continuous functions by trigonometric polynomials as in
[327](../327-retune/PLAN.md#one-time-can-encode-an-entire-list).

For each active p its limiting contribution under
uniform residues is uniform on a line or on the whole
torus. To see this, write P₀=A/Q with integer vector
polynomial A. At p^j exactly dividing Q the local
polynomial is A times a unit, divided by p^j. For each
fixed integer frequency h there are two possibilities.

* All coefficients of h·A are divisible by p^j.
  The character is identically one.
* Otherwise cancel common powers of p. The
  [complete-mean bound of 334](../334-rate/PLAN.md#apply-this-to-either-screen)
  then shows its mean tends to zero.

The frequencies giving one in the limit form a subgroup,
and each such frequency gives one identically eventually.
If a nonzero integer multiple belongs to it then the
frequency itself belongs, since p tends to infinity.
The whole frequency lattice is impossible by minimality
of Q. Two independent members would force the whole
lattice by multiplying each coordinate vector by their
determinant. Thus the group is zero or the integer
multiples of one primitive vector. These Fourier averages
give exactly the asserted uniform laws. The conditioned
angle at the same prime is supported on the same line
or torus because every defining character is still one.
The projection shift also has a limit of this type or
the point zero, by the same frequency argument.

Write H_p for these lines or tori. The limiting μ is
unchanged by any translation in any H_p or in the
projection subgroup. If H_p lies in the sum of the
other subgroups, conditioning at p makes no difference.
Two distinct lines sum to the full torus, so at most
two terms in (3) matter. Here are the possible forms.

1. With one term, μ is the corresponding conditioned law
   averaged over H_p. Indeed adding a uniform point of
   H_p erases any previous point on it.
2. With two terms, their subgroups are distinct lines,
   μ is uniform on the torus and the conditioned laws
   are uniform on the other line up to a **common**
   random translation. To construct the translation,
   take all unchanged contributions and add independent
   draws of both conditioned prime angles. Averaging
   along either line erases that line's conditioned
   draw and gives the required law.

### The fixed optimum

For fixed settings these weak limits give L¹ convergence
after adding the boxes as above. Passing to a subsequence
attaining the upper limit suffices. We can bound the
integral of the positive part after fixing any random
translations, by convexity.

With one contributing prime the comparison after fixing
the conditioned center is a translated box against the
same box averaged over a uniform subgroup H. Its TV is
at most 1−L². Indeed the averaged density never exceeds
1/L². The probability it gives the original box is the
mean of T_L(u)T_L(v)/L² over (u,v) uniform in H.
This is at least L². Each triangle has absolutely summable
nonnegative Fourier coefficients, the squared absolute
coefficients of the arc indicator by convolution. Its
constant is L² and each character average is zero or one.

With two contributing primes each conditioned density
depends only on its line's normal coordinate, is bounded
by 1/L and has mean one. This includes the vertical line,
which gives J(x). Under uniform (x,y) the two normal
coordinates are independent uniform angles. Indeed their
integer matrix has nonzero determinant, so no nonzero
integer character of the image has nonzero mean. Thus
we integrate the positive part of

    λ₁(1−U) + λ₂(1−V),

where λ_i in [0,1] are limits of z/p and U,V are
independent, bounded by 1/L with mean one. By convexity
one can bound this by taking the λ_i at endpoints.
Also replace each of U,V independently by its two
endpoints 0,1/L with the same mean. This follows by
the chord bound for a convex function in each variable.
One term costs at most 1−L and two give at most
2(1−L) max(1−L,L), just as in the distinct-prime
construction. This proves the fixed prediction.

## What can change when the first angle is known?

We must now bound the integral of

    f_N(x) = ∫ [D_N(x,y)]_+ dy

when all settings after the first can change with x.
The maximum over block and seed cannot exceed a bound
valid along every sequence. Take a sequence approaching
the upper limit of the integrals. We first pass to
subsequences **before** fixing x.

If some row has (1,0) in S, then the first rational
polynomial in P₀ is the same for every such row, for
all sufficiently large N. Indeed the original first
setting is common. Two unequal candidate coefficients
would differ by at least N^(−o(1)) from their denominator
bounds, yet both approximate the same coefficient to
H^(−1) N^o(1). The bounds are uniform by 334. Thus
F₁ and the reduced first denominator Q₁ are common.
For these rows the active primes dividing Q₁ are
exactly the primes acting on the first angle. At each
of them H_p has uniform first coordinate by the
complete-mean argument. All other active primes
contribute vertical lines only.

The first marginal of μ in these rows depends only on
Q₁, the first polynomials and the block. Reduction of
residues to Q₁ preserves all its required weights. The
projection shift contributes zero to this coordinate.
Likewise the first marginal of μ_p depends only on
these data and the choice of p dividing Q₁. If p does
not divide Q₁ it leaves this marginal unchanged.

Pass to a subsequence where either such rows never exist,
or they exist with a fixed number of first-angle active
primes and all the indicated first marginals converge
weakly. Index those primes in increasing order. Exclude
the null set of x whose shifted first box has an endpoint
at an atom of any of these limiting marginals.

Now fix each remaining x and take a further subsequence
attaining the upper limit of f_N(x). Pass again for the
weak limits in (3), keeping fixed whether (1,0) is in S.
If it is absent the projection subgroup alone has uniform
first coordinate, since the average of the first character
is zero. Thus in either case the boundary of the first
noise arc is harmless. Boundaries of the second arc are
harmless for almost every y at this fixed x. Bounded
convergence therefore gives the row integral of the
limiting positive part. Uniform boundedness from (3)
lets us integrate an upper bound on these pointwise
upper limits by applying Fatou's lemma to a constant
minus f_N. No regularity of the second setting in x
is used.

### No prime acting on the first angle

If (1,0) is absent, a nonvertical uniform subgroup is
already present from projection. At most one further
line or torus can contribute a difference, giving uniform
baseline on both coordinates and a conditioned law with
uniform first coordinate. The conditioned density along
each row is ≤1/L since the second box is bounded by 1/L.
The row TV is therefore ≤1−L by the same chord bound.
This also applies when all rows lack (1,0).

If (1,0) is present but no active prime acts on the
first angle, at most one vertical term contributes.
With g(x) the common limiting first density after
adding the box, the row bound is (1−L)g(x). Indeed
the baseline is constant in y and the conditioned row
has the same mass and density ≤g(x)/L.

If rows missing (1,0) occur along this sequence as
well, take a subsequence with this property throughout.
Then g=1 almost everywhere. Indeed every fixed nonzero
first harmonic eventually has both arithmetic means
≤z^(−B) in magnitude as in 334. Otherwise it alone
would put (1,0) in S in **all** rows, since the first
setting is common. In rows containing (1,0), the first
harmonics of μ are those same W means up to o(1)
and the smoothing multiplier, by the periodic approximation
of 334 applied to F₁. Thus its first marginal tends to
uniform. In all cases with no first-angle prime the
integrated bound is 1−L.

### A single prime acting on the first angle

Write p for that prime and let ν be its limiting
conditioned first marginal **before** adding the box.
For rows containing (1,0) this is common across x.
Define

    D(t) = 1−q(t)                          if t in I,
           max(1,2(1−L))                   otherwise.

We claim the row integral is at most E_{b∼ν} D(x−b).
This is always ≥1−L, so it also covers missing (1,0)
rows.

If only p contributes, fix the conditioned center.
Its first coordinate is b. The row comparison against
the uniform subgroup of p gives either 1 outside the
box or 1−q_s(x−b) inside, just as for reuse of p.
The second coordinate of the center translates the
row and is immaterial. Average over centers. If only
a vertical prime contributes, its conditioned first
coordinate remains uniform from p. The bound 1−L
again suffices.

With two contributing terms one line is vertical
and the other nonvertical. Fix their common translation
as before. Its first coordinate has law ν, since adding
the uniform vertical line leaves that coordinate
unchanged. The row comparison is the positive part of

    λ₁(1−J(x−b)) + λ₂(1−U(y))

for some density U≤1/L with integral one. Take endpoints
for the λ_i and then for U by convexity. Outside the
arc this gives at most max(1,2(1−L)). Inside the first
term is nonpositive, so 1−L suffices. This proves the
row claim. On integration in x it gives precisely (1).

### Several primes acting on the first angle

Each conditioned first marginal remains uniform because
at least one other prime still has uniform first
coordinate. If one term contributes, the baseline must
be the full uniform torus. Otherwise all the lines
would coincide and that term could not contribute.
The row bound 1−L follows.

If two terms contribute, their two distinct lines must
both be nonvertical. Indeed an additional nonvertical
line would combine with a vertical one to erase the
other contribution. After fixing the common translation,
each conditioned density on a row is thus K_s for a
nonvertical line. At most one of these is horizontal,
giving TV of 1−L from the uniform row. Every other
one has row TV at most (1−L)², as follows.

For reduced s=A/B with A nonzero, the normal angle
By−Ax is uniform as y varies uniformly at fixed x.
The corresponding density is the convolution of wrapped
boxes of lengths |A|L and BL. Each box of length h is
a mixture of uniform and a shorter, possibly translated
box of length {h}, with the latter weight {h}/h. The
translation leaves TV from uniform unchanged. At an integer length
the density is uniform. Two ordinary uniform boxes
of lengths u,v in (0,1) have convolution at TV
(1−u)(1−v) from uniform. Indeed for u≥v and u+v≤1
the overlap with uniform is u−v+2(v−uv/2) by
integrating the trapezoid capped at height one.
For u+v>1 replace both boxes by the uniform laws
on their complements. The signed difference of each
law from uniform is the negative of the corresponding
complement difference times (1−u)/u or (1−v)/v.
Multiply these factors in the convolution to get
the same formula.

Now {jL}(1−{jL})≤jL(1−L) for positive integers j.
The left side is the minimum variance of an integer
variable with mean jL. Expand the nonnegative product
of its differences from ⌊jL⌋ and ⌊jL⌋+1 to see this.
The right side is the variance for j independent Bernoulli
trials of parameter L counted together. Apply the
inequality at j=|A| and B to get the stated (1−L)².

By addition the row bound is (1−L)(2−L) or better,
within the prediction (1). This finishes the upper
bound even when both primes enter the first shot and
the second setting can change at every angle.

## Tests before scoring

Use standard Python with exact integers and fractions in
`second.py` and independently in `check.py`. No pilots
or input tables. We test the slope optimization and a
finite model of both choices of second setting. The proof
for actual populations is separate.

### Can infinitely many slopes make a big difference?

Use

    L = 1/5, 1/4, 1/3, 2/5, 1/2, 3/5, 2/3, 3/4, 4/5,
    H = 32, 512,       M = 1024.

For q(x) restrict to the full uniform choice and reduced
A/B with A,B≥1 and A B²≤H. Reflection gives the negative
slopes and q₀=1 never helps. Use midpoints of M equal
subintervals of I. Resolve ties with the full choice
first, then least (A,B) lexicographically.

For the error from omitted slopes write u_j=sin(πjL)/(πjL)
for nonzero integers j, u₀=1. The Fourier coefficient
of the normalized box is u_j. Using the normal coordinate
By−Ax, integrating the second angle over I gives

    q_s(x) = L Σ_{j∈ℤ} u_{Aj} u_{Bj}² e(jAx).

Indeed only frequencies in the normal direction survive
averaging over the line and each box multiplies its
frequency by u. The series converges absolutely and
represents the continuous average, for instance by
the kernels of 334. Thus

    |q_s(x)−L| ≤ 2 Σ_{j≥1} j^(−3) / (π³ L² A B²)
                 ≤ 1/(9 L² A B²).

Use π>3 and Σ j^(−3)≤1+1/8+∫₂^∞ t^(−3)dt=5/4.
The omitted slopes can therefore increase (1) by at
most 1/[9L(H+1)] since the full uniform choice is kept.

Every q_s is Lipschitz with constant 1/L. In the line
integral, translating the first box by a distance r
removes and adds equal lengths at most r. The other
factor is a probability between zero and one. A minimum
of these functions has the same bound. The midpoint
error in (1) is therefore at most L/(4M).

In `limits.csv` save L,H,M, number of tested positive
slopes, fixed optimum, value of (1) using only q_*,
midpoint approximation with integer slopes and * only,
the full midpoint approximation, its lower and upper
limits by these two error estimates, number of distinct
choices selected including * if used, and number of
cells strictly improved by a noninteger slope.

The driver integrates the piecewise linear triangles
in (2) by reducing c to its fractional part v. For
0≤t≤1 use

    T_c(t)=c²−v²+max(0,v−t)+max(0,v+t−1).

This follows by summing the two arithmetic progressions
in T_c. The checker instead evaluates the primitive

    c² t + [2P({t})−P({t+c})−P({t−c})]/6,
    P(v)=v³−3v²/2+v/2.

Indeed P(0)=P(1), and differentiating on the pieces
reproduces T_c. Both may use a common integer scale.
Require reflection symmetry and 0≤q_s≤1. At L=1/3,
1/2,2/3 require no strict improvement over integer
slopes and *. At these widths the fractional part of
BL is 0,L or 1−L. Then T_{BL}−(BL)² equals zero
or T_L−L² by the displayed formula. Thus q_s−L is
zero or (q_{A/1}−L)/B².

Require the midpoint value not to fall as H increases.
At H=512 require interval width below 1/800 and predict
the lower endpoint strictly above the full-uniform
benchmark for every L. Predict at least one strict
midpoint improvement from a noninteger slope on this
larger grid. Also test whether H=32 already achieves
the same midpoint value at **every** tested L. Keep
the two tests independent.

### Is there a gain in a small finite model?

Draw the ideal pair of residues in the lower construction.
With equal priors choose either uniform independent residues
modulo p,p′ or uniform independent **nonzero** residues.
Use

    (p,p′)=(11,13), (29,31), (101,103),      L=1/4,2/5,3/4.

Take first position 1/p. Allow second positions k/p,
0≤k<p or the fresh position 1/p′. Compare three menus.

* Best fixed second setting.
* Best setting selected separately inside and outside I.
* Best choice on every segment between consecutive first
  angle arc endpoints.

The last gives the full feedback optimum for this menu.
All density comparisons are constant on each segment
at any fixed second report. Use the least k at a tie,
with the fresh position last. In `feedback.csv` save
p,p′,L, all three TV scores, the fixed choice, both
inside and outside choices and the number of distinct
settings used in the full rule.

The driver integrates the positive density differences
on the first-angle segments. With a reused prime, outside
I the omitted residue cannot contribute and inside I
the signed difference is nonpositive on the second
zero arc. Thus only the complements of that arc for the
nonzero residues need counting inside I. With a fresh
prime use the product of the two marginal densities
under each law. The checker instead constructs the joint
cells from both sets of arc endpoints and uses the
overlap of the two laws on each row.

Require the scores in [0,1] and nondecreasing with menu
freedom. Predict strict improvement from fixed to full
feedback for every pair and width. At p=101 additionally
predict a strict gain from two regions to full feedback
at every width. For this pair predict p times each
of the fixed and full TV scores within .05 of the
respective limiting constant. For the full comparison
use the certified H=512 interval, leaving any comparison
straddling the tolerance unresolved.

Check every saved field and row count. Report each
failed guess separately. Disagreement leaves the
affected tests unresolved. These finite populations
are a control for the missing residues. They do not
give the performance on an actual block of counts.
