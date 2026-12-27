# 340 · What if we can aim the detector?

[336](../336-current/) started each binary comparison
at a fresh hidden random position. Here we may choose
**both** positions and repeat the comparison at will.
How many shots does this save when the two waves can
turn very unevenly?

## Predictions

Use the unit waves of 336. Write their relative wave as

    R(x) = A(x) conjugate(B(x)) = exp(2πi θ(x)).

Measure position in laps and phase in turns. Assume θ
absolutely continuous with

    ∫₀¹ θ′(x)² dx ≤ E,     θ(1)−θ(0) = k an integer.

Changing both units leaves the mean squared rate bound
E≥2 of 336 unchanged. We want the sign of k, including
a tie. No restriction on the individual counts or
starting angles. A common unknown shift in position
simply gives another allowed input.

On each shot choose positions x,y and detector phase
φ in turns. Receive +1 or −1 with mean

    cos(2π(θ(y)−θ(x)−φ)).

The randomness is fresh each time. Allow measurable
choices using E, an independent seed and past reports,
including early stopping. Exact positions and phases
are free. Count each binary output as one shot.

For error probability at most δ on each input,
0<δ≤1/4, predict the following.

1. The least fixed cap and the least worst-case expected
   number of shots both have order **E log(1/δ)**.
   The upper bound should work with all settings
   chosen in advance and give the full signed difference.
   Independent hidden starts cost order E² log(1/δ)
   by 336.
2. For a camera at equally spaced marks, the choice
   of spacing matters even with repeated measurements.
   Give every angular comparison a guaranteed accuracy
   of 1/8 turn instead of the shot law, allowing arbitrary
   errors up to that bound. Predict a sharp limit on E
   for a perfect decision at the marks. Our simple
   rounding rule should fail slightly before that limit.

These are different noise assumptions. The second tests
an intermediate step in the first. A failure there need
not defeat a camera taking more accurate readings.
No pilot runs or imported tables.

## Read the difference by adding integer corrections

Split the whole lap into halves and each half into halves
again, down to M=2^J equal intervals. Call these intervals
edges, including the entire lap as the root edge. On each
edge let a be the true phase difference between its right
and left endpoints, keeping all whole turns. The observer
only gets an estimate b modulo one, represented in
[−1/2,1/2). Set b=0 at the root.

Suppose each estimate is within 1/8 turn around the circle.
Write

    a = b + q + e,    q an integer,    |e|≤1/8.

At each fork, with left and right children L,R and
parent P, round

    b_L + b_R − b_P

to the nearest integer. The result is q_P−q_L−q_R
since the true differences add exactly and the three
errors together cost at most 3/8. Sum the rounded
integers over all forks. All intermediate terms cancel.
What remains is k minus the sum of the leaf integers.

At a level with edge length r, Cauchy–Schwarz gives

    Σ a² ≤ E r.

Take M the least power of two at least 8E. Each leaf
then has |a|≤1/√8<3/8, so its q is zero. This proves
recovery of k. It also shows why estimates at many
scales help. Adding all leaf estimates alone can add
up to M/8 turns of error.

## Avoid an extra logarithm

Demanding failure at most δ/M on each leaf separately
would cost a factor growing with M. Most leaves should
give an angle close to zero. Use a preliminary test
that almost never triggers at such an angle.

Write m=⌈log₂(1/δ)⌉. At a level h steps above the leaves,
h=0,…,J−1, each edge has length r=2^h/M. Take

    n = 12(7+m+2h)

shots per batch in three batches on every edge. The
first two settings both use φ=0 and the third uses
φ=1/4. Each batch is independent.

* If every shot in the first batch reports +1, set
  b=0, discarding both other batches.
* Otherwise use the two remaining batch averages as
  estimates of cosine and sine respectively. Take
  the direction of this vector, in turns. Assign zero
  for the zero vector.

The two batches in the second step can instead be
taken only if needed. We charge all three batches
for every edge.

If the phase difference modulo one is farther than
1/8 from zero, one preliminary shot has probability

    p = sin²(πa) ≥ (2−√2)/4 > 1/8

of returning −1. There are at most 64Er such edges
since each has |a|>1/8. Thus the chance of any failure
from skipping the second step at this level is at
most 64Er exp(−n/8).

In the second step each batch mean deviates from its
expectation by more than 1/2 with probability at most
2 exp(−n/8) by the sign bound of
[336](../336-current/PLAN.md#enough-shots), using
parameter ±1/2. If both estimates meet this tolerance,
the distance to the true unit vector is at most
1/√2. A disk of this radius around a unit vector
subtends at most 1/8 turn on either side as seen from
zero, by the right triangle to a tangent point.

The second step is used with probability at most np
and p≤π²a². By independence and a union bound, even
counting all edges the failure probability at this
level is at most

    (64+40n) Er exp(−n/8) ≤ 320 Er exp(−n/16).

Indeed n exp(−n/16)≤16/exp(1), with exp(1)>5/2.
Also exp(3/4)>2, so exp(−n/16)≤2^(−7−m−2h).
Using E/M≤1/8 and summing the geometric series gives
total failure probability below 5δ/8. The shot cap is

    K = 36 M Σ_{h=0}^{J−1} 2^(−h) (7+m+2h)
      < 72 M (9+m) < 1152 E (9+m).                           (1)

All estimates use a fixed list of positions and phases.
No assumption about how the phase bends inside an edge
was needed beyond the rate budget.

## An extra turn in a hidden arc

Take the flat wave θ=0. Denote its expected number of
shots by K₀. Against it hide one extra turn in an arc
of length 1/E, placed uniformly around the lap. Turn
at constant rate E there and keep the arrow at one
elsewhere. This meets the rate budget.

Run any proposed rule on the flat wave. Use the same
seed and uniform random variables for the other run,
returning +1 on a draw below the given probability.
Unless a shot on the flat history touches the hidden
arc, the histories stay identical. The chance of a hit
is at most 2K₀/E by summing the two endpoint chances
over that history, independently of arc position.
The gap in probabilities of reporting a tie must be
at least 1−2δ. Hence

    K₀ ≥ E(1−2δ)/2.                                          (2)

This does not give the logarithm for small δ. We need
a bound on the information per shot even when a choice
of phase can make one output impossible. The linear
turn above could give an exact angular offset between
two positions lying inside the arc, independent of its
location. We change its shape.

### One shot against a curved turn

Use an arc of width w=4/(3E) with uniform starting
position. At fraction s of the way along it put
θ=s². The derivative squared integrates to 4/(3w)=E.
Outside the arc keep the arrow at one. This is an
absolutely continuous phase lift if we keep the full
turn upon leaving the arc.

At fixed x,y,φ let p_i and q_i be the two outcome
probabilities, i=±1, for the flat and curved waves
respectively. We will average the **relative entropy
from flat to curved**, using natural logs,

    D = Σ p_i log(p_i/q_i),

over the hidden start. Terms with p_i=0 count as
zero. The two endpoints may coincide, giving D=0.
For distinct endpoints write

    p_i=sin²(πβ_i),    q_i=sin²(π(β_i+v)),

where β_i are the appropriate shifts of −φ by 0 and
1/2, and v is the true difference of the curved phase
modulo one. On positions with neither endpoint in the
arc D vanishes. Elsewhere use p_i log(p_i/q_i) at
most p_i times

    g(β_i+v),          g(t) = −log sin²(πt).

The integral of g over one period is at most 2.
Indeed |sin(πt)| is at least twice the distance
to an integer by concavity on the half-period.
Integrate −2 log of this lower bound.

**One endpoint inside.** Here v=±s² and the start
measure is w ds on a subset of [0,1]. For uniform s
the integral of g(β±s²) is at most 4 for any β.
In fact g>u for u≥0 requires twice the distance to
an integer to be below exp(−u/2). This set has length
at most exp(−u/2) in a period. The density of s²
decreases on [0,1], so an interval from zero of that
length has at least as much mass as any such set.
Its mass is at most exp(−u/4). Integrating this tail
bound proves the claim. Since Σ p_i=1 both choices
of the endpoint together cost at most 8w.

**Both endpoints inside.** In a given order let d be
their separation measured in units of w, 0<d<1.
Writing s for the earlier fraction gives

    v=±d(2s+d),      0≤s≤1−d.

The start measure is again w ds. The integral of
g(β_i+v) in s is at most 1/d by changing variables
to v. Its range has length 2d(1−d)<1. For small d
we must keep the factor p_i.

* If √p_i ≥ 4πd then √q_i ≥ √p_i−2πd ≥ √p_i/2,
  using |v|≤2d in the displayed representative.
  This term contributes at most log 4 in the s integral.
* Otherwise the integral of the term is at most
  p_i/d ≤ min(1/d,16π²d) ≤ 4π.

Thus either order costs at most 8πw. If both orders
occur the larger d is at least 1/(2w)≥3/4, so for
that order simply sum p_i/d to get at most 4w/3.
The total over hidden starts is bounded by

    (8+8π+4/3) w < 48/E.                                     (3)

In particular isolated zeros of q_i with p_i>0 do
not cause divergent averages. The quadratic profile
made v vary even with both endpoints inside.

### Why feedback and early stopping do not avoid this bound

Compare the two histories including the seed and hidden
start in their joint laws. The rule never receives the
start. Under the flat wave the next setting, conditional
on seed and earlier reports, is independent of the start.
This is why we put the flat law first.

Truncate after any fixed number of shots. Pad early stops
with identical dummy reports. Expand the log likelihood
ratio as a sum of conditional terms as in
[336](../336-current/PLAN.md#can-early-stopping-beat-the-order).
Averaging each under the flat law costs at most 48/E
times the chance of reaching that shot, by (3). The
averaged entropy is finite, ensuring absolute continuity
up to every finite cutoff. Equivalently for fixed seed
there are only finitely many settings at this depth,
and (3) excludes a singular branch except on a null
set of hidden starts. Negative parts are integrable
as in 336. Total relative entropy is at most 48K₀/E.

Keep only the event of reporting a tie by this cutoff.
Its binary relative entropy is no larger by convexity
of t log t. Let the cutoff grow. For finite expected
cost the flat probability tends to at least 1−δ, the
other to at most δ. As in 336 this gives

    K₀ ≥ (E/48)(1−2δ) log((1−δ)/δ).                           (4)

Together with (1) this proves the predicted order.
The constants leave room for large improvements.

## What if every angle has an error bound?

Now replace the binary measurement by an estimated
difference within 1/8 turn around the circle. The
errors can be chosen adversarially for each comparison.
Allow the observer any pair of points on a grid of
M=2^J equally spaced marks, M≥4. This part also works
for rate limits below two. Put

    c = 3/8 + 1/(6M−8),     d = 3/4−c,
    E₀ = M²(3/8)²/(M−1),   E* = M²c²/(M−1).

Predict the following sharp thresholds.

* The simple sum of rounded fork corrections works for
  every wave exactly when E<E₀.
* A perfect decision is possible exactly when E<E*.
  The dyadic edges already give this guarantee.

### When the simple sum fails

If one leaf difference a has |a|≥3/8, Cauchy–Schwarz
on that leaf and the rest of the lap gives

    E ≥ M a² + M(k−a)²/(M−1).

For |a|≤1/2 the right side is at least M²a²/(M−1).
For larger |a| the first term alone exceeds E₀.
Thus below E₀ the sum works. At equality take a
piecewise linear lift with increment 3/8 over the
first leaf and a constant compensating slope elsewhere,
so k=0. Report −1/2 on the first leaf and the exact
angles everywhere else. That leaf now has q=1 and all
others q=0. The sum gives −1.

### When any decision fails

Suppose two waves with different counts have the same
dyadic reports. At each fork the rounded integer must
agree. By telescoping, one leaf must have different
integers q in the two waves. Thus their actual increments
there differ by at least 3/4. At least one count is
nonzero.

For the wave with nonzero count put v=|a| at that
leaf. For the other put u=|a|. Thus u+v≥3/4. A leaf
with |a|≥1 already needs E≥M>E*. For 1/2≤|a|≤1
the nearest integer to |a| is one, so this leaf and
the rest together cost at least

    M a² + M(1−|a|)²/(M−1) ≥ M²/[4(M−1)] > E*.

Indeed the expression increases for |a|≥1/2, and
c≤7/16. Otherwise

    E ≥ max( M²u²/(M−1), M v² + M(1−v)²/(M−1) ).

At u=c, v=d the two terms agree and equal E*. The
first increases in u and the second increases for
v≥d since d>1/M. At least one of u≥c and v≥d
must hold. This proves the lower bound on ambiguity.

At equality take two piecewise linear lifts, each
with constant slope on the first leaf and constant
slope on the rest. The first has initial increment c
and total zero. The second has initial increment −d
and total −1. Both use energy E*. Their difference
has increment 3/4 on the first leaf and 1/[4(M−1)]
on each other leaf. Thus on every connected grid arc
the increments differ by at most 1/4 modulo one.
The midpoint of the shorter angular arc between the
two predictions serves both as a valid report. This
defeats even a rule using all ordered grid pairs.

Below E* one can decide by feasibility. Try leaf
increments in [−√(E/M),√(E/M)] with integer total
and sum of squares at most E/M. Require every sum
corresponding to a dyadic edge to fit the reported
arc. These conditions are also sufficient by linear
interpolation. There are finitely many possible lift
integers for the reports, leaving linear constraints
and a quadratic norm bound for each combination.
The true total is feasible and the argument above
shows it is unique.

## Checks before scoring

Use standard Python with integers and rational arithmetic
in `aim.py` and independently in `check.py`. No input
tables. Keep every missed guess separate. A disagreement
leaves the affected check open. No simulations. These
tests challenge the bounds and rounding mechanism.

### Compare the two shot budgets

In `budgets.csv` use E=2^j for j=1,…,15 and δ=2^(−m)
for m=2,4,8,16,32,64. Save E,m,M, the lower bounds
(2) and (4) on expected shots on the flat wave, the
cap K in (1), a lower bound H for the cap with hidden
random positions and a flag for K<H. For (4) use the
weaker rational bound replacing the logarithm by
2(m−1)/3. Keep these two lower bounds as fractions.

For H take the ceiling of

    (E²−1)[2(m−2)/3+δ].

Indeed (2) of 336 requires
(1−1/E²)^K ≤ 4δ(1−δ) for the hidden-position model.
Use −log(1−1/E²)≤1/(E²−1), log 2>2/3 and
−log(1−δ)≥δ. Thus K<H suffices to demonstrate a saving.
Failure of this comparison leaves the ordering at that
budget open.

The driver sums shots and failure bounds per level
and the checker uses the closed sums. Require the
failure bounds using 320Er 2^(−7−m−2h) to sum below
5δ/8, the two strict cap bounds in (1), correct ceiling
for H and cap at least both expected lower bounds.
Check constants by rational inequalities, including
π²<10, (8+8π+4/3)4/3<48, exp(1)>5/2,
exp(3/4)>2 and log 2>2/3. For π use alternating
arctangents at 1/2 and 1/3. For log 2 integrate
1/x over [1,2] above its tangent at 3/2. For the
exponentials take positive Taylor terms.

Predict the logarithmic expected bound overtakes
the first only for m=64 in this set. For the six m
in increasing order predict the first tested E with
K<H will be

    32768, 8192, 4096, 2048, 2048, 1024

respectively, and that this strict advantage will
persist at every larger tested E.

### Stress the two grid limits

Use M=4,8,16,32,64,128,256. In `forks.csv` save
M,c,d,E₀,E*, the simple sum for each of the three
critical waves below and the number of ordered pairs
of **distinct** marks with phase differences separated
by exactly 1/4 turn modulo one on the two E* waves.
Keep noninteger entries as exact fractions. Require
3/8<c<1/2, 1/M<d<3/8, E₀<E*<M and equality of the
respective energy formulas and thresholds. Compute
the simple sums as follows.

1. Use the piecewise linear zero-count example at E₀,
   with the first leaf reported as −1/2 and all other
   dyadic reports exact. Require result −1.
2. Use the two waves at E*. For **every** ordered
   pair of marks construct the common midpoint report.
   Require both errors at most 1/8 turn. Use these
   reports on the dyadic edges and require the simple
   sum gives −1 for both possible inputs. Predict
   exactly two ordered pairs separated by 1/4 turn.

For the driver compute phase differences by summing
leaf increments, midpoint reports by taking the signed
shorter displacement, and corrections by rounding at
each fork. For the checker evaluate the piecewise
linear lifts directly at the marks. Independently
compare the two noise arcs by interval intersection
allowing whole-turn shifts. Check each correction via
the integer offsets of parent and children, and the
total via leaf offsets.

As internal controls also use steady count +1, steady
count −1 and a zero count with first increment
3/8−1/(16M) and constant compensating slope elsewhere.
For these three cases the simple sum should always
give the true total. At every fork try errors −1/8,
0,1/8 independently at the parent and the two children,
with the root fixed at zero. Test rounding against
the exact integer-offset identity on each such triple,
and zero leaf offsets for all these errors. The checker
can use interval bounds on the residual before rounding.
Finally shift **all leaf reports** by +1/8 turn for
the flat input. For M≥8 require a false positive
count by rounding their sum alone, and a tie by
including the other levels with exact reports.

These calculations test the formulas on finite grids.
The bounds for arbitrary phases, actual independent
binary readings and adaptive decisions need the proofs
above.
