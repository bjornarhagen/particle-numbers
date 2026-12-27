# 362 · Can a better position beat the marked circle?

The lamp of [360](../360-marks/) can approach 75%
balanced accuracy on the two classroom lists. What
if we can choose **any** observing position, move
the cuts around the circle and give each arc its
own answer? What if the camera gives back the
whole angle with a small random error?

We predict the same limiting ceiling for both
devices. We separate one recent number theory
input from the conclusions available without it.
We will also find the exact best scores on
small lists, allowing all real positions.

## Measurements and predictions

As in 360 choose a list by a fair coin and draw n
uniformly there. Take the primes in [N,2N) and
the composites in that range remaining after
removing multiples of every prime through
z=⌊√(10 log₂ N)⌋. Use natural logarithms elsewhere.
Make **one** observation at launch, at any real x
in laps. The true angle is nx modulo one in turns.
Allow the observer N, both lists and an independent
seed. Require measurable settings and decisions.
No location hint or other observation.

For fixed 0<α<1 write T=(log N)^α. Consider
separately these three devices.

1. Place up to exp(T) cut points on the circle.
   Give each open arc an arbitrary label. Allow
   separate decisions exactly on the cuts.
2. Use M equal half-open bins with any common
   rotation and any decision per bin, 2≤M≤exp(T).
3. Observe the angle plus an independent uniform
   error on [−ε,ε], modulo one. Use any decision
   rule on this observation. Allow the choice
   exp(−T)≤ε≤1/2.

With the recent input (G) below, predict the
limiting **best** score for each is

    1/2                  if α≤1/2,
    1−1/(4α)             if 1/2<α<1.                         (1)

More generally if the log of the cut count, bin
count or reciprocal error is o(log N), predict a
limit superior at most 75% along every such
sequence, attained in the limit by some sequences.
Take any common budget function before maximizing
at each N. Without (G) we give a separate bound
and a test of exactly which possible prime biases
would matter.

An equal-bin index costs ⌈log₂ M⌉ bits and a full
table of answers takes M bits. Unequal cuts can
require arbitrary positioning precision. The noisy
device reports a real angle. Its budget concerns
noise only. We allow unrestricted preparation,
position precision and subsequent computation in
all three cases. With no noise and an unrestricted
rule, any irrational x separates all counts on
the finite list. Our budgets exclude that device.

## First try an exact rational position

Write φ(b) for the number of reduced residues
modulo b, meaning residues coprime to b. Put

    ρ_b = ∏_{p prime, p|b, p>z} (1−1/p).

Allow b=N^o(1) with repeated prime factors and
factors below the screen. At x=A/b in lowest
terms the exact angle identifies n modulo b.
We will need the counts on each residue even
when n is also restricted to an arbitrary
integer interval I in [N,2N) of length
H=N^(1−o(1)).

### Two versions of the prime estimate

For b≥2 use [Thorner and Zaman, Theorem 1.1,
arXiv:2108.10878v2](https://arxiv.org/pdf/2108.10878v2#page=1)
([journal article](https://link.springer.com/article/10.1007/s00209-023-03414-3)).
First use only this older result. Take their
x equal to the last integer in I and h=H. They
allow a possible exceptional real zero β of a
Dirichlet L-function for one nonprincipal real
character χ modulo b. In their notation the
exception lies in β≥1−1/(13 log(3b)).
Put λ=N^(β−1) in this case and λ=0 otherwise.
Use χλ=0 when the exception is absent.

For every reduced residue r the probability
under the **full** prime list is

    Pr(n∈I, n≡r mod b)
          = H/(N φ(b)) [1−χ(r)λ+o(1)].                       (2)

To check the theorem's size requirement, their
main multiplier is the average over the interval
of 1−χ(r)t^(β−1), or one with no exception.
By their [Remark 1.2, (1.2) and (1.7)](https://arxiv.org/pdf/2108.10878v2#page=2)
it is at least a constant times b^(−1/2) for
large N. Here 1/2 is the exponent in (1.2).
Thus the multiplier times H/φ(b) is N^(1−o(1)).
Both possible values of their θ are at most 32/37.
Use the separate exponent margin 1/20 in Theorem
1.1. Its relative error tends uniformly to zero,
since log b and log(x/H) are o(log N) and the
denominator in its exponential is o(log N).

Replacing t^(β−1) by λ costs O(1/log N) in
absolute terms since t is comparable to N and
u exp(−u log N)=O(1/log N) for u=1−β≥0.
The prime weights log p differ from log N by
O(1). Divide by the full prime count ∼N/log N
to obtain (2). There are no primes in nonreduced
residues for large N. At b=1 use b=2 with the
single odd class and λ=0.

For the sharper prediction we use the following
external result for primitive nonprincipal real
Dirichlet characters of conductor f≥3. For an
absolute c>0 every real zero 0<β<1 satisfies

    (1−β) log f ≥ c.                                        (G)

This is the qualitative statement of [Banks,
Theorem 1.1, arXiv:2610.15483v1](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr, Theorem 1, arXiv:2610.21099v1](https://arxiv.org/pdf/2610.21099v1#page=1).
Both are October 2026 preprints developing the
same original proof. We use (G) as a stated
dependency. We have no independent verification
of those proofs and need no numerical constant.
This concerns Dirichlet L-functions. No result
on the Riemann zeta function alone supplies (G)
in this argument.

For a character induced from conductor f dividing
b, the missing Euler factors 1−χ_primitive(p)p^(−β)
are nonzero for real β>0. Consequently (G) gives
λ≤exp(−c log N/log b)=o(1) when an exception is
present. Equivalently one can use [Remark 1.3 of
Thorner and Zaman](https://arxiv.org/pdf/2108.10878v2#page=2).

### Compare the two lists

First retain all screen survivors, including primes.
In one common period of b and the screen, the
fraction of survivors on **each** reduced residue
is ρ_b/φ(b). Indeed primes through z dividing b
are already avoided on this residue. Those through
z outside b remove exactly their usual shares by
the Chinese remainder theorem. Thus the probability
of the same event as (2) under all survivors is

    H/(N φ(b)) [ρ_b+o(1)].                                   (3)

The common period divides b z!=N^o(1), negligible
even compared with H/φ(b). More explicitly, the
screen density is at least 1/z by telescoping the
factors 1−1/j for integers j from 2 through z.
An incomplete period therefore costs at most
O(b z! z φ(b)/H)=o(1) inside the brackets.
Removing primes from the survivors changes the
**whole law** by O(z/log N)=o(1) in total variation.
We pay this once, after summing over events.

For two observation laws with equal priors, the
best accuracy is one minus half their overlap, the
sum of the lesser probability in each cell. At a
rational position the best score with arbitrary
answers on all b marks is therefore

    1 − [ρ_b + min(ρ_b,1−λ)]/4 + o(1).                       (4)

Indeed a nonprincipal real character takes +1 and
−1 equally often on the reduced residues, since
multiplication by a residue of sign −1 swaps the
two sets. The formula also works with λ=0.
With (G) the result is 1−ρ_b/2+o(1), exactly
the asymptotic score of calling a mark prime
when it is a reduced residue.

## Allow any real position

Fix the seed. Take at most M cut points with M≥2
and log M=o(log N). The answer at every cut may
be chosen separately. Set

    J=⌈M log² N⌉,    K=J⁸,    D=⌊N/K⌋.

For each integer h=1,…,J choose a reduced fraction
a/q with 1≤q≤D and |hx−a/q|≤1/(qD), using the
nearest lift. This follows by sorting the first
D+1 multiples starting at zero on the circle
and taking two within 1/D.

### A good rational approximation

If some q≤K we can write

    x=A/b+δ,       b≤KJ,      N|δ|≤2K,

by dividing that approximation by h. For n in
one residue r modulo b the decision is determined
by Ar/b+δn on the circle. As a function of the
real variable n in [N,2N) it crosses each cut
O(K) times when δ≠0. Split into O(MK) consecutive
integer intervals of constant decision, allowing
singletons for exact hits. At δ=0 just one piece
suffices. Do this separately for each residue.

Discard all pieces shorter than N/(bMK log⁴ N).
Even counting every integer in each piece this
costs O(N/log⁴ N) sites, of vanishing probability
under both labels and among screen survivors.
All remaining intervals have length N^(1−o(1)).
Give away the residue and the piece containing n.
On this refinement (2) and (3) still apply. In
each reduced residue the lengths add up to at
most N, so the bracket errors sum to o(1) in
probability. Including the discarded lengths in
the main terms would also change them by o(1).
Thus the overlap gives **the same upper bound
as (4)**. The actual decisions may use less
information than this refinement.

### When every q exceeds K

Write e(t)=exp(2πit). For the prime list work
first with the von Mangoldt weights Λ(n), equal
to log p at prime powers and zero elsewhere.
For composites use the normalized screen

    W(n) = ∏_{p≤z} [p/(p−1)] 1_{p does not divide n}.

Normalize each weight by its sum in [N,2N),
asymptotic to N by prime counting and periods.
Their respective probability laws differ from
the desired laws by o(1) in total variation.
Indeed powers of exponent ≥2 cost O(√N log² N)
in total weight by counting bases and exponents,
and log p/log N=1+O(1/log N). Use the removal
argument for W. Make these replacements **once**
on the full events, avoiding a factor J.

Uniformly for 1≤h≤J the normalized mean of
e(hxn) under Λ has magnitude at most

    O(log⁴ N (K^(−1/2)+N^(−1/5))).

Use [Vinogradov's estimate in Ruzsa and Sanders,
Theorem 6.1](https://arxiv.org/pdf/0710.0644#page=10)
at the two endpoints, with Q=D there and our
K<q≤N/K. Their shift by one in Λ(n+1) changes
only the phase after shifting the summation index.

For the screen use its finite Fourier expansion
with period P=∏_{p≤z}p≤z!=N^o(1). The coefficient
at each reduced frequency r/d with d dividing P
has magnitude 1/φ(d). Indeed each local factor
has coefficient 1 at zero and −1/(p−1) at the
other p-th fractions by the geometric sum. The
resulting sums of frequencies are all distinct
modulo one by reduction modulo each prime after
multiplication by P. Nonzero local frequencies
occur exactly at the primes in d.

Of the P frequencies, keep a nearest one to −hx.
All others are at least 1/(2P) away, so together
cost O(P²/N) by the geometric sum. For the nearest
frequency r/d use two cases.

* If d≥√K, its coefficient has magnitude at most
  √2 K^(−1/4) since p−1≥√p for primes p≥3.
* Otherwise the distance of hx+r/d to an integer
  is at least 1/(qd)−1/(qD)≥1/(2qd), since q>d
  and D≥2d for large N. The geometric sum costs
  O(qd/N)=O(K^(−1/2)) after normalization.

Thus both sets of normalized Fourier means have
maximum absolute value o(1/J). To transfer this
to decisions with M cuts take the Fejér kernel

    F(t)=|Σ_{l=0}^{J−1} e(lt)|²/J.

It has integral one, frequencies below J in
absolute value and coefficients at most one.
At distance u>0 from the nearest integer it is
at most 1/(4Ju²) by the geometric sum and
sin(πu)≥2u for 0≤u≤1/2. Its mass outside
distance w=1/(M log N) is O(1/(Jw))=o(1).

Enlarge the set of angles giving the answer
prime by distance w. This adds length at most
2Mw even with isolated points. Convolve its
indicator with F. The result is at least 1−o(1)
on the original set and nonnegative elsewhere.
Its mean under each weighted law is the enlarged
length plus o(1) by summing the Fourier bounds.
Apply the same argument to the complement.
Both actual laws therefore give the original
set's length up to o(1), so accuracy is 1/2+o(1).

### Noise and the optimal budgets

For uniform noise the probability of saying prime
as a function of the true angle has Lipschitz
constant at most 1/(2ε). Indeed it is an average
over an interval of length 2ε. On each of
⌈log N/ε⌉ equal bins replace this probability
by its value at the center. This costs o(1)
in accuracy. Randomized decisions on these bins
cannot beat the best deterministic choices.
All bounds are uniform for each fixed seed,
so averaging over the seed is allowed.

In all three devices the denominator b used
above satisfies log b=O(T) for the fixed α
budget and log b=o(log N) in the general case.
Only distinct primes above z matter in ρ_b.
By [the reciprocal sum argument of 360](../360-marks/PLAN.md#how-to-spend-the-marks),
in the first case

    ρ_b ≥ min(1,1/(2α)) − o(1).

Indeed primes above max(z,T) contribute at most
(log b)/(max(z,T) log(max(z,T)))=o(1) to the
reciprocal sum. When T>z the intervening primes
contribute at most log(2α)+o(1) for α>1/2.
For the general budget use log N in place of T
to obtain ρ_b≥1/2−o(1).

With (G), (4) now gives the upper bounds in (1)
and the general 75% bound. The lower bounds
need no recent input. Guessing gives 1/2. For
α>1/2 take 360's pattern with all primes above
z through T/2. The product b has log b∼T/2,
so the bins fit, and ε=exp(−T) is below 1/(2b).
The noisy reading can recover the same mark by
rounding. For 75% use the primes through
log N/log log N and ε=1/(4b).

### What survives without the recent preprints?

The older argument still gives (4) at rational
positions and as an upper bound for the rational
approximation case. Dropping the minimum in (4)
gives an upper bound of 1−min(1,1/(2α))/4+o(1)
at the fixed budget and 87.5%+o(1) in general.
These are upper bounds only.

For 0<α≤1/2 there is a more precise implication
in each direction using only the older inputs.
A fixed positive advantage along a sequence
forces λ bounded away from zero by (4) since
ρ_b→1. Hence there must be real zeros with

    1−β = O(1/log N) = O((log f)^(−1/α))

for primitive conductors f dividing b and
tending to infinity. Here log f≤log b=O(T).
Bounded conductors have only finitely many
characters, each with isolated zeros near one.

Conversely, suppose such a family existed with
1−β=O((log f)^(−1/α)). Take N rounded up from
exp((2 log f)^(1/α)). The zero then lies in
the exceptional range for b=f and λ stays
bounded below. An exact f-mark reading at 1/f
has optimum 1/2+λ/4+o(1) by (4). It also fits
the noise budget by rounding. Thus the older
estimate would detect a fixed advantage under
that hypothesis. The gap (G) excludes the
hypothesis. No numerical study of zeros enters
the checks below.

## Exact challenges before scoring

Use standard Python integers and fractions. No
pilots or input tables. Test N=128,256 and for
each use exactly M=2,4,8,11 bins in that order.
Let P,C now be the two list sizes. Compare

* the **aligned** score at x=1/M with the best
  decision on each mark,
* the **grid** optimum over every x and common
  rotation of M equal half-open bins, allowing
  the best decision on each bin,
* the **noise** optimum over every x with
  ε=1/(2M) and arbitrary measurable decisions.

### Why a rotation average gives the noise score

Subtract the known common shift Nx from the
angles and put d=n−N. Write Mx=j+y with
0≤j<M an integer and 0≤y<1. A rotated grid
reports, up to a cyclic relabeling,

    floor(d(j+y)+t) modulo M,         0≤t<1.

The noisy camera reports Y=d(j+y)+U modulo M,
where U is uniform on [−1/2,1/2]. It gives
t={1/2−Y}, with braces denoting fractional part.
This t is uniform and independent of n. Since
Y+t is a half integer, Y+t−1/2 modulo M is
precisely the grid report almost surely. These
two outputs together also recover Y. Hence
the best noise score at x is the **average**
over t of the best grid score at x,t. The
decisions achieving it are measurable since
only finitely many changes occur for fixed x.
At x=1/M both devices give the aligned score.

### Search the continuum without angle rounding

For each j partition [0,1] in y by **all**
reduced fractions with denominator at most
N−1, including 0 and 1. Within any open piece
all floors at t=0 are constant and the order of
changes at t={−dy} is fixed. Indeed a crossing
requires (d−d′)y integral for distinct offsets,
and a wrap requires dy integral for d≠0.
The offset d=0 is absent on these screened lists.

Thus the best grid score over t is constant in
each open piece. Even an assignment at a vertex
can be reached nearby. Move t a little forward
first so all boundary points stay in their
half-open bins, then move y. An integer change
in t merely rotates the indices. For noise the
length between successive changes is affine in y,
so the average is affine on each piece. It is
continuous at vertices since moving a finite
number of uniform intervals by a vanishing
distance changes both laws by vanishing total
variation. The noise maximum is therefore
attained at a vertex. Omit y=1 since it repeats
the next j at y=0, returning to j=0 cyclically.

* The driver crosses out multiples and uses
  signed weights C per prime and −P per screened
  composite. A grid with bin sums w_i has best
  accuracy 1/2+Σ|w_i|/(4PC) by choosing the
  more likely label in each bin. Sweep t in
  increasing order. Update ties together.
  For grid maxima use the mediant (a+c)/(b+d)
  between consecutive fractions a/b,c/d. For
  noise use each left vertex and integrate the
  score exactly over the rotation intervals.
* The checker uses individual classroom tests
  and counts overlap. Its grid score is one
  minus Σ min(Cu_i,Pv_i)/(2PC) for bin counts
  u_i,v_i. Take the ordering just to the right
  of each left vertex r/s. Use the floors there
  and order by {−dr/s}, putting zero last as
  one and breaking ties by decreasing d. Indeed
  as y increases each change time moves left
  with speed d. For noise at that vertex use
  instead the circular intervals of length s
  starting at d(js+r) on circumference Ms,
  translating all starts by the same half width
  from the centered model. Integrate the lesser
  of the two densities by sweeping the endpoints.
  With u,v active intervals the overlap per unit
  length is min(Cu,Pv)/(PCs).

Enumerate fractions by the Farey recurrence in
the driver and directly by coprime pairs in the
checker. For clarity start with 0/1,1/(N−1).
Given a/b,c/d take the next fraction
(kc−a)/(kd−b) with k=⌊(N−1+b)/d⌋. Neighboring
fractions have determinant bc−ad=1 and denominator
sum greater than N−1. Both properties persist by
substitution, with the new denominator between
1 and N−1. No eligible fraction can be between
such neighbors since its denominator is at least
their denominator sum by the determinant identity.
Thus the increasing recursion reaches 1/1
without omissions.

### Tables and predictions

In `grid.csv` store N,z,M,P,C, the number of
open pieces summed over j, aligned score, grid
optimum and the number of open pieces attaining
it. In `noise.csv` store N,M, the number of
tested vertices summed over j, score at 1/M,
noise optimum and the number of tested vertices
attaining it. Save only aggregate counts and
exact reduced fractions. Independently compare
all fields, row order and both counts of eight.

Require identical aligned scores, equal positive
numbers of pieces and vertices, valid maximizing
counts and

    1/2 ≤ aligned ≤ noise ≤ grid ≤ 1.

Require each score nondecreasing from M=2 to 4
and from 4 to 8. The grids refine, aligned marks
can be reduced to the smaller index, and the
wider uniform noise is a mixture of two translates
of the narrower one. For **each** N at M=4,8
predict all three strict comparisons, grid above
noise and each optimum above aligned. Keep every
miss including ties. Any disagreement leaves
the affected result unresolved. The finite
checks have no dependence on (G).
