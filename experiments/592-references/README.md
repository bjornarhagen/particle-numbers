# 592 · How much does a quantum reference help?

**An unknown common phase hides the
answer in each group separately. Put
the groups together and an ordinary
quantum measurement can read it with
bounded error.** One signal and one
reference distinguish a relative
phase of zero from π with probability
3/4. For zero versus π/2 the success
probability drops to about .677.
Losing either qubit leaves both
tasks at chance.

With a fixed budget of identical
equatorial qubits, split them as
evenly as possible between signals
and references for either task. Below
we give an analytic proof at π and
a proof with finite exact checks at
π/2. These results apply to a specified
preparation family and unrestricted
joint measurements conserving total
excitation. Optimizing arbitrary
entangled input states is a different
problem.

## The experiment

Use standard quantum mechanics.
Supply m reference qubits q(α)
and n signals q(α+θ), with

    q(β) = (|0⟩ + exp(iβ)|1⟩)/√2.

The source prepares all N=m+n
qubits in a product with one common
phase α. The two labels θ=0 and θ=δ
have equal prior probabilities. A
phase reference requires physical
preparation. We assume no other
clock or oscillator supplies it.
Allowed effects commute with total
excitation number. Equivalently we
can average the states over a common
unknown α, since this preserves all
such statistics and the optimal
measurement below respects the same
symmetry. This U(1) acts on the
excited level of each qubit. It is
different from a global scalar phase
on a state vector.

The averaging erases matrix entries
between different total excitations.
If each group has its own independent
uniform phase, it also erases entries
between different **signal** counts.
The two density matrices then agree
exactly. Tracing out either entire
group has the same operational effect
on discrimination.

## Optimal single-trial error

For a common offset, sector k has
weight pₖ=binom(N,k)/2ᴺ under either
label. Within that sector the state
is pure. A basis string with b excited
signals carries the factor exp(i b θ).
Thus the overlap of the two normalized
sector states is

    zₖ = [xᵏ](1+x)ᵐ(1+exp(iδ)x)ⁿ / binom(N,k).

Let uₖ=|zₖ|². The minimum average
error is

    e = Σ pₖ (1−√(1−uₖ))/2.

Indeed if P announces δ, the success
probability is

    1/2 + Tr[P(ρδ−ρ₀)]/2.

Choose the positive spectral projector
of the difference. No effect between
zero and the identity can do better,
as seen in its eigenbasis. The sector
difference has at most two nonzero
eigenvalues ±pₖ√(1−uₖ), from its zero
trace and the trace of its square
2pₖ²(1−uₖ). This is the
[Helstrom measurement](https://arxiv.org/abs/0810.1970).
No outcomes are discarded. The vacuum
and fully excited sectors force
positive error for every finite N.
Sector one already improves on chance
if both groups are present.

## A useful overlap identity

Set A=Σ pₖ uₖ, B=Σ pₖ uₖ² and
s=cos(δ/2). The identity
2(1−√(1−u))=u+(1−√(1−u))² gives

    A ≤ 4e ≤ A+B ≤ 2A.

There is a second way to compute A,

    A = Σⱼ binom(m,j) binom(n,j) s^(2j) / binom(N,m).

Choose a uniform random binary string.
Conditional on this string, zₖ is
the mean phase factor from a uniform
n-subset of signal positions. For its
squared magnitude use two independent
subsets and conjugate the second
factor. If the subsets differ by j
removals and j additions, averaging
over independent bits gives s^(2j).
Counting the second subset proves
the identity.

For δ=π only j=0 contributes. Thus
with m fixed and positive, e is of
order N^(−m). With m near N/2 it
is of order √N/2ᴺ by Stirling's
formula. For δ=π/2 at fixed m, A
tends to 2^(−m) as the two excluded
m-subsets become disjoint with
probability tending to one. Here
more signals alone cannot drive the
error to zero. At balance A decays
exponentially for either phase.
For example, the numerator in A
is at most (1+s)ᴺ, and the largest
binomial coefficient is at least
2ᴺ/(N+1).

| m,n | Error at π/2 | Error at π |
|---|---:|---:|
| 1,1 | .323223 | .25 |
| 1,63 | .149242 | .00395341 |
| 32,32 | .0000100763 | 1.63522 × 10⁻¹⁹ |

## Why balance wins at π

Swapping the group sizes conjugates
each overlap up to a phase. Assume
m≤n. The two extreme sectors add
p=2/2ᴺ to 4e **beyond** their
contribution to A. Hence 4e≥A+p.

At balance and N≥3 the interior
sectors have uₖ≤1/(N−1)². For
N=2m expand (1−x²)ᵐ. The absolute
overlaps at k=2j are
binom(m,j)/binom(2m,2j), with ratio
(2j+1)/(2m−2j−1) to the next one.
The odd terms vanish. For N=2m+1
multiply by (1−x). The magnitude at
k is binom(m,⌊k/2⌋)/binom(N,k).
The ratio from even to odd is
(2j+1)/(N−2j), then one from odd to
even. So the largest interior magnitude
is 1/(N−1) for even N and 1/N for
odd N.

Thus at balance 4e≤A+p+A/(N−1)².
Any less even split raises A by at
least a factor 1+2/N by the adjacent
binomial ratio. This exceeds the
possible correction. At N=2 use the
one-pair example, and N=1 is a tie.

## Why balance wins at π/2

Here s=1/√2. We first show A grows
as the split moves away from balance.
For m≤n, m>0, move to m−1,n+1.
The probabilities of j in the subset
argument acquire the factors

    rⱼ = (n+1)² (m−j) / [m²(n+1−j)].

They decrease with j, as does s^(2j).
Thus A strictly increases. Indeed
these factors have mean one and
positive covariance with s^(2j),
by pairing two independent draws.

**Finite certificate.** For N≤64
we tested every split using outward
integer bounds on the radicals.
For 65≤N≤255 it suffices to compare
A+B at balance against A′ for the
next less even split. Exact rational
arithmetic gave (A′−A−B)/A at least
.0023075, smallest at N=254. Thus
the balanced upper bound beats every
unbalanced lower bound.

**Remaining sizes.** Assume N≥256
and balanced m,n. Weight j by the
terms in A normalized to sum to one.
Under these weights

    E[(j/(n+1−j))²] ≤ s².

Shift the sum by one. Each previous
weight gains the factor
s²(m−j)/(n−j)≤s² for j<m. Hence
E[j/(n+1−j)]≤s. Writing d=n+1−m
equal to one or two,

    A′/A = E[rⱼ]
          ≥ (m+d)(m−ds)/m²
          > 1 + 1/(4N).

The last inequality uses m≥128,
s<5/7. It remains to show B/A
is smaller than 1/(4N).

Put c=(1+s)/2. Multiplying zₖ by
exp(−ikδ/2) and averaging with pₖ
gives a number of magnitude
cos(δ/4)ᴺ. Cauchy–Schwarz gives
A≥cᴺ. To bound B, set t=k/N.
After this same phase shift, pairing
one factor from each group gives
1+2s x+x². For odd N bound the
unpaired factor coefficientwise in
magnitude by 1+x. Evaluating this
positive polynomial bound at t/(1−t)
gives

    |zₖ| ≤ (N+1) [1−2(1−s)t(1−t)]ᵐ.

Indeed after multiplication by
(1−t)ᴺ the binomial weight
binom(N,k)tᵏ(1−t)^(N−k) is a mode
probability and at least 1/(N+1).
Endpoints follow by continuity.

For y=t−1/2 we have
pₖ≤exp(−2Ny²). To see it, bound the
same mode probability by one and
use that binary entropy with natural
logs has second derivative at most
−4 and maximum log 2 at 1/2. The
bracket above is c+2(1−s)y².
Since 8m(1−s)/c≤2N, applying
1+x≤exp(x) yields

    B ≤ (N+1)⁵ c^(4m),
    B/A ≤ (N+1)⁵ (6/7)^(N−2) < 1/(4N).

The final bound holds at 256 and,
after multiplying by 4N, decreases
thereafter by a step ratio at most
(257/256)⁶·6/7. This completes the
comparison for both phase tasks.

## Recording, reversal and loss

Use a neutral two-state pointer
whose two levels have the same
charge. Starting at zero, flip it
conditional on the positive projector
P. The unitary

    (Id−P) ⊗ Id + P ⊗ X

commutes with total excitation
number, where X swaps the pointer
states. The Born probabilities
give exactly the error e. The unitary
is its own inverse. Applying it twice
coherently undoes the record and
restores the input.

If the pointer dephases in its record
basis in between, for example by
copying that basis to an inaccessible
ancilla, the second application still
resets the pointer. But the state
left behind is now

    PρP + (Id−P)ρ(Id−P).

Nobody needs to read the ancilla.
Repeating the same measurement
preserves the outcome statistics.
Dephasing can still change the
relative state within a sector.

Test return by projecting onto the
prepared pure ray in each sector
using the known label for verification.
For uₖ<1 the two outcome probabilities
within sector k are (1±√(1−uₖ))/2,
in opposite order for the two labels.
This follows from the spectral
projectors of the rank-two difference
on the span. Their squared sum gives
return probability 1−uₖ/2. For
uₖ=1 the chosen tie rule leaves
that sector untouched. The weighted
return is therefore

    1 − (A−Σ[uₖ=1] pₖ)/2.

In [54 simulations](controls.csv)
with N≤6, coherent reversal always
restored the input. Dephasing reduced
return in 29 cases. For one signal
and one reference, return after
dephasing is 1 at π and 7/8 at π/2.
The first task has only orthogonal
or identical sector states. Tracing
out a qubit **before** the interaction
reduces the corresponding group by
one because partial trace commutes
with the average over α.

## Comparison with the waves

Both setups illustrate how the choice
of reference frame affects identification.
The classical reader of [599](../599-fronts/)
cannot distinguish a global O(2)
change of the carrier, however many
trials we allow. It can recover
relative dot products from ideal
intensity responses. The qubits lose
their common U(1) orientation under
the measurement restriction but
retain relative phase information.
The quantum error here persists at
finite N even with perfect instruments.
The classical uniqueness theorem
assumes exact data over many launches.
It supplies no Born probabilities.

For background see the [review of
reference frames](https://arxiv.org/abs/quant-ph/0610030),
[finite reference degradation](https://arxiv.org/abs/quant-ph/0602069)
and [programmable discrimination](https://arxiv.org/abs/1007.5497).
Our comparison fixes the initial
product family and one collective
measurement. It does not optimize
reference lifetime or preparation
under repeated use.

## Reproduction

Run `python3 references.py` with
NumPy, then `python3 check.py --details`.
See the [plan](PLAN.md) for units.
The [driver](references.py) groups
signal counts by phase and bounds
radicals at decimal scale 10³⁶. The
[checker](check.py) uses the differential
recurrence of the generating polynomial
and binary scale 2¹⁶⁰. Both check every
split through N=64 and the tail
comparison through N=255. The selected
[648 rows](tests.csv) save exact A
and outward bounds for e. The small
pointer tests use ordinary complex
matrices of dimension up to 128 with
the pointer, checked independently by
the sector formulas. The tables use
rounded probabilities for this part.
No random sampling or actual quantum
hardware is involved.
