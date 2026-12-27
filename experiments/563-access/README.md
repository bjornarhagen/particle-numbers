# 563 · When two readers must measure together

**A joint measurement can matter even if
the readers can reach every detector that
holds the phase correction.** In the
four-level example below, a joint test
with a one-bit answer restores unit
visibility. Even with perfect classical
communication, separate measurements
cannot exceed 1/4. If a third device first
records one detector in the usual basis,
even the joint test is limited to 1/4.
Nobody needs to look at that record.

This concerns phase correction applied
to the path before recombination. Every
trial contributes. The detector readout
alone never changes the unsorted fringe.
These are prescribed quantum operations.

## What any reader can do

Split the detector into an accessible
register A and an inaccessible register
B. Use [the plan's](PLAN.md) balanced
path state

    (|0⟩ e₀ + |1⟩ e₁)/√2.

The normalized detector states eⱼ have
amplitude matrices Eⱼ with rows indexed
by A and columns by B. Include any
uncontrolled purifying system in B.
Define

    T = E₁ E₀†,    ρⱼ = Eⱼᵀ E̅ⱼ.

Here ρⱼ is what B would hold for a
single path j. For a measurement on A
let the positive effects Mᵢ sum to the
identity. A projective measurement uses
orthogonal projections. Apply phase
factors zᵢ of unit magnitude to path 1
after outcomes i. Expanding squared
amplitudes gives

    P(0) = [1+Re(exp(iφ) Σᵢ zᵢ tr(Mᵢ T))]/2,
    V = |Σᵢ zᵢ tr(Mᵢ T)|.

The cross terms already include the
outcome weights. Summing without the
phases leaves tr T. With feedback we
can align all terms. This is the
[limited-access erasure](https://arxiv.org/abs/1410.2313)
problem of Miatto, Piché, Brougham and
Boyd. See also their [random-state
analysis](https://arxiv.org/abs/1502.07030).
Here we choose structured test states.

### Constructing an optimal measurement

Write T=Σⱼ σⱼ |uⱼ⟩⟨vⱼ| by singular value
decomposition. For each pair, positivity
and Cauchy–Schwarz give

    Σᵢ |⟨vⱼ|Mᵢ|uⱼ⟩|
      ≤ Σᵢ √(⟨vⱼ|Mᵢ|vⱼ⟩ ⟨uⱼ|Mᵢ|uⱼ⟩) ≤ 1.

Thus V≤Σⱼ σⱼ, the trace norm ‖T‖₁.
Use a unitary W sending every uⱼ to vⱼ,
completing the bases on zero singular
values. Measure W's spectral projections
on A and use their eigenvalues for zᵢ.
The sum becomes tr(WT)=Σⱼ σⱼ. This
attains the bound.

### Why B decides the limit

The polar factors of Eⱼ preserve lengths
on the supports of √(Eⱼ†Eⱼ)=√(ρⱼᵀ).
Removing these outer isometries from T
preserves its nonzero singular values.
Taking a transpose therefore gives

    V_best = ‖T‖₁ = ‖√ρ₀ √ρ₁‖₁ = F.

We use root fidelity F. Its square is
[Uhlmann's transition probability](https://doi.org/10.1016/0034-4877(76)90060-4).
Indeed tr(WT) is the overlap after an
optimal unitary on the purifying register.

Write D=‖ρ₁−ρ₀‖₁/2 for twice optimal
single-path calibration success on B
minus one. We obtain the [Fuchs–van de
Graaf bounds](https://arxiv.org/abs/quant-ph/9712042)

    1−D ≤ V_best ≤ √(1−D²).

* Apply W to one purification. This
  leaves its state on B unchanged.
  The resulting two pure states have
  overlap F and so discrimination score
  √(1−F²) by [561](../561-records/).
  Allowing only measurements on B
  cannot improve the score.
* Let X=√ρ₀, Y=√ρ₁. In an eigenbasis of
  X−Y with eigenvalues λⱼ the diagonal
  of X²−Y² is λⱼ(Xⱼⱼ+Yⱼⱼ). Its absolute
  sum is at least Σ λⱼ² because both
  diagonals are nonnegative. Measuring
  this basis gives 2D ≥ Σ λⱼ² =
  2−2 tr(XY) ≥ 2−2F.

In 561 before redistribution, k accessible
detectors leave pure conditional states
on the remaining m−k. The upper bound is
attained at r^(m−k). After redistribution
the inaccessible states coincide as soon
as k≥1, so perfect phase recovery follows.
Mixed states can give a strict gap. At
x=.5 in [control 1](controls.csv), the
two reduced states on B do not commute
and .868007 < .988358 < .991251. In
control 0 the lower bound is attained
for every x. D alone cannot determine F.

## A sharp gap between separate and joint readings

Give each reader a d-level register A₁
or A₂. Pair each with a register in B
in the state Σⱼ |j⟩|j⟩/√d. On path 1
apply U=cI+i sS to A, where S exchanges
the two registers, c=cos θ and s=sin θ
for 0≤θ≤π/2. This is unitary since S is
self-adjoint with S²=I. Include a hidden
bit in B whose states for paths 0,1 are
(1,0) and (h,√(1−h²)) respectively.
Then

    T = h U/d²,   D = √(1−h²),   V_best = h.

Indeed the two B registers together are
maximally mixed on both paths. Only the
extra bit can identify the path on B.
Since tr S=d, the unread visibility is
h√(c²+s²/d²). The two effects (I±S)/2
read the swap sign. Their cross terms
are h w± exp(±iθ) with w±=(1±1/d)/2.
Sending one bit to apply the opposite
phase attains h.

What if the readers can talk but have
no joint gates or shared entangled
resources? Every complete transcript
of local operations has a product of
positive effects. Forgetting part of
the transcript adds such effects.
We can bound all measurements whose
effects M are sums of positive products.

For each nonzero M put x=tr(MS)/tr(M).
Since tr[(P⊗Q)S]=tr(PQ)≥0 for positive
P,Q, and S≤I, we have 0≤x≤1. With
weights tr(M)/d² the mean of x is 1/d.
The contribution per unit weight after
phase correction is h√(c²+s²x²). This
norm is convex in x and so lies below
the chord h[c+(1−c)x]. Therefore

    V_separate ≤ h[c+(1−c)/d].

Measuring both registers in the same
basis gives x=0 or 1 and attains equality.
Using the Fourier basis on just the second
instead gives x=1/d on every outcome,
hence no gain over the unread signal.
At θ=π/2 every separable readout gives
at most h/d even with optimal phases.
The argument uses swap symmetry as in
[Eggeling and Werner](https://arxiv.org/abs/quant-ph/0203004).

### What this does and does not witness

The joint state of **path and A** after
discarding B is separable across that
division. To see this, choose any swap
eigenbasis on A. Pick one basis vector
uniformly and give A that vector. For
its sign ± give the path equal diagonal
weights and lower-left density entry
h exp(±iθ)/2. This mixture reproduces
the joint state, since both A diagonal
blocks are I/(2d²) and the lower-left
block is T/2. One can even model the
path as a random phase with those
conditional means for these port scans.

The gap concerns the permitted readout
on **A₁ versus A₂**. Some joint basis
vectors there are entangled. A fringe
after phase correction is insufficient
evidence of path–A entanglement or of
any Bell violation. We have made no
Bell sampling assumption in this test.

## Two ways to lose the advantage

**Corrupt the reported sign.** Let
z±=w± exp(±iθ). If an independent flip
occurs with probability p, the reported
classes have cross terms
h[(1−p)z± + pz∓]. Add their magnitudes.
At θ=π/2 and p≤1/2 this simplifies to
h max(1/d,1−2p). Beyond p=(1−1/d)/2
even the optimal phase rule gives no
improvement. A fair flip removes the gain
at every θ.

**Copy A₁ in the computational basis.**
Store the result in a fresh register of
B. This is a unitary controlled addition
into a blank, with the recipient left
unread. Consider the sector where the
copy is i. For each j, the two possible
vectors on the original B registers are

    |i,j⟩,    c |i,j⟩ + i₀ s |j,i⟩

where i₀ is the imaginary unit. Include
the hidden bit as before. For fixed i,
different j occupy mutually orthogonal
blocks. Different i have distinct copies.
Each block has weight 1/d² on either path.
The overlap magnitude is h for i=j and
hc otherwise. Both the root fidelity and
the path score add over the weighted
blocks, giving

    V_best after copy = h[c+(1−c)/d],
    D after copy = √(1−h²)/d + (1−1/d)√(1−h²c²).

Thus the copy removes the entire joint
advantage. The path alone is unchanged.
The copied digit itself is uniform on
both paths. Its correlations with the
other B registers make the difference.

Here are [simulated visibilities and
path scores](tests.csv) for d=4 and h=1.

| θ | Unread V | Separate V | Joint V | Joint V at 10% flips | Best V after copy | D after copy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 1 | 1 | 1 | 1 | 0 |
| π/4 | .728869 | .780330 | 1 | .906987 | .780330 | .530330 |
| π/2 | .25 | .25 | 1 | .8 | .25 | .75 |

## Costs and verification

The branch matrices cost 2d⁴ complex
slots each, or 2d⁵ after the copy. The
general reader stores a d²-by-d² matrix
and uses O(d⁶) dense operations for the
singular value decomposition. Constructing
T from the branches also costs O(d⁶)
before the copy and O(d⁷) after it. The
driver separately forms and diagonalizes
the larger B matrices to test the bounds.
These costs include no tomography. A
reader using this method must already
know the detector model or estimate T.

The swap example has a short description.
It requires two entangled pairs, a path
controlled partial swap and the hidden
bit coupling. The reader can measure
swap sign with one blank ancilla, a
Hadamard, a controlled swap and another
Hadamard followed by reading that bit.
Expanding this circuit gives the two
projections above. An actual joint
operation and timely communication to
the path are still needed.

If each corrective phase has error at
most δ≤π/2, projecting onto the intended
direction guarantees at least cos δ
times the ideal visibility. This assumes
accurate measurement effects. If the
reader constructs W for an estimate
T′ with ‖T′−T‖₁≤ε, then
|tr(WT)|≥‖T′‖₁−ε≥‖T‖₁−2ε.

The [driver](access.py) applies the
optimal basis, sums joint port weights
at four phases and computes B's path
score by eigenvalues. The [checker](check.py)
uses the block overlaps, multiplicities
of swap signs and, for two-dimensional
states, F²=tr(ρ₀ρ₁)+2√(det ρ₀ det ρ₁)
by squaring the sum of two singular
values. All 63 tests and 18 controls
agreed at the saved precision of 10⁻¹⁰.

    python run.py 563
    python -B experiments/563-access/check.py --details
