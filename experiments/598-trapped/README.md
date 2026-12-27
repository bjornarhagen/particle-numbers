# 598 · A passive mask can trap an oscillation

**The linearized feedback loop has
exactly three modes below the free
propagation band. Removing one link
leaves two.** Each individual active
mask contributes enough attraction to
guarantee a mode. The loop itself is
unnecessary for this effect.

The traveling packet of [590](../590-echo/)
put about 2.22% of its linear energy
in these modes. Their combined phase
gave a close timing reference on our
interval. A local reading mixed this
oscillation with passing waves and
gave much larger errors.

## The count is a continuum result

Linearize the three real fields at
the vacuum 1. The displacement vector
z solves z_tt=−Hz with

    H = −∂xx + 2 Id − 2 M(x).

M is symmetric. Each off-diagonal
pair contains the corresponding mask.
Outside the masks a mode of squared
frequency λ<2 obeys z_xx=(2−λ)z.
It has exponential spatial behavior
there. On the infinite line a square
integrable mode must decay on both
outer tails.

Use the [min–max principle](https://www.nielsbenedikter.de/advmaphys2/spectral_analysis_1.pdf#page=2)
on the periodic ring or on the line.
The operator is self-adjoint with a
bounded symmetric matrix potential.
On the line the essential spectrum
starts at 2. Multiplying the free
resolvent at −1 by the compactly
supported mask matrix gives a
square-integrable kernel, since
the free convolution kernel decays
exponentially. The resolvent identity
therefore gives a compact difference
and the essential spectrum is unchanged.

### One trial per active mask

At a link between components i,j let
σ be the mask sign and y the distance
from its center. The attractive
combination (z_i+σ z_j)/√2 gets a
potential reduction

    V(y) = 1.5 cos¹⁶(πy/8),    |y|≤4.

The orthogonal combination has the
opposite change. The masks have
disjoint supports, so H≥.5 in
quadratic form. There is no negative
or zero eigenvalue.

In the attractive direction use a
trial cos(πy/16) cut to zero at |y|=8.
It is continuous with square-integrable
weak derivative and has norm squared
8. Its square is at least 1/2 over the
radius-4 mask. The integral of the
sixteenth power there is
8·binom(16,8)/2¹⁶. Thus its quotient
is at most

    2+(π/16)²−.75 binom(16,8)/2¹⁶ < 1.892.

The radius-8 trials touch only where
they vanish. Their span gives at least
one eigenvalue below 2 per active
mask, counting multiplicity.

### Why no more fit

Impose the single condition that the
attractive component w vanish at the
center of each active mask. On either
half of that mask,

    |w(y)|² ≤ y ∫₀⁴ |w′|²,   0≤y≤4,

using distance from the center. The
coefficient ∫₀⁴ yV(y) dy is at most
6/π². Indeed cos u≤exp(−u²/2) on
[0,π/2] by integrating tan u≥u, so
V(y)≤1.5 exp(−π²y²/8). These potential
reductions consume less than the local
derivative energy. On a subspace of
codimension at most the number of
active links, the quotient is at
least 2. This proves the upper count.

The count concerns the whole linear
operator. It does not locate a unique
eigenvector at each mask. Each exact
eigenvector below 2 supplies a pure
oscillation of constant amplitude.
Combinations can beat or dephase.

### Wider masks in the longer chain

For [593](../593-stages/) take the
homogeneous part of the limiting
receiver equations. Omit the drive
from the carrier. Four active receiver
links of spacing 14 have

    V(y) = 1.5 cos¹⁶(πy/12),    |y|≤6.

Use radius-7 trials cos(πy/14).
On |y|≤1 their squares exceed .9
and V exceeds .75 by cos u≥1−u²/2.
The quotient is less than

    2+(π/14)²−2·.9·.75/7 < 2.

For the upper count the Gaussian
estimate now gives 13.5/π²>1.
Sharpen it as follows. On [0,6]
impose w(0)=0 and set

    A f(x) = √V(x) ∫₀ˣ f(y) dy.

Then ∫V|w|²=‖A w′‖². The kernel
of AA* is √V(x) min(x,y) √V(y).
Cauchy–Schwarz on its rows gives

    ‖A‖⁴ = ‖AA*‖²
        ≤ ∫∫ V(x)V(y) min(x,y)² dx dy
        ≤ .991575737 < 1.

The last inequality uses rational
upper sums. On 8192 equal cells
of length h, bound V by its left
endpoint value using π>3.14159
and the upper Taylor polynomial
for cosine through degree 12.
The omitted alternating tail starts
negative and decreases in magnitude.
Round upper bounds upward.
For cells i,j numbered from zero
the exact integral of min(x,y)²
over their rectangle, divided by h⁴,
is i²+i+1/3 for i<j and
i²+2i/3+1/6 for i=j. A running tail
sum handles the off-diagonal cells.
The checker uses 16384 cells, degree
16 and right endpoints for the
minimum, obtaining less than
.991575709. Both compare integers.
The same codimension argument gives
exactly four trapped modes in this
homogeneous receiver operator.

## What a moving pulse excites

Return to the radius-4 triangle
on the periodic ring. For middle
sign m=±1 the three computed λ are
approximately 1.42262064, 1.42262630
and 1.42263196. Removing the middle
mask leaves two near 1.42262630.
The data resolve no difference
between the spectra for the two
nonzero signs.

Use the projector P onto the whole
cluster. This avoids picking a
particular basis in a nearly
degenerate space. Write w=z_t, and

    L = (‖Pw‖²+⟨Pz,H Pz⟩)/2.

The same expression with P replaced
by the identity gives Q. In the
linear system both are constant
since P commutes with H. At finite
amplitude even Q differs from the
conserved nonlinear energy.

Let ψ be the normalized projection
of the first cosine trial. Use
ω²=⟨ψ,Hψ⟩. For timing, unwrap
the argument of q−ip/ω at intervals
of 1/8, starting with the measured
launch phase. Compare its change
to ωt. Use either q=⟨ψ,z⟩,
p=⟨ψ,w⟩ or the local pair zᵤ,wᵤ
at x=0.

Initial L/Q was about .022225 for
all nine launches. The table gives
peak L relative to launch and maximum
absolute phase errors in radians
through t=80. All three m agree to
the precision shown.

| Amplitude | Peak L/L(0) | Projected | Local |
|---|---:|---:|---:|
| Linear limit | 1 | <10⁻⁶ | 2.386 |
| .06 | 1.251 | .0664 | 2.345 |
| .12 | 1.550 | .1260 | 2.305 |

No launch lost half its starting L
in the sampled window. The projected
modulus stayed above .359. The local
modulus reached .0314 in the linear
case. Small modulus makes a measured
phase more sensitive to errors in
position and velocity.

This reference needs a known
frequency, a spatial projection,
velocity, initial phase and a
history for counting cycles. The
local alternative performed poorly.
Removing the middle link had little
effect on the timing scores.
Nonlinear energy can move between
modes. [Soffer and Weinstein](https://arxiv.org/abs/chao-dyn/9807003)
study radiation damping in related
wave systems. Their conclusions
cannot establish a lifetime here.

## Numerical checks

Run `python trapped.py` and
`python check.py --details` with
NumPy beside the 590 study. The
[plan](PLAN.md) defines both tables.
The Fourier solver preconditions
the residual on a trial subspace.
The finite-difference checker uses
block inverse iteration with different
initial vectors. Its inner fixed-point
map contracts by at most 3/4 since
the free inverse has norm ≤1/2
and the coupling norm is ≤1.5.
Spatial eigenpair residuals were
at most 1.23 × 10⁻¹⁰. Maximum
scaled changes were 8.05 × 10⁻⁹
on replay refinement and 4.14 × 10⁻⁸
between methods. The count comes
from the form bounds above. The
frequencies, overlap and timing
errors are numerical estimates.
