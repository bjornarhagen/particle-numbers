# 463 · A tiny ripple can hide the difference between two counts

**The six cameras can receive exactly the same brightness
at 63,245,986 turns and at 126,491,972 turns.** The first
count is Fibonacci. The second is twice that count and
falls between two Fibonacci numbers.

Use the [same wave and clock](../457-nodes/) and the same
six evenly spaced sites as [461](../461-sixsites/).
Keep every initial arrow at unit length with the same
inward push. Leave the larger count alone. At the smaller
one add a sine ripple to the initial angles. Its height
can be **less than 0.0000001 radian**.

The change that matters is the ripple's shape. In 461
it completed one cycle around the ring. Here it completes
six. Each camera now sees the same part of the ripple.
The guarantee in 461 holds for its original family.

## Why exact agreement is possible

Rotating through one camera spacing repeats the launch
up to a common turn of all the arrows. The wave preserves
this relation. So all six brightness readings agree
with one another throughout the motion.

At the observation time, the pure Fibonacci launch beats
the brightness of the larger count. As we increase the
ripple in the chosen direction, the smaller count becomes
dimmer than the larger one. The wave depends continuously
on the launch. At some height in between, the readings
are equal. The [grid argument](PLAN.md#an-exact-match-on-the-uniform-grid)
gives the same conclusion for any fixed grid size once
the counts are large enough.

## What if the reader chooses where to look next?

For arbitrary sites we allow the same small brightness
errors as in 461, at most 1/(8N²) in normalized units
when N is the larger count. The reader can choose each
camera position after seeing every previous reply.

1. Work out where a deterministic reader would look
   if all its replies came from the pure larger count.
2. Build a periodic curve that equals one at every one
   of those positions and has average zero. One way is
   to multiply factors that vanish at the requested
   positions, then rescale and subtract from one.
3. A ripple changes the phase difference between the
   waves arriving from opposite directions. For each
   frequency in our curve, the [construction](PLAN.md#how-to-honor-every-camera)
   tells us what launch angle produces that frequency
   in the phase difference. Choose the scale so the
   smaller count can give the same replies within
   the measurement allowance.

This gives a single launch fixed before the first camera
reading. Since every reply is legal, the reader follows
the predicted path. For the two counts above, the original
bound covers **any seven readings**. A further argument
below raises that to nine. For this construction there
is still a place elsewhere on the ring where the two
pictures differ by more than the error budget.

This result allows the two launches to have different
ripples. It concerns one brightness picture and a reader
whose choices are determined by its past replies.
It leaves open noiseless measurements at arbitrary sites.

## What the programs checked

The two calculations agreed on all [18 constructions](tests.csv)
and [five count pairs](controls.csv). All forecasts passed.
The sites included repeated angles and tight clusters.
The programs verified exact agreement of the prescribed
phase offsets at those sites, and bounded the required
launch derivatives and brightness errors.

For the six equally spaced cameras at the example counts,
the programs bounded the sweep in angle by 9.9618×10⁻⁸
radian and verified the signs at its two ends. Continuity
proves the existence of an exact match. We did not compute
its precise height. The argument covering every possible
choice of sites also comes from the proof.

To replay from the project root use

    python run.py 463
    python -B experiments/463-masking/check.py --details

## After the plan · A stronger bound for arbitrary sites

This is a separate analytic improvement for the noisy
case. The tables retain the original bound. Write m for
the number of sites, n for the Fibonacci count, R=5/2
and k=n/R. Keep k≥20,000,000. The additional condition
k≥128m⁶ can be replaced by **k≥384m⁵**. At n=63,245,986
this allows m=9 since 384·9⁵=22,674,816<k.

Use the mean over the circle, the integral in θ divided
by 2π. Take complex polynomials in exp(iθ) of degree
at most 2m that vanish at all chosen sites. Each site
imposes at most one linear condition, so the dimension
D is at least m+1. Choose a basis r₁ through r_D orthonormal
for the inner product mean(r conjugate(s)). That is,
the basis vectors have squared length one and distinct
vectors have inner product zero. Put

    P(θ)=(1/D) Σⱼ |rⱼ(θ)|²,        H(θ)=1−P(θ).

The mean of P is one. At a fixed angle, the sum in P
is at most 2m+1. Indeed it is the squared length of
the projection of the evaluation vector with entries
exp(−ilθ), l=0,…,2m, onto the basis in coefficient
space. Thus 0≤P<2. The new H still equals one at
each site and has zero mean. Its Fourier coefficients
satisfy Σ|Hₗ|²=mean(|H|²)≤1 by orthogonality.

Let α=γ/π. The residues of lα for 1≤l≤2m lie farther
than 1/(6m) from zero and from one another on the
unit circle of turns. Apply the integer bound in the
plan to each index and each positive difference.
On either side of zero, the j-th closest residue is
at least j/(6m) away. Since |sin(lγ)| is at least
twice the distance,

    Σ_{l=1}^{2m} 1/sin²(lγ) ≤ 2(3m)² Σ_{j≥1} 1/j² < 36m².

For the last bound sum 1/[j(j−1)] for j≥2 and add
the first term. In the inverse formula of the plan use
Cauchy–Schwarz on the positive frequencies and count
their conjugates too. For r=0,…,4, (l/R)ʳ≤m⁴.
The phase and each derivative in physical distance
are therefore bounded by

    (4/k) m⁴ · 6m = 24m⁵/k ≤ 1/16.

This is the same smoothness budget used in the original
proof. The rest of the argument remains unchanged.
