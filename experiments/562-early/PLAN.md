# 562 · Commit halfway through the wait

Keep [543](../543-causal/)'s full model,
two eligible starts, timer, error budget,
local counter and two-height channel.
Recall R=5/2, k=n/R, T=πR/2,
xᵢ=−2 log(bᵢ/exp(−T/2)), λ=1.2772585.
Use the same mⱼ=663300·3ʲ, u₀=2000
and uⱼ=4110·3^(j−1)−10 for j≥1.
As before the gap x₁−x₀ sets j.
Use only one more measurement to choose
a start. Move it from .99m to L=m/2
with m=mⱼ.

**Prediction.** The following selector
and modified reader always recover n,
the selected absolute index and the wait.
No claim of optimal timing. A single
allowed failure refutes the construction.

## Reader

Use the same candidates as [543](../543-causal/README.md#camera-and-reader),
including its square-root bins, frequency
and angular cuts. With starting coordinate
x, measured gap D and trial label h,
write

    s=πmₕ/D,   p=sx+π(N/2−I),   e=s−N/R,
    d=max(0,x+D/2),
    A(D)=.8554+.048D²+.335 max(0,.12−D/2).

Require D<.373 at h≥1. When h≥1
and mₕ/√s≥278.5, also require

    |e|<.26,     |p−(λ+d)e| < A(D)−d/4.

If two candidates remain, the higher
label wins when **I+N is even** for that
candidate. Otherwise take the lower.

## Selector

After peak L compute q=πL/(x_L−x₀).
If j≥1 and q−1<3(uⱼ+2)², use branch 1.
Find the integers n≥10⁷ and H satisfying

    |q−n/R| < .31,
    |q x₀+π(n/2−H)|+λ|q−n/R| < .96.

Choose i=(H+n) mod 2.

Otherwise use branch 2. Compute

    D*=2x_L−x₀−x₁+π/q,
    Q=πm/D*,    s=3Q,    d=max(0,x₀+D*/2).

With p,e formed using s,x₀ as above,
look for any integers N≥10⁷, I with
even I+N and

    |e| < .387,
    |p−(λ+d)e| < π/4+.2(λ+d)−.006.

Choose i=1 if found, i=0 otherwise.
Commit irrevocably. Send the two
unmodified heights bᵢ and bₘ₊ᵢ.

## Proof targets

Seek a true-label proof using the
directed inequality from [512](../512-window/README.md#a-bound-that-uses-the-slope)
at the shifted time T+d. Check that
the proof there applies on the entire
shifted interval. For U=πm/k≤.374
predict

    |Q−πm/(xₘ₊ᵢ−xᵢ)| < .042

for either i. Exploit cancellation at
**both** starts and retain the dependence
on U for sharper bounds in the angular
test. Show the warning catches every
possible wrong higher label at i=0,
then rule out any such winner at i=1
on the same three readings, even across
different future errors. Preserve missed
predictions or unresolved margins.

## Rows

Take n=10⁷,10⁷+1,35000001,42025000,
42025001,379456000,379456001,102334155.
Use [539's cases, offsets, H and report
formula](../539-adjacent/PLAN.md#test-reports)
in order, using .99 of the original
sensor allowance in place of .9.
Use all signs independently at 0,1,L
and m+i, in that order, −1 then 1
for each. Generate the single endpoint
only after committing. Use a second
future with the opposite final sign
from the same commitment. Predict
success on every trial. At the two exact
switching counts predict that swapping
the opposite signs at 0,1 changes j in
every case.

Write 2560 rows in tests.csv with fields

    n,case,a,s0,s1,pilot,end,H,j,m,L,branch,i,b,far,labels,decoded,count,index

Here s0,s1,pilot,end are the four signs.
Use [543's meanings](../543-causal/PLAN.md#cases)
for the other columns.

For controls.csv repeat 543's 20 pure
ambiguous controls using the new pilot
and reader. Predict identical forced
first pairs at both counts, i=1−a
for the lower and i=a for the higher.
Use the fields

    g,a,n,H,j,m,L,branch,i,b,far,labels,decoded,count,index

For both files display heights rounded
down at 10⁻³⁰. All decisions use full
unrounded reports. Independently verify
all rows, peak and analytical bounds,
both possible endpoint decisions and the
control identities using 539's separate
arithmetic methods. Replay all by default
and give extra output on --details.
