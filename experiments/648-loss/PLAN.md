# 648 · Can a little friction erase the answer?

Test six actual echoes in
[641](../641-echoes/) against the
all-time proof in [645](../645-persistence/).
Then add linear damping to the
receiver alone. Leave the clocks,
sources, gain and decoder fixed.

## Equations

Take Ω=√2, T=π/Ω, δ=.01,
r=1/√32, g=r². For u in [0,1]
use P(u)=√(8/3) sin²(πu) and zero
outside. Put X=Y−s. The incident
waves fᵢ, endpoint displacements bᵢ
and outgoing waves vᵢ obey

    f₁(t)=√(δX) P(t/h)/2
    f₂(t)=√(δY) P((t−T)/h)/2 + r v₂(t−T)
    vᵢ=bᵢ−fᵢ,   bᵢ′=2fᵢ′−2C²bᵢ
    I=b₁²+b₂²
    C″=C(1−C²−2I)−γ C′.

Start C=1 at rest with all endpoint
displacements and outgoing histories
zero. Keep every delayed tail.
Use the compensated launch of 641.

## Observations

At (k+1)T+u h read

    E=C′²/2+(1−C²)²/4
    R=√(E/B),   B=2δ²h²
    heat=∫γ C′² dt/B
    work=∫−2C C′ I dt/B.

Both integrals start at zero time.
Check R²+heat=work. This is the
receiver energy balance. Report the
launch and reflected energy costs
separately. Return 0 below .5, +1
between .5 and 1, −1 above 1.
Use 9 on exact ties. Save both the
answer and the answer at R−.123,
without clipping. Also check margins
for additive error up to .01.

Predict the limiting score by the
ordinary damped impulse response.
Use w=√(2−γ²/4) and define

    G(t)=exp(−γt/2) (cos(wt)−γ sin(wt)/(2w), Ω sin(wt)/w).

The limiting score is the Euclidean
length of

    X G((k+1)T) + Y Σ[j=0..k−1] gʲ G((k−j)T)
        + u Y gᵏ G(0).

Only u=1/2 or 1 is used, so the
received fraction of ∫P² equals u.

## Tables

Write tests.csv with m=0 and
controls.csv with m=1,15,30.
Set γ=m/1000. Use every combination

    N=512,8192   with h=1/N
    Y=4,7,9,12
    s=−1,0,1
    k=1,2,3,4,5,6
    part=1,2    with u=part/2.

Sort in m,N,Y,s,k,part order.
Write 288 and 864 integer rows
respectively. Use these columns

    m N Y s k part limit score answer shifted heat work

Scale limit, score, heat, work by
10¹² and round to nearest. Use
unrounded R for both decisions.

## Predictions and failure criteria

* For m=0 expect all readings from
  completion of echo 1 onward to
  survive ±.01 error, and satisfy
  both bounds of 645. Its theorem
  does not cover halfway through
  echo 1. For Y=4, s=−1 at N=8192
  expect R−.123 correct after echo 1
  but incorrect after echo 2.
* For m=1 expect all nominal answers
  after echo 1 through echo 6 to
  remain correct. For m=15 expect
  at least one initially correct
  answer to fail later on the same
  trajectory. For m=30 expect some
  answers already wrong at the end
  of echo 1. Count these separately.
* Expect maximum |R−limit| below
  .002 for N=8192 across both tables.
  Seek a proof that at fixed h in
  the range of 645, R(t)→0 for
  **any** γ>0, even if early
  readings look stable.

Use two independent delay solvers
and readers at two resolutions each.
Require absolute refinement and
replay disagreements below 10⁻⁶
in R, 10⁻⁵ in normalized heat
and work and 10⁻¹⁰ in the limit.
Check normalized balance below
10⁻⁵ and matching decisions. Report
all failures or needed refinements.
