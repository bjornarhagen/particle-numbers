# 555 · Can a moving launch improve the precision cost?

[549](../549-mixing/) implements ternary
convolution with measurement allowance
proportional to L⁻⁶. Test whether that
cost is tied to its short delay. Keep the
same [wave equation](../540-tail/PLAN.md),
arrays, coefficient amplitudes, reference,
M=32L samples and target frequencies.
Change the initial velocity, the observation
time and the fixed calibration.

## Rule

Write eₙ=exp(inθ), R=5/2, x=Rθ,
ωₙ=n/R and f as in 549. Set

    u(0)=f,       uₜ(0)=−fₓ−(f−1)/4.

The reference alone is static. All the
other modes initially travel the same way
in U=exp(t/4)u. For a nominal delay h and
target n=10L+r define the complex factor

    Jₙ(h)=2 exp(−h/4) ∫₀ʰ sin(ωₙ(h−s))/ωₙ
                    · exp(−s/4−iωₙs) ds.

Take one complex field measurement yⱼ at
nominal angle θⱼ=2πj/M as in 549. Return
the nearest integer to

    Dᵣ = −L² Re[meanⱼ yⱼ exp(−inθⱼ) / Jₙ(h)].

Predict |Dᵣ−Cᵣ|<.45 for the same integer
convolution C and **every L≥2**, at either
of the following delays.

    h₁ = 1/(24√L)
    h₂ = 1/(4096 (1+H)),     H = Σ 1/j for j=1,…,L−1.

Write a=min(h,5/(24L)), G=ha/L². Allow
all these errors together.

* Combined sum of absolute Fourier
  coefficients of the two launch errors
  at most G/32.
* Common reading time t with |t−h|≤a/(128L).
* Arbitrary angle errors ≤G/(1024L).
* Arbitrary complex errors ≤G/16 per site.

Predict nearest rounding is still correct
with an extra relative complex error
≤1/(64L) in Jₙ. Account separately for
velocity range, timing, placement, raw
rounding and numerical work. Do not infer
a lower bound from sufficient budgets.

## Route to a proof

Compare U with a static physical reference
plus free translation of the two bands,

    V(t)=exp(t/4)+Σₙ≠₀ fₙ exp(−iωₙt) eₙ.

The phase in every contributing triple
should then depend only on its output
frequency. Seek |Jₙ(h)|≥.70ha, including
when ωₙh≫1. Use the integral equation
in 549 and sum absolute Fourier coefficients
within each residue modulo M. For the
source difference at the target residue
seek bounds 260t²/L and 1110(1+H)t/L².
Try the first for h₁ and the second for h₂,
splitting low modes at L and using the
sine propagator bound R/|n|. For L≥2²⁴
predict h₂≥h₁ and an allowance of order
1/(L³ log L). This large-size branch is
an analytical target only.

## Trials

Use L=2,8,32,128 and h=h₁. For each
length take [549's four input pairs](../549-mixing/PLAN.md#trials)
then each σ=0,−1,+1. As in 549 add
σ G e₁₀L/32 to the starting position but
leave the velocity as prescribed on the
original f. Use t=h+σa/(128L), shift all
sites by σG/(1024L), add measurement error
σ G exp(i 10L θⱼ)/16. Keep nominal h in
the reader. Check also multiplying Jₙ by
1±1/(64L). Predict every output correct.

In tests.csv give 48 rows ordered L,pair,
sign, innermost sign in the order above.

    L,pair,sign,frac,old_frac,first,middle,last,miss,error,cal

Give the smallest fractional bit counts
assuring nearest rounding in both real
components fits the entire measurement
allowance, for this rule and for 549.
Use r=0,L−1,2L−2 for decoded outputs.
Count all integer misses and give the
largest absolute error before decoding,
then the largest with either gain change.
Round both errors to nearest thousandth
in integer units. Use ties up throughout.

## Disentangle the changes

With no imposed errors except as shown,
use four input families. Full uses both
arrays of ones. Half uses ones in the
first half of a and the last half of b
with zeros elsewhere. Swap exchanges
those arrays. Pulse is pair 0 of 549.
Old velocity is −5f/4, old delay is
1/(128L²), old reader divides by h²
instead of Jₙ(h), using the actual delay.

| Code | Data | Velocity | Delay | Reader |
| ---: | --- | --- | --- | --- |
| 0 | Full | Old | Old | Old |
| 1 | Full | Old | h₁ | Old |
| 2 | Full | Old | h₁ | New |
| 3 | Full | New | h₁ | Old |
| 4 | Full | New | h₁ | New |
| 5 | Half | Old | h₁ | Old |
| 6 | Swap | Old | h₁ | Old |
| 7 | Half | New | h₁ | New |
| 8 | Swap | New | h₁ | New |
| 9 | Full | New | h₁ | Multiply J by 1.01 |
| 10 | Pulse | New | h₁ | New, 24 fractional bits at sites |
| 11 | Pulse | New | h₁ | New, sufficient bits at sites |

Predict 0,4,7,8,11 work throughout.
Predict 1,2,3,9,10 each have an error at
L=128. In 5 and 6 the integer convolution
is identical. At L=128 predict the middle
coefficients differ enough that **no
common real multiplier** on the old
middle score can round both to L/2.
Check the two possible multiplier intervals.
This would challenge a one-mode rescaling
for this launch. It would leave other
readers open.

Give 48 rows in controls.csv ordered L,
code, with middle the *unrounded* middle
score displayed in integer thousandths,
and first the decoded integer.

    L,code,first,middle,miss

## Independent verification

Use NumPy. In the driver try Fourier
collocation on 64L sites and RK4 on
the forced residual after subtracting
the free motion of U. Refine 32 steps
to 64. Use a closed form for J. In the
checker expand the original equation
in powers of normalized time, refining
degrees 32 to 40 on a 128L grid. Sum a
separate series for J. Verify all outputs
against integer convolution. Use alias
sums for the projections except where
the raw samples must be rounded first.
Target refinement changes below .0001
in all smooth scores, agreement on
decoded integers after raw rounding and
agreement within one displayed unit in
smooth numeric columns. Check every row
by default and support --details. Keep
missed forecasts and flag unresolved
comparisons. Numerical checks are distinct
from the desired continuum proof.
