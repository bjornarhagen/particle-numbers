# 225 · How much does the half-order regularity cost?

[217](../217-variational/) expresses the limiting peak cost of a deep negative winding excursion as Cσ=K/Sσ. The constant K=|4k−2Ps|/d belongs to the unchanged solution. The response Sσ is the largest possible I on the unit ball of order σ, under B=0. These are the two linear functionals of [221](../221-adjoint/PLAN.md). We will test the critical order σ=1/2 with **all** input frequencies, and prove strict growth from 0 to 1/2.

The [221 pilot](../221-adjoint/PLAN.md#predictions-and-calibration) suggested cost 1.69 after truncation at 64. It selected the forecasts only. Require the verified 221 trace, residuals, angle and norm bounds, and prior hypotheses of 217. The following tests concern the **limiting** costs of [217](../217-variational/). They specify no pulse resolution at finite tolerance.

* Predict **1.54 < C₁/₂ < 1.84**, **C₁/₂ > 1.30 C₀**. Require the order-64 enclosure by itself to pass for both. Report any wider certified interval in case of a miss.
* Use Kₘ=4,8,16,32,64 as cutoffs. Predict the final cost interval narrower than at 4 and an improvement in its lower endpoint when subtracting the resolved unweighted power from a bound for the whole tail. Keep each earlier result. An unusable positive denominator counts as unresolved.
* Require overlaps with 199 on directions 1 and cos x. Predict a reversed sign control fails on both directions for each functional. Compare the cost ratio with the separate Poincaré estimate below. No forecast about how close this estimate comes.

## Strict growth, independently of truncation

For any 0≤σ<τ≤1/2 and p in the null space of B, the squared norm in the Fourier convention of [198](../198-regular/) satisfies

    ‖p‖²_τ ≥ ‖p‖²_σ + [(17/16)^(τ−σ)−1] (‖p‖²_σ−|mean p|²).

At order σ the norm of the constant one equals one. Its orthogonal projection onto the null space has squared norm 1−|B(1)|²/‖B‖²_{σ,*}, with * denoting the dual norm. Bound the mean by Cauchy–Schwarz with that projection. Since ‖B‖_{σ,*}≤‖B‖_{0,*},

    Cτ/Cσ ≥ √(1+[(17/16)^(τ−σ)−1] |B(1)|²/‖B‖²_{0,*}) > 1.

Here B(1)≠0 and 0<Sτ≤Sσ<∞ by the earlier tests and 217. For the two endpoints compute a lower bound using B(1) from 199 and the 221 nominal RMS norm of B plus its full error.

## Project the adjoint trace onto cosines

Use B,I for the true functionals and B̂,Î for their 221 approximations. Set H=I+4B and Ĥ=Î+4B̂. Use the certified errors ε_B and ε_H* from 221, denoted by b and h below. RMS dual errors bound errors in the half-order dual norm too. The true responses vanish on odd inputs. Restrict the optimization to even inputs while allowing the nominal traces to have sine components.

For F=B,I, use the corresponding second component trace r_F(x₀) on the diagonal of the characteristic triangle in 221,

    r_B = r_Y−κr_X,         r_I = r_U−νr_X.

Here κ,ν are exactly the chosen midpoints. For the basis pₙ(x)=cos(nx/4), n=0,…,64, the nominal functional is

    F̂(pₙ) = (λ/2)∫_{−D}ᴰ r_F(x₀) cos(nλ x₀/4) dx₀.

Its coefficients are the ordinary normalized Fourier coefficients of the even part of the representing vector. Multiplicity mₙ is one at zero, two elsewhere. The **full** squared nominal RMS dual norm, before discarding odd components, is 2πλ∫r_F² dx₀. The same identity holds for every linear combination of traces.

Write each polynomial piece as r_F=Σⱼ rⱼ zʲ, x₀=l+wz, 0≤z≤1. Verify a partition of [−D,D] with 0<w≤1/8 and |l|≤5. Work at λ=1 for the centers. For each left endpoint approximate exp(i l/4) by its degree-32 power series, rounding coordinates down at spacing 2⁻¹¹². The Taylor error is at most (5/4)³³/33!, so the initial error including both roundings is below 2⁻¹¹⁰. Start at one and raise to powers 1 through 64 by successive multiplication with the same rounding. Errors stay below 2⁻¹⁰⁰ by eₙ₊₁≤(1+2⁻¹¹⁰)eₙ+2⁻¹¹⁰+2⁻¹¹¹.

On the rest of the piece multiply by the degree-36 exponential series at i n w z/4. The real argument before multiplication by i has magnitude at most two, so the Taylor remainder is ≤2³⁷/37!. The entire phasor error is below 2⁻⁹⁶. Integrate the real part of the product exactly. Sum and divide by two, rounding the resulting center down to a multiple of 2⁻⁷².

With |λ−1|≤3·10⁻¹¹, a valid error for this coefficient of the nominal functional is

    eₙ = 2⁻⁷² + [2⁻⁹⁶+3·10⁻¹¹(1+5n/4)] (Σ_pieces w Σⱼ |rⱼ|/(j+1))/2.

Indeed write λ cos(nλx₀/4)−cos(nx₀/4) as a prefactor change evaluated at the true argument plus a change in cosine. Round eₙ up at spacing 2⁻⁷². Record these centers Bₙ,Iₙ and allowances e_Bₙ,e_Iₙ as `n,B,I,eB,eI` in `modes.csv`. These allowances **exclude** functional errors from 221. Add those separately, once per norm estimate or when checking a single mode against 199.

## Keep every frequency in the bounds

In this section ‖·‖ denotes the order-half dual norm on even inputs. Its square uses weights wₙ=(1+n²/16)⁻¹ᐟ². Use lower weights uₙ rounded down to 2⁻⁹⁶ and upper weights vₙ=uₙ+2⁻⁹⁶. Write

    [x,y]=Σ_{n≤Kₘ} mₙ uₙ xₙ yₙ,
    xₙ=Iₙ+4Bₙ,    yₙ=Bₙ,   eₓ=e_I+4e_B,    e_y=e_B,
    β=−[x,y]/[y,y],     L²=[x,x]−[x,y]²/[y,y].

For a truncated series z with error entries e, define

    low(z,e,a)=√(Σ mₙ aₙ max(0,|zₙ|−eₙ)²),
    high(z,e,a)=√(Σ mₙ aₙ (|zₙ|+eₙ)²),
    error(e)=√(Σ mₙ eₙ²).

All sums here stop at the same cutoff. Let R(f) be an upper bound on the full nominal RMS norm for trace f from 2πλ∫ f², using π<3.14160 and λ≤1+3·10⁻¹¹ as in 221. Use these traces with exact polynomial inner products.

The true minimizer of ‖H+γB‖ has |γ|≤‖H‖/‖B‖. Hence with f=r_I+4r_B take

    M = (R(f)+h)/(low(y,e_y,u)−b).

We require positive denominator. Discarding all high modes and comparing the low modes of the true minimizing combination against its nominal centers gives

    S₁/₂ ≥ L − error(eₓ) − h − M [error(e_y)+b].

Indeed L is the minimum for the centers under the lower weights. The triangle inequality pays for the shifts in those centers and for both true functional errors.

For the other direction evaluate at the single rational candidate β. Let z=x+βy and e=eₓ+|β|e_y. With r=f+β r_B put

    tail = R(r)² − low(z,e,1)²,
    S₁/₂ ≤ √[ high(z,e,v)² + v_{Kₘ+1} tail ] + h + |β| b.

Require tail≥0. Parseval allows subtraction of the known cosine power even if the nominal vector has an odd part. All unresolved high modes carry weights at most v_{Kₘ+1}. Compare with the weaker bound replacing tail by R(r)². Use exact fractions with square roots outward to 96 binary fractional places. In subtracting use lower bounds. Convert the resulting S interval to C via 221's k,P,s,d. Include `bounds.csv` for the norms and costs and `controls.csv` for forecasts and comparisons. Use independent exact implementations. A failure of trace provenance, support, the Fourier error budget, required overlaps or any checker's replay withdraws the affected certificate. Failed numerical forecasts by themselves stay as misses.
