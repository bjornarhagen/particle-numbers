# 226 · Two frequencies can act as one

The original two harmonics lock together. In the ring wave of [156](../156-persist/) they give exactly the same leading peak cost as either one alone. The most effective pair among frequencies 0 through 64 is **6 and 11**. These two conclusions even use different scales.

Start from a flat field with imaginary velocity i[2 sin θ+sin(2θ)], θ=x/4. Add i b, where b is a smooth real velocity change with peak A. Allow its root mean square (RMS) to be at most ρ. Give all frequencies outside a chosen set a much smaller combined RMS allowance τ. Both allowances tend to zero with 0<τ≪ρ, meaning τ/ρ→0.

Ask how large a peak is needed for winding to fall below −2 before it finishes at −1. For example the sequence 0, −1, −2, −3, −2, −1 qualifies. Each number in this table bounds the **limit** of the least product in the middle column. All decimal endpoints are rounded out.

| Frequencies given the larger allowance | Product | Limiting cost |
|---|---|---:|
| 1, or 2, or both | τ A | .74965 to .75607 |
| 4 alone | τ A | 1.08352 to 1.08615 |
| 20 alone | τ A | .01525 to .02279 |
| 6 and 11 | ρ A | 2.64157 to 2.64635 |
| 3 and 5 | ρ A | 2.64972 to 2.65446 |
| 0 through 2, including a constant | ρ A | 49.269 to 54.021 |
| 0 through 64 | ρ A | 1.13697 to 1.13885 |
| All, [221](../221-adjoint/) | ρ A | 1.08654 to 1.08865 |

Divide each cost by its own allowance to compare required peaks. Even the small coefficient at 20 multiplies 1/τ, which eventually costs more than any fixed multiple of 1/ρ.

## Why the original pair is different

The proof tracks the field's zero as it moves. Two quantities matter there. B measures how much a small velocity change tilts the real part of the field at the zero. I measures its effect on the conversion between real and imaginary components along the two incoming paths. A deep excursion requires almost no tilt and a useful conversion response.

Slide the entire ring by a small distance. Both measurements stay the same, since the event slides with the wave. The derivative of the original velocity profile under this slide is (cos θ+cos(2θ))/2. This proves B₁+B₂=0 and I₁+I₂=0, where subscripts denote cosine responses. One combination of the two cosines therefore only slides the pattern. Canceling the tilt also cancels the first-order conversion. In the pilot a spurious second direction appeared to have a cost of about 2,488, then 9,950 when the resolution doubled. The exact identity explains the divergence.

This conclusion also holds for extremely small τ. Slide the changed wave until its first harmonic is a pure sine. The remaining sine changes preserve reflection with complex conjugation. The second cosine alone must now balance the small tilt from outside the two modes. Its amplitude must be O(τ) for the winding even to leave {0,−1}, regardless of peak. The [proof](PLAN.md#why-modes-1-and-2-act-as-one) uses the shifted wave as a new smooth background to avoid an error of order ρ² which could swamp τ.

## Why 20 stands out

All 65 individual cosine responses have nonzero B. At mode 20 the slope at the original position contributes .04104 to .04145. Motion of the event contributes −.03807 to −.03712. The net B lies between .00297 and .00433. This makes I₂₀/B₂₀ unusually large, between 41.28 and 63.65. A large correction with this cosine can balance a small tilt and still supply substantial conversion. The correction must fit inside the larger budget, so the threshold only applies for sufficiently small τ/ρ. Every other single cost in the test exceeds .1297. These comparisons leave open the cause of the cancellation within the dynamics and the behavior beyond mode 64.

## How the pair comparison could have failed

Of 2,080 pairs, 2,028 have a certified positive response after canceling the tilt. The remaining 52 include (1,2), which has exactly zero response. For the other 51 the bounds do not settle independence. Even if independent their cost exceeds 2.70, as does the cost for every pair except the two leaders whenever the full-scale formula applies.

The initial estimates for the two leaders overlap by about .00218. The planned second test uses the zero tilt itself to restrict the uncertainty in the event position. It separates the costs by over .00338. All scored [controls](controls.csv) pass. The initial overlap remains as the unscored negative gap. Enlarging the prefix through 2, 4, 8, 16, 32 and 64 gives strict improvements at each comparison, ending within 6% of the unrestricted optimum.

## Scope and checks

A cost strictly above the limit suffices for every fixed finite sequence of unit steps from 0 to −1 with distinct event times. The matching lower bound applies when winding must visit a value below −2. The constructions use very narrow pulses, possibly containing arbitrarily high frequencies. They give no minimum time gap, finite-error threshold or conclusion at equality. A positive residual allowance is essential here. For hard cutoffs see [195](../195-bands/).

After verifying [221](../221-adjoint/) and [225](../225-halforder/), run `python run.py 226` and `python -B experiments/226-restricted/check.py --details`. The [driver](restricted.py) and [checker](check.py) independently compute the [single and prefix bounds](bands.csv), [pair bounds](pairs.csv) and controls. Entries are rationals. A blank upper bound in the pair calculations means that division by a strictly positive lower response was unavailable. The limiting claims also use the [analytical argument](PLAN.md), including the local theory of [217](../217-variational/).
