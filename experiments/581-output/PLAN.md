# 581 · Can hidden carrier data become conserved receiver data?

In [576](../576-receiver/) the receiver
distinguished the two products at one
site and time, although the carrier's
E,P,Q nearly agreed. Can we leave a
more lasting record in the receiver's
own energy or momentum?

## Same schedule on both signs

Read the same last row of 574 as 576.
Use σ=+1 and both ρ, zero shift,
b=11/96 and second amplitude .66.
Reversing both signs adds conjugate
copies. Release the carrier at the
fixed q and remove u and u_t. Start
a fresh real C=1, C_t=0 at time T,
with no intervening decoding.

Use all combinations of

    T = 18, 19, 20, 21, 22
    h = 1/16, 1/8, 1/4, 1/2, 1, 2, 3, 4.

Couple C and v at g=2 for duration h,
then set g=0, keeping both fields in
independent free evolution for three
more units. No sign-dependent choices
or switches. In a control block the
second interaction entirely. Measure
the nominal outputs at T+h, then check
them again at offsets 1,2,3.

## Observables

Use E_v and P_v of 566. For real C,

    E_C = ∫ [(C_t²+C_x²)/2+(1−C²)²/4] dx
    P_C = −∫ C_t C_x dx.

Charge is zero. Never normalize by
charge. Let E_in,P_in describe the
carrier before the second contact.
Check at the end of that contact

    W = ∫ (1−C²)|v|² dx
    E_C+E_v = E_in+W
    P_C+P_v = P_in.

W is external work when turning off
the uniform coupling. Turning it on
against the vacuum costs zero. Also
check work at first release and the
energy removed with u. Distinguish
the contributions of W and the carrier
left over. Check the free invariants
of both branches independently.

## Predictions

1. At T=20,h=2 predict sign gaps above
   10⁻⁸ separately in E_C and P_C while
   incoming energy and momentum gaps
   are below 10⁻⁸ on the refined grids.
   The blocked control should leave C
   with zero energy and momentum.
2. Calibrate on those two trials only.
   For E_C and P_C separately answer
   with the nearer nominal value, ties
   to +1. Test the eight other trials
   with h=2 and the remaining 70 with
   other h. Seek a threshold failure
   and a reversal of ordering. Check
   whether any reading changes sign
   during the free evolution relative
   to its classification at separation.
3. At contact let I=|v|² and I_t be
   its derivative. The initial force
   on C is −2I. A short-duration
   expansion predicts

       E_C/h² → M = 2∫ I² dx,
       P_C/h⁴ → K = −∫ I_t I_x dx / 3.

   The cubic momentum term integrates
   to zero by periodicity. Test that
   each nonzero leading coefficient
   predicts its corresponding reading
   to within 20% at h=1/16. Report
   deviations and compare to h=1/8,1/4.

## Tables and verification

Both files have 80 rows ordered by

    rho,T,ticks

with ticks=16h. In tests.csv append

    energy,momentum,M,K,answerE,answerP

for the receiver, the leading coefficients
and two calibrated answers. In controls.csv
append

    incomingE,incomingP,work,leftE,leftP,
    balanceE,balanceP,driftC,driftV,blocked

for the two incoming integrals, W, the
two remaining carrier integrals, signed
balance residuals (outputs minus expected),
the maximum absolute change over energy
and momentum for each field after release,
and the larger absolute blocked reading.
Round real values to nearest units of
10⁻¹³. Classify from unrounded values.

Use 576's NumPy solver families at
two resolutions each. Verify agreement
within 10⁻⁸ absolute on the stored
observables and identical decisions.
Require free drifts and both balances
below 10⁻⁸, blocked readings below 10⁻¹⁰,
first-stage energy errors below 10⁻⁵
relative to launch, and edge deviations
below 10⁻⁷ at |x|≥40. Retain misses.
