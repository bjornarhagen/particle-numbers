# 584 · The receiver samples the middle of a short contact

**The energy ordering flipped once on
the sampled free flight. The momentum
coefficient flipped twice, at other
times.** A receiver coupled for a
short interval saw the energy reversal
about half a contact duration earlier.

## What changes during free flight

Use the [rounded common release](../574-coincidence/)
and [581's receiver](../581-output/).
After removing the first field, v and
its velocity evolve freely. Its energy,
momentum and charge stay constant.
Its intensity I=|v|² can still spread
or concentrate. The distinguishing
signal in [582](../582-quartic/) is

    X(T) = ∫ I² dx.

This quartic integral can also change,
with X′(T)=2∫I I_t dx. Our second
signal is K(T)=−∫I_t I_x dx / 3.
All gaps Δ compare matching signs
minus opposite signs. The launch,
release and contact schedule are
identical within each pair.

### Three changes in ordering

Start at the release q=14.373377415985,
then take every multiple of 1/128 from
14.375 through 22. Here are all [sampled
sign changes](tests.csv), with times
estimated by linear interpolation. The
brackets give consecutive clock ticks
n=128T. Their signs are numerical.

| Gap | n bracket | Estimated T | Direction |
| --- | --- | ---: | --- |
| ΔK | 1874–1875 | 14.645248 | + to − |
| ΔX | 1951–1952 | 15.242538 | + to − |
| ΔK | 1989–1990 | 15.541066 | − to + |

Near the estimated ΔX root, ΔK was
−2.747·10⁻⁶ and ΔX′ was −4.636·10⁻⁵.
Over the bracketing step X fell on
matching signs and rose on opposite
signs. The conserved carrier integrals
allow both changes. A tie in X need
not erase the motion encoded in K.
These sample counts cannot exclude
other zeros between observations.

## Why a finite contact shifts the clock

Start a blank receiver C at T with
zero velocity. Let s be the elapsed
time after coupling starts. Evaluate
I and its derivatives on the free
carrier at T. The interaction adds
2(1−C²)v to the carrier acceleration.
That term vanishes at s=0. Thus I,
I_t and I_tt at that instant are the
same as in free flight.

Differentiate the receiver equation
in [581](../581-output/). For smooth
solutions the squared field satisfies

    C² = 1 − 2I s² − (2/3) I_t s³
           + D s⁴ + O(s⁵)
    D = (I+4I²)/3 − (I_xx+I_tt)/6.

With J the evolving carrier intensity
during contact, integration by parts
on the ring gives

    dE_C/ds = −∫ J ∂s(C²) dx
    dP_C/ds = −∫ J_x (C²−1) dx.

Insert J=I+I_t s+I_tt s²/2+O(s³).
In the momentum rate, ∫I I_x vanishes.
The only term of D contributing to
∫I_x D is −I_tt/6. Also ∫I_t I_xt=0.
The rates become

    dE_C/ds = 4X s + 3X′ s² + O(s³)
    dP_C/ds = 4K s³ + (5/2)K′ s⁴ + O(s⁵).

Integrate to h, switch off coupling
and normalize. Taylor expansion in
the free clock now yields

    A = E_C/(2h²) = X(T+h/2) + O(h²)
    B = P_C/h⁴    = K(T+h/2) + O(h²).

The approximation is to a free
trajectory evaluated halfway through
contact. The actual carrier experiences
backreaction. For a transverse crossing
of a free gap at T*, the corresponding
receiver crossing should move to
T*−h/2+O(h²). This argument does not
give a numerical error bound or a
minimum slope for the observed case.

## Finite contact tests

At q and every multiple of 1/64 from
14.375 through 18, compare the two
receiver outputs on the [same fixed
schedule](controls.csv). The residual
is the interpolated ΔA crossing time
minus the midpoint prediction from
the free ΔX crossing.

| h | n bracket of ΔA | Estimated T | Residual |
| --- | --- | ---: | ---: |
| 1/16 | 1946–1948 | 15.211385 | +.000098 |
| 1/8 | 1942–1944 | 15.180340 | +.000302 |

Both shifts had the predicted sign.
Both residuals were below h/4, and
smaller than the sampling interval.
Their last digits depend on the
interpolation. The ΔB reversals also
moved earlier.

| h | n brackets of ΔB | Estimated T |
| --- | --- | --- |
| 1/16 | 1870–1872 and 1984–1986 | 14.614221 and 15.509888 |
| 1/8 | 1866–1868 and 1980–1982 | 14.583451 and 15.478842 |

### Checking the whole trace

For each duration there are 233
regular starts and two signs. Skip q
in this comparison because q+h/2
falls between samples. Compare A
against X and B against K at the
start and midpoint of each contact.
These are maximum absolute errors,
in units of 10⁻⁶, from the finer
finite-difference replay.

| h | Free comparison | A | B | ΔA | ΔB |
| --- | --- | ---: | ---: | ---: | ---: |
| 1/16 | Start | 1.5731 | .6603 | 1.7257 | 1.1467 |
| 1/16 | Midpoint | .1995 | .0283 | .0427 | .0116 |
| 1/8 | Start | 3.4575 | 1.2680 | 3.1377 | 2.2944 |
| 1/8 | Midpoint | .7959 | .1085 | .1704 | .0362 |

The midpoint reduced every reported
maximum. For A, halving h reduced
the remaining error about fourfold.
The normalization itself costs
precision. At h=1/16 a raw momentum
error grows by a factor of 65,536
when reported in B.

## The longer-contact rule needs a precise clock

Keep the [exploratory rule of 581](../581-output/)
fixed. In units of 10⁻⁶ the score
S=4E_C+19P_C indicates matching signs
at or above 1045. The extra starts
at h=2 are the noninteger quarter
times in (18,22). The duration
perturbations use just the four
half-integer starts there.

| Duration | Correct |
| --- | ---: |
| 127/64 | 7/8 |
| 2 | 24/24 |
| 129/64 | 4/8 |

The fixed-duration prediction held,
with smallest margin 4.677. Duration
errors of less than one percent can
make even the single score ambiguous.
For example, fix T=21.5.

| h | Matching S | Opposite S |
| --- | ---: | ---: |
| 127/64 | 1060.580 | 1047.298 |
| 2 | 1052.406 | 1037.465 |
| 129/64 | 1043.863 | 1027.253 |

If these inequalities hold in the
continuum, both scores pass through
1045 at different durations. Even a
nonlinear decoder of S alone would
then need more information. This
leaves open using E_C and P_C together
in a different way.

## Verification

The [Fourier simulation](delay.py)
and [independent replay](check.py)
used 581's solver families with steps
aligned to 1/128 after the fractional
release. We checked 978 free pairs
and 488 paired contact schedules.
Both resolutions of both methods
agreed on all sampled orderings
and score decisions. Refinement
changes stayed below 7.1·10⁻¹¹.
The finer replay agreed with the
stored trace to 4.3·10⁻¹³ and the
contact rows to 4.4·10⁻¹².

On the finer grids relative energy
errors stayed below 3.8·10⁻¹¹.
The two switch balances, including
the [external work](../581-output/#the-switch-can-do-work),
held within 2.8·10⁻¹³ in raw units.
The last observation precedes 25,
so the causal front remains inside
|x|=42. Edge deviations on those
grids were below 5.2·10⁻¹³.

    python run.py 584
    python -B experiments/584-delay/check.py --details
