# 198 · The threshold is half a derivative

**Above Sobolev order 1/2, sufficiently small changes preserve exactly one simple zero. At order 1/2 and below, arbitrarily small changes can produce any finite winding walk from 0 to −1 in steps of ±1.** All these examples start at the same constant field and end with permanent winding −1.

This is a result for the continuum launch of [156](../156-persist/). Only the initial velocity changes. To measure the change, resolve it into spatial frequencies k/4. Weight each squared Fourier amplitude by (1+(k/4)²)^σ before summing and taking the square root. The exponent σ is the Sobolev order. Order zero gives the ordinary RMS.

At order 1/2 the arbitrary walk can even respect the maximum change A★ from [196](../196-cap/), about .406175. Complex velocity changes allow us to choose a sequence of distinct event times. Purely imaginary odd changes suffice to prescribe the number of zeros, counting simultaneous points separately. A fixed lower cap A<A★ prevents all extra zeros as soon as RMS is sufficiently small. The examples at negative orders also have small RMS by construction.

## Why one half matters

At any order above one half, Cauchy–Schwarz bounds the sum of the absolute Fourier amplitudes, hence also the peak change, by a constant times the norm. The constant is finite because the inverse frequency weights have a finite sum. This gives both hypotheses of the stability result in 196.

At order one half the corresponding sum diverges. That alone would leave stability open. We therefore construct pulses that change the event count while keeping the norm small. There is a trap here. Compressing a fixed velocity profile into a short interval drives its RMS to zero but can leave a positive lower bound on its half-order norm.

The [fixed-profile test](controls.csv) uses two copies of the derivative of z(1−z²)² on [−1,1], zero elsewhere. Changing the width from 1/2 to 2⁻³² reduces the squared RMS by a factor 2³¹. A Fourier estimate keeps the squared half-order norm above .20 for **every** width with disjoint supports. This example checks the norm argument alone.

## Change the shape before shrinking the width

Imagine the velocity along the ring as the boundary of a function on a half-cylinder. Its squared half-order norm is bounded by its own squared RMS plus the gradient energy of the extension divided by the circumference. In two dimensions shrinking a fixed extension preserves that gradient energy. Instead, let the pulse taper slowly with **log distance** from its center. Increasing the extent of that taper reduces the energy.

For the leading pair of velocity pulses in [the construction](PLAN.md#a-slowly-changing-cutoff), a taper of logarithmic length 2K gives an upper bound on the gradient contribution of

    A★² (6/5 + 12/K²)/(4K).

Choose K large. A much smaller addition shapes the remaining spatial slope to give a prescribed odd number of simple zeros. Choose its amplitude positive but small enough. Only then shrink the widths to keep all pulse supports separate and RMS small. A real component with vanishing norm arranges the event times as in [194](../194-order/). At the precise cap, first use the separate wider perturbation of 196 to lower the local threshold, at arbitrarily small cost in the same norm.

This construction concerns the existence of a smooth launch for each walk and tolerance. It gives no lower bound on how long an intermediate winding lasts or whether any given grid can resolve the events.

## Exact checks

* In the [supremum comparison](cap.csv), an input norm of 1/128 forced peak change below .4 for σ=1/2+2⁻ʲ through j=7. The sufficient bound failed at j=8. This tests just the peak estimate.
* In [the cutoff test](costs.csv), for the leading term alone and a conservative amplitude .407, K=4ʲ met the target seminorm 2⁻ʲ/4 at every tested j≥2. It failed at j=1. Halving K failed every eligible comparison.
* The independent [width comparison](controls.csv) obtained the two moments 256/3465 and 256/315, with ratio 11, verifying the positive lower bound.

Run `python run.py 198` and `python -B experiments/198-regular/check.py --details`. The analytical result requires the proofs and underlying checks of [183](../183-slips/), [192](../192-ripples/), 194 and 196. In particular the equality case uses the incoming integral of 196.
