# Two real readings from a smooth cloud

Experimental · [Earlier Fourier test](SHEAR_READERS.md) · [Smooth preparation](smooth_phase.py) · [Independent controls](phase_uniform.py) · [Direct use](PAIR_CONTACT.md)

**A smooth cloud can report a hidden second input even when its ordinary product is zero.** It needs a calibrated frequency, two real averages and an upper bound on drift. The original horizontal positions need no grid.

## The model

A positive unit cloud starts with centered horizontal coordinate X. Let X be independent of the pair (S,Y), with |S|≤R and finite mean absolute Y. The two can be correlated. After drift and shear the coordinates are

    u=X+S,     v=Y+bu.

When mean Y is zero the vertical mean gives the ordinary product b times mean S. The extra readings below also work with arbitrary vertical bias. We assume finite mean absolute X.

Choose k>0 with mean exp(ikX)=0 and c=mean X exp(ikX) nonzero. The latter is a simple-zero condition. Set f(u)=cos(ku−arg c). Then

    D=mean u f(u)=|c| mean cos(kS),
    N=mean v f(u)=bD.

Condition on S,Y. The terms proportional to S or Y alone vanish by cancellation in X. Choosing the phase rotates the remaining complex moment onto the positive real axis. When kR<π/2, D≥|c| cos(kR)>0. Thus N/D gives b. The phase maximizes the minimum response over the symmetric shift interval. Indeed the smaller of the two endpoint responses is bounded by their average, at most |c| cos(kR) for any phase. At R=π/(2k) one can make both readings zero for every b, even with centered shifts by taking the two endpoints equally. This limit applies to this reader.

If each reported mean has error at most η below the guaranteed minimum d, the quotient error is at most (1+|b|)η/(d−η). An exact ratio is of little use at a vanishing denominator. A mistuned frequency adds a term from the correlation of Y with S. A separate uniform control shifts frequency by 1% and turns a balanced zero into about −0.452.

## Remove the discrete positions

Let U be uniform on [−1,1] and let W have density proportional to (1+0.6w) exp(−1/(1−w²)) on that interval, zero outside. Use independent U,W and take X=0.8U+0.2(W−mean W). This is a smooth compact density, supported on an interval of length two. The convolution removes the jumps of the uniform law. Its Fourier transform contains the factor sin(0.8k)/(0.8k). At k=π/0.8 that factor has a simple zero. The remaining factor is nonzero because before centering the angles 0.2kW lie within ±π/4. The bound is R<0.4.

Numerical quadrature gives |c| about 0.24313. At drift 0.39 the denominator is only about 0.00955. Twenty correlated examples pass. The zero at 0.4 is exact by the formula, not by rounding. π enters through a chosen uniform interval. The shape is continuous but deliberately prepared with a cancellation. Smoothing an arbitrary profile need not give one.
