# Gaussian stock separates a fixed reading from the whole cloud

Experimental · [Compact comparison](UNIFORM_WINDOW.md) · [Population calculation](gaussian_stock.py) · [Gaussian integration](gaussian_integrals.py)

**There is no exact continuous one-average reader of polynomial growth for this stock. Yet the entire distribution determines the hidden input, even with arbitrarily large vertical errors.** These two statements use the same model.

Let X be a standard normal independent of the pair (S,Y), with |S|≤R for 0<R<∞. Observe u=X+S and v=Y+bu. All choices of the joint disturbance are allowed, including a constant height bias. When the expectations exist and Y is centered, the ordinary mean of v is b times the mean shift.

## Why one direct measurement fails

Suppose a continuous function F of polynomial growth satisfies E F(u,v)=b for all preparations. Fix S=s and Y=y deterministically. With G(x)=F(x,y+bx)−b this says that the integral of G(x) exp(−x²/2) exp(sx) vanishes throughout [−R,R]. It is entire in s by Gaussian domination on compact sets. Thus it vanishes also on the imaginary axis. Uniqueness of the Fourier transform and continuity give G=0 everywhere. At x=0 that requires F(0,y)=b for every b. Two distinct slopes already contradict this.

For instance a sine ratio calibrated on a different stock can report 0.362 at true zero, with unit frequency, S=±0.4 and Y=sign(S) equally likely. Increasing frequency can make the ratio worse. This failure says nothing about nonlinear processing of many observations.

## Why the distribution still identifies the slope

With |Y|≤M, the elementary bound |v/u−b|≤M/|u| already proves it since |u| is unbounded. Even this height cap is unnecessary for exact identification.

For real t and complex z put H(z)=E exp(izS+it(Y+bS)). The joint Fourier transform at (x,t) for real x equals

    exp(−(x+tb)²/2) H(x).

For small fixed t≠0 we have H(0)≠0. A competing slope a gives the same expression with another H. Equality forces exponential decay of H on one real half-line if a≠b, since the other H has modulus at most one there.

That is impossible. The function J(z)=exp(iRz)H(z) is bounded by one in the upper half-plane. Pick h>0 so J(ih)≠0 and apply [Jensen's formula](https://www.math.ucsd.edu/~jmckerna/Teaching/14-15/Winter/220B/l_5.pdf#page=1) to J(ih(1+w)/(1−w)) on disks of radii tending to one. The circular means of the nonnegative negative log modulus are bounded by −log|J(ih)|. Fatou's inequality gives a finite boundary integral. Substituting the boundary coordinate x=−h cot(arg(w)/2) gives

    ∫ −log|H(x)| h dx / [π(h²+x²)] < ∞.

Exponential decay on either ray makes that integral infinite. This proves uniqueness, with no quantitative stability assertion. Without the shift cap and with unbounded height, take X and S independent standard normals, b=±1 and Y=−2bS. The two measured coordinates are independent normals of variance two for either sign. The audit checks the covariance matrices.
