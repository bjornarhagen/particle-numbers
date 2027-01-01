# A small blur changes which readers are possible

Experimental · [Uniform reading](UNIFORM_WINDOW.md) · [Gaussian comparison](GAUSSIAN_STOCK.md) · [Exact responses](blur_stock.py) · [Independent integration](blur_integrals.py)

**Any positive Gaussian blur before the shear rules out one exact continuous direct reading of polynomial growth, even on the flat stock. The two-channel sine measurement still works.** We allow any vertical bias and a positive range of shifts. Both the location and the independence of the blur matter.

## Preserve the extra view

Take X uniform on [−1,1] independent of (S,Y,G). Set u=X+S+G. Measure v=Y+bu if the displacement G happens before the shear, or v=Y+b(X+S) if after. Assume finite first absolute moments. With f(u)=sin(πu) the same cancellation in X gives, in both cases,

    D=E u f(u)=E cos(π(S+G))/π,     E v f(u)=bD.

An independent normal G of standard deviation σ multiplies the original response by exp(−π²σ²/2). For |S|≤R<1/2 the denominator stays positive, though at R=0.2, σ=1 its guaranteed size is only 0.001852. In contrast, if G depends on X, even knowing its distribution does not suffice. With S=Y=0, b=1 and displacement after the shear, the choices G=−X/2 and G=X/2 have identical marginal laws. The readings give 2 and 2/3 respectively.

## Lose one direct average

Now G is independent normal with σ>0, before the shear. Suppose E F(u,Y+bu)=b for all slopes, shifts |S|≤R with R>0 and vertical laws. Assume F continuous of polynomial growth. Test deterministic S=s and an independent standard Gaussian Y with adjustable mean. At zero mean and b=0 differentiate in mean and slope. These derivatives can act on the Gaussian density by polynomial domination. For f(u)=E over standard normal Y of Y F(u,Y) we obtain

    E f(u)=0,       E u f(u)=1.

Put h(t)=E f(t+G), entire by Gaussian smoothing. The second smoothed function is t h(t)+σ²h′(t) by differentiating the Gaussian. Integrating each over [s−1,s+1] gives zero and two respectively, initially for |s|≤R and hence for every real s by analyticity. Differentiating the first relation gives h(s+1)=h(s−1). Thus the h′ term integrates to zero. Differentiating the second relation now gives 2h(s+1)=0, which contradicts the second integral.

At zero blur the old linear window is exact. At σ=0.25 a reader designed for R=0.2 gives about 0.917 at unit input and no realized drift. The discontinuity concerns **exact existence**. Small perturbations can still cause small errors for a fixed smooth reader.
