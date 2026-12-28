# Which windings can follow zero on a free ring?

**Particle Numbers · Study 677 · Review note**

[Study](../README.md) · [Lean proof and its limits](README.md) · [Related work](../../../SOURCES.md#study-677)

The qualitative statement below has a Lean proof. The explicit parameter choices and the nonlinear estimate are separate written arguments.

Walk once around a ring and trace the tip of a complex wave in the plane. Its **winding** is the number of turns around the origin, counted positively counterclockwise. A curve through the origin has no reading. A reading of zero means no net turns.

Fix the frequency limit and the waiting time **before** choosing the wave. Except at integer multiples of half a period, waves that all start with winding zero can give every final winding the frequency limit permits. Each answer may require a different wave.

## Statement

Let $K$ be a nonnegative integer, $t\in\mathbb R$, $z=e^{ix}$, and

$$
f(x)=\sum_{j=-K}^{K}c_jz^j,\qquad
U_t f(x)=\sum_{j=-K}^{K}c_j e^{-ij^2t}z^j,\qquad c_j\in\mathbb C.
$$

The time units give a full period of $2\pi$. Write $W$ for winding about zero as $x$ increases from $0$ to $2\pi$. Require that both $f$ and $U_t f$ avoid zero everywhere. Intermediate zeros are allowed. Then

$$
\{W(U_t f): W(f)=0\} =
\begin{cases}
\{0\} & t\in\pi\mathbb Z,\\
\{-K,-K+1,\ldots,K\} & t\notin\pi\mathbb Z .
\end{cases}
$$

## Proof

**Bound.** Multiply the final wave by $z^K$. The resulting polynomial has degree at most $2K$. Each factor $z-r$ contributes one turn if $|r|<1$ and none if $|r|>1$. A boundary root is excluded. Counting multiplicities and subtracting the $K$ added turns proves the bound.

**Returns.** If $t=m\pi$ with $m$ an integer, $j^2-j$ is even, so $e^{-ij^2m\pi}=e^{-ijm\pi}$. Hence $U_t f(x)=f(x-m\pi)$. For even $m$ the wave returns exactly. For odd $m$ we start the same trip half a lap away. We still traverse the entire curve in the same direction, so the winding is unchanged.

**Attainment.** Fix $t\notin\pi\mathbb Z$. The constant 1 gives zero. For a target $\sigma k$ with $\sigma=\pm1$ and $1\le k\le K$, set $\alpha=k^2t$. Use $b=0$ if $\sin\alpha\ne0$ and $b=1/4$ otherwise. Consider the even curve

$$
V(x)=\tfrac12+e^{i\alpha}\cos(kx)+b\,e^{it}\cos x.
$$

When $b=0$, its line misses zero by $|\sin\alpha|/2$. In the other case $k\ge2$. The imaginary part can vanish only when $\cos x=0$, since $\sin t\ne0$. At such a point $\cos(kx)$ is $0$ or $\pm1$, so $V$ is a nonzero half-integer. The extra frequency fits inside the band.

Thus $V$ has a positive minimum radius $d$. It winds zero times because it retraces its path. Choose $0<\eta<\min(d,1)$ and launch

$$
f(x)=V(x)+i\sigma\eta\, e^{i\alpha}\sin(kx).
$$

The added term costs at most $\eta$ in radius, even when turned on gradually. Hence $W(f)=0$. Both signs of a frequency acquire the same phase. At the prescribed time this gives

$$
U_t f(x)=\tfrac12+\cos(kx)+b\cos x+i\sigma\eta\sin(kx).
$$

Stretch the imaginary coordinate by $1/\eta$. This preserves winding. The stretched curve is $e^{i\sigma kx}$ plus a horizontal displacement of magnitude at most $3/4$. Shrink that displacement to zero. The curve stays at least $1/4$ from the origin, proving $W(U_t f)=\sigma k$. The original final radius is at least $\eta/4$. This proves the full range, including $K=0$.

## An explicit choice near a return

For a quantitative version replace the preceding choices of **both** $\eta$ and $b$. Put $a=|\sin t|$, $h=|\sin(k^2t)|$, $\eta=a/(400k)$. Use $b=1/4$ when $h<4\eta$ and zero otherwise. The launch radius is at least $\eta$.

Indeed, when $h\ge4\eta$ the line distance is at least $2\eta$.

Now suppose $h<4\eta$. Then $k\ge2$ since $k=1$ would give $h=a=400\eta$. Wherever $|\cos x|\ge1/(5k)$ the imaginary part of $V$ has magnitude at least $a/(20k)-h>16\eta$. Else $x$ is within $\pi/(10k)$ of an odd multiple $x_0$ of $\pi/2$, by $\sin u\ge2u/\pi$ for $0\le u\le\pi/2$. Then $\cos(kx)$ differs from the integer $\cos(kx_0)$ by less than $\pi/10$. Since $1-|\cos\alpha|\le h^2$, the real part of $V$ lies within $\pi/10+h^2+1/(20k)<0.34$ of a half-integer. In either region $|V|\ge2\eta$ before adding the sine.

**Example to check by hand.** At $K=2$, $t=\pi/2$, target $+2$, use $\eta=1/800$. The launch and readout are

$$
\begin{aligned}
f &= \tfrac12+\cos(2x)+i\big(\tfrac14\cos x+\tfrac1{800}\sin(2x)\big),\\
U_t f &= \tfrac12+\cos(2x)+\tfrac14\cos x+\tfrac{i}{800}\sin(2x).
\end{aligned}
$$

The first harmonic acquires $-i$ and the second returns exactly. During removal of the small sine at launch the imaginary part is $\cos x$ times a strictly positive factor. At $\cos x=0$ the real part is $-1/2$. The resulting even curve has winding zero. At readout the stretch above gives two turns. Omitting the first harmonic would make the launch itself wind twice.

## Scope and related results

The construction assumes control of complex coefficients. It encodes the target at preparation. The minimum distance to zero can shrink near a return. Forbidding all intermediate zeros would force constant winding.

**Study 674.** When multiplying two waves before waiting, the shortcut applies when **the product** $H=AB$ has at most two occupied frequencies. For frequencies $p,q$ one has $U_t H(x)=e^{ipqt}H(x-(p+q)t)$ by substitution, so the input windings add. Two frequencies in each input do not suffice. For example, $A=B=1+z/2$ both wind zero times. At $t=\pi/2$ their product evolves to $1-iz+z^2/4$, with roots $i(2\pm2\sqrt2)$. Exactly one is inside, so the answer is one. For a chain, check the product at every step.

**Separate nonlinear result.** The range theorem uses free evolution. A stability estimate concerns only $1+is(2\sin x+\sin 2x)$, $s=\pm1$, under $iu_t=-u_{xx}+g|u|^2u$. The nominal launch has real part 1. The initial winding zero and final winding $s$ survive $0\le g\le0.002$, a launch error of at most $0.01$ in summed absolute Fourier coefficients and $|t-\pi/2|\le1/32$.

At $g=0$ and $t=\pi/2$ the nominal output is $1+2s\sin x+is\sin 2x$. For $s=1$ it crosses the negative real ray once, downward at $3\pi/2$, hence winds once positively. Changing $s$ reverses the traversal. The squared radius is $1+4y+8y^2-4y^4$ for $y=s\sin x$. Its radius exceeds $0.48$ since either $|1+2y|\ge1/2$ or $1/4<|y|<3/4$ and $4y^2(1-y^2)\ge15/64$.

In the Fourier sum norm the free flow preserves distances and the cubic is bounded by the cube of the norm, using convolution. On $[0,1.61]$ the integral map for continuous paths in this norm sends the radius-$4.3$ ball into itself since $4.01+0.002(1.61)(4.3)^3<4.3$ and has Lipschitz constant at most $3(0.002)(1.61)(4.3)^2<1$. The nonlinear, launch and timing errors total at most $0.002(1.61)(4.3)^3+0.01+6/32<0.48$. Here $6=2\cdot1^2+1\cdot2^2$ bounds the nominal time derivative. A straight-line perturbation at each endpoint therefore preserves its winding. No nonlinear full-range conclusion is asserted.

**Earlier work.** The upper bound uses the [argument principle, Orloff, Theorem 11.4](https://ocw.mit.edu/courses/18-04-complex-variables-with-applications-spring-2018/44f1db513a6a17d655abe0b6ff7748fc_MIT18_04S18_topic11.pdf#page=3). [Taylor, equations (3)–(6)](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/gausum.pdf) treats rational-time revivals with the opposite phase sign. [Borcea and Brändén, Theorem 7 and Remark 3](https://arxiv.org/pdf/math/0607416#page=7) study preservation of circular root regions. [Hare and Jankauskas](https://arxiv.org/abs/1910.13994) prescribe interior root counts for individual polynomials with restricted coefficients. Here the question links two counts under one fixed multiplier. No priority claim is made.

**Question for review.** Let $P(z)=\sum_{r=0}^{2K} b_r z^r$ have exactly $K$ roots in the open unit disk. Is there an existing theorem giving all disk counts $0,\ldots,2K$ for $\sum_r e^{-it(r-K)^2}b_r z^r$ as $P$ varies, at each fixed $t\notin\pi\mathbb Z$, with neither polynomial vanishing on the circle? In particular, does such a theorem also give explicit clearance near a return?
