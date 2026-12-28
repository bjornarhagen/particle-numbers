# Audit of the earlier argument and independent tests

I checked [CLOCKS](../waves/CLOCKS.md), [PROOFS](../waves/PROOFS.md) and [the earlier report](../waves/README.md) against the free multiplier in Particle Numbers studies 201, 675 and 677. The [second proof](PROOF.md) can be read separately. All calculations below concern finite waves on the marked circle. No equality up to a different rotation for each launch is allowed.

## Audit of the moving sites

**Order of choices.** Fix $t,N$ first. Put $a=e^{2it}$. At $a=1$, $j^2-j$ is even and the multiplier is a translation. Otherwise one can choose $d=2^n-1$ with $w=(d-1)/2\ge N$ and $\eta=a^d\ne1$. If two successive $d$ fail, $a^d=a^{2d+1}=1$ implies $a=1$. Choose the limiting phases before choosing the ray and size of $b$. Then choose open neighborhoods and a common frequency tail, then the individual frequencies and nested site intervals, then the final sites, then one amplitude, and last any missing edges. No choice depends on a sign string.

**Recurrence.** For order $q$ of $a$, take $m=1+2qk$. Both $a^m=a$ and $\rho_m=e^{-im^2t}=e^{-it}$ hold exactly. For irrational $t/\pi$, take a convergent subsequence of $a^k$ whose exponents are increasingly far apart. Ratios at successive indices tend to one and their exponent differences tend to infinity. Take an increasing subsequence of those differences plus one. By compactness take a further subsequence for $\rho_m\to\rho$. This only needs one joint limit with first coordinate $a$. Independent control of two phases would require another argument.

**Launch roots.** At $z=e^{ix}$ the template is $F=(z^d-1)(1+bz)$. With $c=e^{id^2t}$ the inverse evolution is
$E=c z^d-1+b e^{it} z(c\eta z^d-1)$. At $cr^d=1$ its relative root shift is $-b e^{it}r(\eta-1)/d$ to first order, since the unperturbed derivative in $z$ is $d/r$. Exclude the finitely many directions with zero radial component or with any $b z_l$ real at the original sites. Reversing direction if needed gives $w$ inward roots. A circle of radius 2 retains exactly $d$ roots for small $b$ by strict domination on that circle. Thus the extra root cannot affect the launch. Shrinking the site intervals preserves this nonzero launch and count.

**First variation.** Expansion of the multiplier at $j\pm m$ gives the two translations by $\mp2mt$. Use the derivative in $x$, not in $z$. Suppressing the site index in the fractions, write

$$
D_l(m)=\rho_m F(x_l-2mt)/F'(x_l)
+\overline{\rho_m F(x_l+2mt)/F'(x_l)}.
$$

The imaginary part of $iU_t(E\cos(mx))/F'(x_l)$ is $\operatorname{Re}(D_l(m)e^{imx_l})/2$. At the original sites $F'=id(1+u)$ with $u=bz_l$, so

$$
A_l=\lim D_l(m)
=\frac{\eta^{-1}-1}{id}
\left[\rho\frac{1+u/a}{1+u}
-\bar\rho\frac{1+\bar u/a}{1+\bar u}\right].
$$

For nonreal $\rho$ this works already at $b=0$ for the response alone. For real $\rho$ it would vanish there. The bracket instead becomes $\rho(1/a-1)(u-\bar u)/|1+u|^2$, nonzero with the chosen ray. This branch is needed even for some explicit irrational sequences below.

**Simultaneous alignment.** When sites move, recompute $F=(1+bz)\prod_l(z-e^{ix_l})$ and $E=U_{-t}F$. Outside the explicitly extracted $e^{imx_l}$, all frequency dependence of $D_l$ is through $a^m,\rho_m$ on a compact torus. Its denominators stay nonzero. Continuity at the joint configuration therefore gives one product of open intervals and one frequency tail on which $|D_l-A_l|<|A_l|/(8n)$ for all sites. It would be unsafe to apply that argument to the rapid exponential itself.

At each step select one frequency in the tail above both $2(d+1+\sum_{\rm earlier}m_j)$ and $2\pi$ divided by the shortest current interval length. Each site separately then has an open subinterval realizing its own target phase within chord error $1/(8n)$. Shrinking preserves all earlier constraints. The target directions give real part $|A_l|$ in the assigned column and zero elsewhere. The two errors together cost less than $|A_l|/(4n)$ per column before division by two. Summing absolute errors leaves a strict margin greater than $3|A_l|/8$ for **every** sign vector. This is simultaneous and finite.

**Root count.** Write $H_s=\prod_j(1+i\epsilon s_j\cos m_jx)$ and $U_t(EH_s)=F+\epsilon T_s+O(\epsilon^2)$. The root moves to $x_l-\epsilon T_s/F'(x_l)+O(\epsilon^2)$ in complex angle. Because $|e^{ix}|=e^{-\operatorname{Im} x}$, a negative imaginary part of $T_s/F'$ puts it **inside** for small positive $\epsilon$. That contributes one positive turn. For $M=\sum m_j$, multiply the evolved Laurent polynomial by $z^M$. At zero amplitude there are $M$ roots at zero, $d$ simple roots on the boundary and one root outside at $-1/b$. Rouché's theorem on disjoint small circles around zero and the sites, plus one circle of radius between 1 and $|1/b|$ enclosing those disks, keeps the count $M+d$ there. Extra roots from newly present high powers cannot slip in. Subtract $M$ to undo the multiplier. All choices of site and sign are finite by now, so their positive amplitude thresholds have positive minimum. No uniform Taylor bound in unbounded frequency is used.

**Translation and endpoint filling.** Every sign factor has real part 1 at launch. The shift $z^{-w}$ removes $w$ from both counts since $U_t(z^{-w}G)=z^{-w}e^{-iw^2t}(U_tG)(x+2wt)$. Negative groups contribute the binary sum before that subtraction. Fill missing endpoints of $z^{-w}E$ at $\pm(d+1)$ **before** multiplying by $H_s$. If the minimum over both reads and all signs is $\mu>0$, a base correction of coefficient one-norm below $\mu/(1+\epsilon)^n$ changes neither count. This follows from the product norm bound and unit evolution phases. Each copy of the previous spectrum shifted by $0,\pm m_j$ is disjoint by construction, even with the filled edges. Each signed power is common, as is the full brightness by taking the pointwise modulus of the product. Both final extreme coefficients are nonzero. Adding edge coefficients to the already multiplied waves would lack this justification.

## Fixed bands and the small examples

Write $L,R$ for the occupied endpoints. Factoring $z^{-L}f$ gives $W=L+$ the number of interior roots. Obtaining both $-K$ and $K$ forces $L=-K,R=K$. One answer needs all roots outside, the other all inside. But the product of root radii is always $|a_L|/|a_R|$ and cannot be both above and below 1. Equal endpoint magnitudes exclude both extremes when both ends are occupied. This obstruction holds even if one keeps only the signed powers.

I also checked the argument that $K=3$ is the minimum for three distinct answers. For fixed brightness the possible roots come in reciprocal conjugate pairs $r_i u_i,u_i/r_i$ with $0<r_i<1$ and $|u_i|=1$. Choose one of each pair with $-L$ inside. Exchanging a single inside and outside index requires equal underlying $r_i$ by the endpoint product. Label repeated pairs arbitrarily. Swapping identical roots gives the same polynomial up to phase.

* In degree at most two there is either one choice up to phase, or in degree two equal radii force equal ends and prohibit both extremes.
* In degree three, three distinct choices must single out three distinct directions, with all radii equal. The power just below the leading coefficient fixes the modulus of the root sum. That sum is $a\sum_i u_i+b u_j$ with fixed nonzero real $a,b$ and singled direction $u_j$. Three distinct points on a circle cannot have one projection onto a nonzero vector. Hence $\sum_i u_i=0$, an equilateral triple. Rotation relates all choices and preserves subsequent winding.
* For degree four with $K=2$, draw each inside pair as an edge on four labelled vertices. For an exchange $i,j$, the powers next to both endpoints fix the moduli of the sums of roots and inverse roots. Subtraction of squares forces the other two directions to be perpendicular to $u_i-u_j$ separately. Indeed the two equations use weights $(R_l,R_m)$ and $(1/R_l,1/R_m)$ on these directions, with one actual radius above 1 and one below. A star or triangle of three distinct choices would force a direction perpendicular to two independent chords. A path with edges $ab,cb,ad$ forces $a,c$ opposite and $b,d$ opposite. The exchanges also equate underlying radii within these two pairs. A half turn takes $cb$ to $ad$ including their radii. Thus no three distinct final windings result. This use of rotation compares already eligible choices.

The separate odd-integer construction in the earlier PROOFS yields $-\sum_j 2^j s_j$ at $\pi/2$. I checked the sign by the downward crossing of the negative real ray. At gate $i$, the higher sine terms vanish, the designated term has argument $(-1)^i s_j\pi/3$ and the remaining absolute sum is below $\pi/12$. The paired gate reverses both argument and slope. The negative-phase gate contributes $-s_j$. This construction alone skips the even integers. Dilation multiplies answers by the dilation factor and does not fill those gaps. The moving-site proof and the second proof instead assign counts of zero or the group size.

## Independent computations

Use Python 3 with assertions enabled. This run used Python 3.12.15 and NumPy 2.3.5. From this directory each command prints JSON to standard output. A second run of each reproduced its saved JSON byte for byte here. Last digits in floating diagnostics can vary across machines.

~~~sh
python3 -B -I exact.py
python3 -B -I classes.py
python3 -B -I stress.py
python3 -B -I spectra.py
~~~

### Integer winding and observation checks

[exact.py](exact.py) and [exact.json](exact.json) use only the standard library. I rebuilt the launch products and compared all $2K+1$ signed powers and $4K+1$ unwrapped autocorrelation coefficients. Flipping the lowest coefficient of one wave preserves every power but breaks the outer lag. No source arrays or checker implementations were imported.

For ticks of $\pi/4$, translate the read curve by the tick angle to make the multipliers Gaussian units $i^{-j(j-1)\,\mathrm{tick}/2}$. This merely reparametrizes winding. For $\pi/3$, use the integer pair basis $1,i\sqrt3$ and positive common denominators. In either case write $k=1$ or $3$ and substitute

$$
z=\frac{1+i\sqrt{k}\,u}{1-i\sqrt{k}\,u},\qquad -\infty<u<\infty .
$$

This runs once counterclockwise. Multiplication by $(1+ku^2)^K$ yields integer polynomials $A+i\sqrt{k}B$. Check the omitted point $z=-1$ separately, rotating the curve when needed so the seam is off the real axis. A real root of $\gcd(A,B)$ invalidates the reading, detected by Sturm variations. Otherwise take the signed negative remainder chain starting with $B,A$. The variation at negative infinity minus that at positive infinity counts signed crossings of the full real line in units of half turns. At a zero of an interior chain entry its neighbors have opposite signs, so variations do not change. At a zero of $B$, a crossing in the direction of increasing argument decreases the variations by one, the reverse adds one, and tangencies contribute zero. Thus divide the difference by two. Only positive polynomial rescalings are used. Tests cover positive and negative monomials, reversed orientation, tangency, repeated zeros and seam zeros.

| $K$ | Amplitude where applicable | At $\pi/4$ | At $\pi/2$ | At $\pi/3$ |
| ---: | ---: | --- | --- | --- |
| 2 | | both undefined | $1,-1$ | — |
| 3 | | $0,0,-1,1$ | $0,0,0,0$ | — |
| 5 | | $0,0,0,0$ | $-1,2,-2,1$ | — |
| 58 | $1/256$ | — | — | $-1,0,0,1$ |
| 58 | $1/64$ | — | — | $-1,0,0,0$ |
| 50 | $1/16384$ | — | $-1,1,0,2$ | — |

Signs are $+,-$ or $++,+-,-+,--$. A dash means untested. All launches are nonzero with winding zero. The first three rows return zero at $\pi$. The two $K=58$ rows are **different observation classes**. I verified the loss of the positive answer for those four witnesses at larger amplitude, without excluding other possible launches in that class. I did not independently certify the quoted decimal modulus floors.

### Are other launches possible?

[classes.py](classes.py) and [classes.json](classes.json) treat only the first three rows. Form the full brightness polynomial $P P^*$ with $P=z^K f$ and $P^*$ its conjugate reversal. NumPy proposes centers for all $4K$ roots of that one polynomial. Each center is rounded to a grid of spacing $10^{-11}$. On a disk of radius $5000$ grid units the linear Taylor term dominates all the others by an integer check. This gives one root per disk by Rouché's theorem. Integer bounds check disjointness, the unit circle and unique pairing via $\alpha\bar\beta=1$. All subsequent eliminations are outward bounds on two necessary conditions. The endpoint powers fix the product of squared root radii. The power one below the leading mode fixes the squared modulus of the sum of roots after dividing by the leading power.

| $K$ | Choices with $K$ inside | After product | After sum too | Explicit distinct launches |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 6 | 2 | 2 | 2 |
| 3 | 20 | 12 | 4 | 4 |
| 5 | 252 | 40 | 4 | 4 |

The leading magnitude fixes the scale. The witnesses attain these upper bounds after removing global phase, so they exhaust the three classes. The argument does not require the two necessary conditions to be sufficient in general.

### Stressing both proofs

[stress.py](stress.py) and [stress.json](stress.json) evaluate the original first variation from the shifted spectra directly and from the two-translation formula. Waits were $\pi/2,\pi/3,\pi/4$ and two sequences at $\pi\sqrt2$. For the latter let $u+v\sqrt2=(3+2\sqrt2)^h$ and $m=1+kv$, $k=1,2$. With $\Delta=u-v\sqrt2$, $v\Delta\to1/(2\sqrt2)$ and $v$ even,

$$
m^2\sqrt2=\sqrt2+(2k+k^2v)u-(2k+k^2v)\Delta .
$$

The middle term is an even integer. Hence $\rho\to e^{-i\pi(\sqrt2-k^2/(2\sqrt2))}$, exactly $+1$ in the limit for $k=2$. The limiting response with $b=0$ then vanishes at every site. With $|b|=0.017$ and the launch ray chosen as in the proof the smallest limiting modulus there was about 0.0121.

Across the five cases the largest absolute discrepancy of the two response calculations was below $3\cdot10^{-16}$. The maximum fast phase chord error was below 0.01225 and the relative slow error below 0.000031. All 104 site/sign tests passed, with minimum signed response divided by $|A_l|/2$ above 0.9816. These are floating diagnostics of the first variation and launch template. The largest frequency exceeded $10^{12}$. I did not expand those full waves or claim a finite-amplitude numerical certificate for them.

For the [fixed-grid proof](PROOF.md), exact modular tests over $q=2,\ldots,199$ and $N=1,\ldots,25$ found full frequency coverage in 4,950 of 4,950 cases. The first candidate $d$ failed 79 times. [spectra.py](spectra.py) and [spectra.json](spectra.json) also expand the full finite waves, apply the multiplier directly and compare the site response, powers, lags and sampled winding. Four tests used $(t,d)=(\pi/2,3),(\pi/3,5),(\pi/4,7),(\pi\sqrt2,9)$, amplitude $2^{-16}$ and 36 sign choices total. Irrational phases used a 200-bit rational approximation before floating evaluation. The largest absolute site error was below $10^{-15}$ and lag discrepancy below $3\cdot10^{-16}$. The indexed powers agreed bit for bit in this run.

Sampling a polygon through the nominal sites gave the predicted windings at both reads for all 36 cases. Shifting the sample grid by **half a step** gave 36 launch disagreements and three read disagreements. Even at four times the resolution there were still 36 launch disagreements, with no read disagreements. These are diagnostics at a trial amplitude, not a proof of finite-amplitude readout. At launch the sign factors cannot change winding and the explicit launch estimate applies.

### Two failures with exact explanations

**Packing the spectrum too tightly.** In my $K=50$ example try the same coefficients on positive modes $5,7,9$ for $h_0$ and coefficients $-1/4,-1/4,1/2$ on $23,25,27$ for $h_1$, with conjugate negatives. This reduces $K$ to 38. The brightness still agrees, but the mode $-28$ gets contributions from both $-27-1$ and $-25-5+2$, carrying different sign products. [The two exact powers](exact.json) differ when the first sign flips. This defeats that shortcut. Neither proof relies on it.

**Even a dense polygon can miss a turn.** Use the exact $K=50$ example from [the second proof](PROOF.md). Take $M=6144$ points at $x=-3t+2\pi(r+1/2)/M$, $0\le r<M$. These straddle the three unperturbed launch zeros. For $z^{-1}(i z^3-1)$ the principal argument steps are $\pi/M$ except for three steps of $\pi/M-\pi$ across those zeros. This follows from factoring $e^{i\theta}-1=2i e^{i\theta/2}\sin(\theta/2)$. The polygon therefore has winding $-1$.

At the samples the unperturbed modulus is at least $2\sin(3\pi/(2M))\ge6/M$. The base correction has magnitude at most $\delta=\epsilon^2+\epsilon^4$. Each phase changes by at most $\arcsin(\delta M/6)\le\delta M/3$ from that correction. The two sign factors together add at most $3.5\epsilon$ in absolute phase per sample. Hence the change per step is at most

$$
2\delta M/3+7\epsilon<0.000443<\pi/M
\quad(\epsilon=1/16384).
$$

No principal argument step crosses the branch cut, so the actual polygon still winds $-1$ for all signs. The continuous launches wind **zero** by the exact calculation. Sufficient samples to reconstruct a trigonometric polynomial do not automatically give a correct winding by straight edges. This distinction explains why the proof uses continuous curves and the small checks use integer polynomials.
