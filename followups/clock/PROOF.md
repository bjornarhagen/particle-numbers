# A second proof using a fixed grid

[Lean verification of the qualitative result](../shared/) uses a different construction. The estimates and the choice of frequencies in this note remain written arguments.

For every real $t\notin\pi\mathbb Z$ and integer $N\ge1$, one common launch observation admits every final winding in $[-N,N]\cap\mathbb Z$. The band has an explicit upper bound depending only on $N$. Its coefficients and the common observation can depend on $t$. We require nonvanishing only at launch and readout.

This proof borrows the sign factors and the idea of designing near final zeros from [the moving-site proof](../waves/CLOCKS.md). It avoids phase recurrence, moving sites and following roots off the circle. A finite Fourier transform prescribes the first change at each site. A real-axis crossing count turns this into an integer.

## 1. Plan the signs and the band

Write $z=e^{ix}$ and $U_t z^k=e^{-ik^2t}z^k$. One positive turn means counterclockwise. Choose an odd $d$ from $2N+1,2N+3$. If $t/\pi=p/q$ in lowest terms, take any prime $\ell\mid q$ and choose $d$ with $\ell\nmid d$. This is possible since the two odd choices are coprime. Either works for irrational $t/\pi$.

Set

$$
w=(d-1)/2,\quad B=w+1,\quad n=\lceil\log_2(d+1)\rceil,
\qquad H=2(B+nd)+1=(2n+1)d+2.
$$

Partition the indices $l=0,\ldots,d-1$ into $n$ consecutive groups of sizes

$$
1,2,4,\ldots,2^{n-2},\quad d-(2^{n-1}-1).
$$

The first $n-1$ groups produce every subset sum from zero to $2^{n-1}-1$. The last size lies between 1 and $2^{n-1}$, so including it extends the interval without a gap to $d$. Let $g_j(l)$ be the indicator of group $j$.

Use the templates

$$
E_0=e^{id^2t} z^d-1,\qquad F=U_t E_0=z^d-1,
\qquad x_l=2\pi l/d,\quad \xi_l=e^{ix_l}.
$$

Both templates have zeros. Neither is an actual launch or read.

## 2. Program the first change with ordinary Fourier coefficients

For a real trigonometric polynomial $h$, let

$$
R_l(h)=-\frac{1}{d}\operatorname{Re}\big[iU_t(E_0h)(x_l)\big].
$$

For one pair $h=c z^m+\bar c z^{-m}$ with $m>0$, expand $(d\pm m)^2$. The two shifted terms of $U_t(E_0h)$ at $x_l$ sum to

$$
2e^{-im^2t}\operatorname{Re}\big[(e^{-2imdt}-1)c\,\xi_l^m\big].
$$

In particular

$$
R_l(h)=\operatorname{Re}(D_m c\,\xi_l^m),\qquad
D_m=\frac{2\operatorname{Im}(e^{-im^2t})}{d}(e^{-2imdt}-1).
$$

For each $j=0,\ldots,n-1$ and residue $r=0,\ldots,d-1$, choose a positive $m_{jr}\equiv r\bmod d$ with $D_{m_{jr}}\ne0$ from

$$
[H3^j-d,\ H3^j+d-1]\cap\mathbb Z .
$$

There are exactly two candidates spaced by $d$. For an irrational clock both work. At a rational clock, $D_m=0$ precisely when $q\mid m^2$ or $q\mid md$. At least one candidate is indivisible by $\ell$ and therefore works. This is the reason to allow the second $d$. For example, at $\pi/3$ and $d=3$ every $D_m$ vanishes. At $d=5$ every residue has a usable representative.

There is also a finite selection rule without classifying the real number $t/\pi$. Try both $d$ and, for each pair of candidates, take the larger $|D_m|$. Choose a $d$ maximizing the smallest selected modulus. The argument above proves a positive maximum. With approximations one can stop as soon as one full set is certified nonzero.

Put

$$
\widehat g_j(r)=d^{-1}\sum_l g_j(l)\xi_l^{-r},\qquad
c_{jr}=\widehat g_j(r)/D_{m_{jr}},\qquad
h_j=\sum_r (c_{jr}z^{m_{jr}}+\overline{c_{jr}}z^{-m_{jr}}).
$$

Then $R_l(h_j)=\operatorname{Re}\sum_r\widehat g_j(r)\xi_l^r=g_j(l)$ exactly. The last identity follows by summing a geometric series. This constructs one real function per group, with unit response at its own sites and zero response at every other site.

## 3. Build all the actual launches

Choose $\beta=\pm e^{idt}$ so that $\operatorname{Re}(\beta e^{-idt}\xi_l)>0$ at exactly $w$ indices. For odd $d$ none of these cosines is zero. A semicircle contains $w$ or $w+1$ sites. Reversing the sign exchanges the counts. Each absolute cosine is at least $\sin(\pi/(2d))\ge1/d$.

For the $2^n$ choices of signs $s_j\in\{-1,1\}$ use a single $\epsilon>0$ chosen below and set

$$
f_s=z^{-w}\big[E_0+\epsilon^2\beta z+\epsilon^4 z^{-1}\big]
                 \prod_{j=0}^{n-1}(1+i\epsilon s_j h_j).
$$

The term of order two resolves the launch zeros without changing the first variation at readout. The term of order four fills the other band edge.

**Brightness.** Each sign factor has squared magnitude $1+\epsilon^2 h_j^2$ at the same marked point $x$.

**Power of each signed mode.** In the product expansion assign a digit $e_j=0,1,-1$ according as we choose the constant, a positive mode or a negative mode from factor $j$. All contributions for that digit vector lie within $B+nd$ of $H\sum_j e_j3^j$, since the shifted base lies in $[-B,B]$. Distinct digit vectors have different centers. At the highest differing digit $k$, the smaller places can offset at most $2\sum_{j<k}3^j=3^k-1$. Centers are separated by at least $H>2(B+nd)$. Terms within a block may interfere, but all have the same multiplier $\prod_{j:e_j\ne0}s_j$. This proves exact equality of all indexed powers.

**Width.** Each $h_j$ is nonzero since $\widehat g_j(0)>0$. Write $b_j$ for its highest occupied positive mode. Both ends of the shifted base are occupied, and the two extreme product terms have unique origins. Thus the actual symmetric band has

$$
K=B+\sum_j b_j
\le B+nd+H(3^n-1)/2
=\frac{H3^n-1}{2}.
$$

Substituting $2N+3$ for $d$ throughout this upper bound makes it independent of $t$. Its growth is $O(N^{1+\log_2 3}\log(N+1))$. The bound does not require filling every interior frequency.

## 4. Count turns without a complex root calculation

Here is a sufficient estimate for the two reads. Consider

$$
Q(x)=e^{id(x-x_0)}-1+\tau T(x)+R(x)
$$

with $T$ continuously differentiable and $R$ continuous and periodic. Suppose $\|T\|_\infty\le A$, $\|T'\|_\infty\le L$, $\|R\|_\infty\le C\tau^2$, and $|\operatorname{Re}T|\ge m_*>0$ at all $d$ zeros of the unperturbed term. Put $G=A+C$. For $0<\tau\le1$ assume

$$
\tau G<1/2,\qquad \tau L<d/2,\qquad
\tau(G^2+2LG/d+C)<m_* .
$$

Then $Q$ never vanishes. Its winding equals the number of those sites where $\operatorname{Re}T>0$.

To prove this, shrink $R$ continuously to zero. At any hypothetical zero the nearest site has angular distance $|\theta|/d$ with $|\theta|\le\pi$ and $|e^{i\theta}-1|\le\tau G$. Hence $|\theta|\le2\tau G$ and $1-\cos\theta\le\tau^2 G^2/2$. The real part differs from $\tau\operatorname{Re}T$ at that site by at most $\tau^2(G^2/2+2LG/d+C)$, too little to cancel it.

With $R=0$, a crossing of the positive real ray requires $|\theta|<\pi/3$. In each such arc the imaginary part strictly increases because its derivative is at least $d/2-\tau L$. Its endpoint signs differ. At the unique real-axis crossing, $|\sin\theta|\le\tau A$, so $|\theta|\le2\tau A$ and $1-\cos\theta\le\tau^2 A^2$. The real part again has the sign of $\operatorname{Re}T$ at the site. Every positive-ray crossing is upward and contributes one. This proves the estimate.

**Launch.** Before the shift and sign factors the bracket in $f_s$ fits the estimate at $x_0=-dt$, with $\tau=\epsilon^2$, $T=\beta z$, $A=L=C=1$, $m_*=1/d$. Its winding is $w$. Every sign factor stays in the right half-plane, hence adds zero. Multiplication by $z^{-w}$ subtracts $w$.

**Readout.** Before the common shift,

$$
U_t(z^w f_s)=F+\epsilon T_s+R_s,\qquad
T_s=iU_t(E_0\sum_j s_j h_j).
$$

At site $l$ in group $j$ we have $\operatorname{Re} T_s(x_l)=-d s_j$. Therefore **a negative sign adds the size of its group**.

For one explicit choice write $\|h\|_1$ for the sum of absolute Fourier coefficients, $P=\prod_j(1+\|h_j\|_1)$ and $D=d+\sum_j b_j$. The coefficient norm bounds the maximum field, is submultiplicative, and is preserved by $U_t$. A derivative costs at most $D$ on the unshifted band. Summing the norms of all powers of $\epsilon$ in the product gives at most $4P$, including its base. For $\tau=\epsilon\le1$ we can take

$$
A=2P,\quad L=2DP,\quad C=4P,\quad m_*=d .
$$

For example $0<\epsilon<1/(1000DP^2)$ satisfies all three inequalities at both reads, simultaneously for every sign choice. For the last readout inequality the left side is below $(40+24D/d)/(1000D)$. This conservative choice is sufficient, not necessary.

Lastly,

$$
U_t(z^{-w}G)(x)=e^{-iwx-iw^2t}(U_tG)(x+2wt).
$$

The common translation and constant phase preserve winding. The launch winding is zero and the readout winding is $\sum_{j:s_j=-1}|g_j^{-1}(1)|-w$. Thus one class contains every integer from $-w$ to $w+1$, covering the required interval. No assumption was made about what happens at intermediate times.

## 5. A small direct check and a limit on precision

For $t=\pi/2$ take $d=3$, $w=1$, $\beta=-i$, $\epsilon=1/16384$. Use groups $\{0\}$ and $\{1,2\}$. For each row use the listed coefficients on positive modes and their conjugates on negative modes.

| Factor | Positive modes | Corresponding coefficients |
| --- | --- | --- |
| $h_0$ | 9, 11, 13 | $1/4,1/4,1/4$ |
| $h_1$ | 31, 33, 35 | $-1/4,1/2,-1/4$ |

Here $D_m=4/3$ for these odd modes. This example tightens the spacing separately. Its centers are $11(e_0+3e_1)$ with radii $2+2(|e_0|+|e_1|)$. Adjacent centers cannot both have two active digits since those centers have even index. Thus their radii sum to at most 10. Nonadjacent ones are at least 22 apart. Both band edges at $K=50$ are occupied. The chosen amplitude is certified directly by [integer arithmetic](exact.json), independent of the conservative estimate. In sign order $++,+-,-+,--$ the results are $-1,1,0,2$. For example the second choice puts the two sites of group 1 on the positive ray, then the common shift subtracts one.

A uniform band cap cannot give a uniform positive read margin near the excluded clocks under fixed normalization. Let $t=k\pi+\delta$, $\sum_j|a_j|^2=1$. Then

$$
\|U_t f-U_{k\pi}f\|_\infty
\le |\delta|\sum_j j^2|a_j|
\le |\delta|K^2\sqrt{2K+1}.
$$

If either endpoint curve has minimum modulus larger than this bound, straight interpolation between the two curves avoids zero. Their winding must agree. Since $U_{k\pi}$ just translates the launch, **both** minima must be at most this bound whenever winding changes. Large frequency or small margins are unavoidable near a translation. For any particular finite nonvanishing family one does have some open time interval about its read, by continuity.
