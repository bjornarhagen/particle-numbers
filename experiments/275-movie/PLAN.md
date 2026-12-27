# 275 · Does a movie of the ring reveal its turns?

Use the labelled ring of [274](../274-shifts/). At n≥2 let θ=2π/n. Write the unitary Fourier amplitudes as a_k and evolve by

    x_j(t) = Σ_k a_k exp(i θ k j − i E_k t) / √n,
    E_k = 2 − 2 cos(θ k + φ).

This is the nearest-neighbor Schrödinger equation with right and left hopping terms −exp(iφ)x_{j+1} and −exp(−iφ)x_{j−1}, counting both for n=2. Frequencies and sites are taken modulo n. Hold the phase convention fixed. We measure all |a_k|² and a sequence of frames giving every |x_j(t)|² including t=0. Use exact probabilities on identical copies. A nonzero state may be normalized and an overall phase is immaterial.

As in 274 use the polygon joining consecutive sites at **time zero** by straight segments in increasing j order. It is regular if no segment contains zero. Then its winding W is the sum of principal phase increments divided by 2π. Even positivity at every site at every time need not ensure regularity. These are winding numbers of a specified complex signal in a fixed frame. We make no gauge-independent claim about current or inference for a different evolution law.

## Predictions

* With no twist (φ=0), every state is recoverable on odd rings and at n=2. For **every even n≥4** there are pairs with different winding magnitudes and identical entire movies, including identical Fourier powers. Both polygons are regular initially. All Fourier powers are positive and even the site intensities have a strictly positive lower bound over **all real time**.
* For general φ put c=n/2−nφ/π. Noninteger c gives unconditional recovery. Integer c gives at most two states, classified below. For n≥3 ambiguity of the state occurs for some data at every such c.
* For integer c take its residue with |c|≤n/2. At n≥3 some regular states with positive readings have different **magnitudes** of W precisely for c≠0. At c=0 the sign alone can differ for n≥4. At n=3,c=0 even signed W is determined. At n=2 any regular polygon retraces. In all existence examples we can arrange positive site intensities for every time, without claiming a uniform lower bound in every twisted case.
* At most n site frames, at spacing 1/2 starting at zero, give exactly the information in the entire movie once the Fourier powers are known. This is a sufficient sampling schedule. No assertion of least sample count or robustness to noise.

This is a special case of phase retrieval from dynamical samples. Compare [Beinert and Hasannasab](https://arxiv.org/abs/2103.10086) on exponential sums and identification of the dynamics. Our dynamics are known. Resolving the spatial frequencies first allows systematic ties between temporal frequencies. The prime criterion of 274 concerns finite lists from two static distributions. Here the extra time evolution changes the question.

## Recovering products from frames

The spatial Fourier coefficient of the intensities, without normalization, is

    Σ_j |x_j(t)|² exp(−iθ h j)
       = Σ_k a_{k+h} conj(a_k) exp(−i Δ_{h,k} t),
    Δ_{h,k} = E_{k+h}−E_k = 4 sin(πh/n) sin(θ k+π h/n+φ).

For 1≤h<n, different k,l give the same gap exactly if

    k+l+h ≡ c  (mod n).

This follows from the two ways two real angles have equal sine. A noninteger c cannot satisfy it. At integer c the groups are the orbits of k↦c−h−k. There are (n+f_h)/2 groups, where f_h counts solutions of 2k≡c−h. Thus fewer frames suffice here, at most floor(n/2)+1.

The nodes exp(−i Δ/2) are distinct across distinct gaps because |Δ|≤4 and 4<2π. As many consecutive frames as groups recover each group sum, by the Vandermonde determinant. For noninteger c these sums and the measured diagonal give the whole matrix aa†, hence the ray even with zero components.

For integer c write (Ja)_k=conj(a_{c−k}). Then J²=1. Each two-element group gives the corresponding entry of

    M=aa†+(Ja)(Ja)†.

For a one-element group double the measured value. The two summands agree there. For the diagonal add the paired known powers. Conversely J preserves the entire site movie since E_{c−k}=4−E_k gives

    x_j(t; Ja)=exp(iθ c j−4it) conj x_j(t; a).

The labelled Fourier powers of Ja agree with those of a exactly when |a_k|=|a_{c−k}| for all k.

If M has rank one, its range gives the ray. Otherwise any compatible b lies in the range, so b=u a+v Ja. The equality of the two decompositions of M forces

    |u|²+|v|²=1,      2u conj(v)=0.

Indeed in the two independent columns (a,Ja) the change-of-columns matrix has first column (u,v) and second (conj v,conj u). Multiplying by a left inverse and its adjoint shows this matrix is unitary. Hence the only candidates are a and Ja. This describes every state, including cases where the two rays coincide and where the second fails the Fourier-power check. At n=2 and c=1 matching powers force the rays to coincide since J exchanges and conjugates two entries of equal modulus.

## No twist at even n≥4

Now c=n/2 and J conjugates the sites and negates the odd ones. In the constructions omit the common factors 1/√n and exp(−2it). Add missing Fourier coefficients where specified before normalizing both states. Symmetry of Fourier powers always refers to k and c−k.

### A four-site pattern if 4 divides n

Take a₀=1+i/2, a_{n/2}=1−i/2, a_{n/4}=1+i/2. Removing the additional factor i^j from each site leaves a constant imaginary part 1/2 because the first two modes then contribute only real values. At time zero the remaining pattern is

    3+i/2,    2+i/2,   −1+i/2,    i/2.

In these coordinates J just conjugates. The four angles are in (0,π). Of their increments only the second exceeds π/2 and none is below −π/2, by the signs of the adjacent dot and cross products. Restoring i^j adds π/2 to each increment. Only one wraps in the original and none in the conjugate. Thus W=0 and n/4.

Set every missing amplitude to 1/(100n), retaining symmetry. This perturbs each site by at most 1/100 uniformly in time. The initial adjacent dot products in the displayed coordinates have absolute values at least 1/4 and each site has magnitude below four. Along the perturbation these signs persist since 8/100+1/10000<1/4. A segment in the restored polygon could hit zero only if such a dot product vanished or a vertex vanished. Both windings persist.

### An odd change in winding if n≡2 modulo 4

Here n≥6. Set α=π/(100n²), β=−2α and λ=1/√2. Use four modes,

    a₁=exp(iα),             a_{n/2−1}=exp(−iα),
    a_{−1}=iλ exp(iβ),       a_{n/2+1}=iλ exp(−iβ).

Remove an additional 2 on even sites and 2i on odd sites, again turning J into conjugation. Write the reduced values as y_j and put

    A= jθ+α+2t cos θ,       B=−jθ+β+2t cos θ.

Then y_j=cos A+iλ cos B on evens, sin A+iλ sin B on odds. For all time

    |y_j|² ≥ (1−|cos(A−B)|)/2 ≥ sin²(α/2).

The first inequality uses the sum of two cosine squares or two sine squares. For the second, A−B=2jθ+3α stays at least α away from multiples of π because 2jθ is an integer multiple of π/n. Thus |y_j|≥1/(100n²).

At time zero let D_j be the real dot product of y_j and y_{j+1}. Put

    U_j(u)=[sin((2j+1)θ+2u)+(−1)^j sin θ]/2.
    D_j=U_j(α)−U_j(2α)/2.

Here U_j is the product of the adjacent real parts with shift u. The imaginary parts give the second term since one of the two uses sine of a negative angle.

Put b=n/2, which is odd. The two special edges have

    D_{b−1}=−sin(θ−2α) sin²α,       D_b=sin(θ+2α) sin²α.

Both U_{b−1}(α) and U_b(α) are positive by the factors sin α and cos(θ∓α). On every other edge |U_j(0)|≥4/n². Indeed every nonzero sine or cosine at the grid angles has magnitude at least sin(π/n)≥2/n, and only the odd site b has zero real part at shift zero. Since |U′|≤1, the change from U_j(0)/2 to D_j is at most 2α. Those signs agree with U_j(α). The number of negative U_j(α) is even as they are cyclic products of nonzero real numbers. Exactly one sign changed, so the number of negative D_j is odd.

Each original increment and its partner have sum +π or −π according to the sign of Im(conj x_j x_{j+1}), which is the sign of (−1)^j D_j. None lies on a real ray. Hence

    W(x)+W(Jx) = Σ_j (−1)^j sign(D_j)/2.

Starting from all D_j positive this is zero. Changing an odd number of signs gives an odd integer. Thus even the winding magnitudes differ.

Set every missing Fourier coefficient to ρ=1/(10⁶ n⁶). The perturbation of y_j is at most nρ uniformly in time. Each |y_j| was below two. The special dot magnitudes are at least 1/(1250 n⁵) since sin(θ±2α)≥2/n and sin α≥1/(50 n²). All others exceed 1/n². The change is at most 4nρ+(nρ)², smaller than these margins. Thus positivity and both regular turns survive.

## Other resonant twists

Reflecting the sites reverses W and replaces φ by −φ. Changing φ by π reverses evolution time up to a common phase. For the examples take 0≤c<n/2 and φ=π/2−π c/n. Factor exp(iπ c j/n) from the sites, with the same time and normalization omissions as before. In these coordinates J again conjugates. The remaining wave y_j uses frequencies r=k−c/2, with time factor exp(−2it sin(θ r)). Opposite frequencies have opposite temporal phases. A real component built from conjugate frequency pairs stays real. If y=f+i g with f,g real and on disjoint frequency sets, then the two signs give identical Fourier powers. For odd c the reduced values are antiperiodic, y_n=−y₀. The original signal is periodic in every case.

### Even c and n≥5

Use the real component from 274 and reduce the imaginary amplitude. Write ε=1/(100 n³). At time zero start with

    f_j = cos(jθ)−cos θ + (n [j=0]−2 cos(2jθ)+2 cos(2θ))/n³,
    g_j = ε sin(2jθ).

The Fourier coefficients of f are zero at ±2, 1/2+1/n³ at ±1, (1+2 cos(2θ))/n³−cos θ<0 at zero and 1/n³ elsewhere, by geometric summation. The imaginary component fills just ±2. We have f₀>0, f₁=f_{n−1}=0 and g₁>0, g_{n−1}<0. For 2≤j≤n−2,

    cos θ−cos(jθ) ≥ 2 sin(3π/n) sin(π/n) ≥ 16/n²,

using the linear chord bound, hence f_j<−15/n². The angles of y_j run from zero to π/2, then stay within 1/(100n) of π, then reach 3π/2 and 2π. The other sign reverses every increment. Adding π c/n to the increments causes no wrap, since π/2−π c/n≥π/(2n). The restored windings are c/2+1 and c/2−1.

### Odd c

Here n≥3. Use

    f_j = −sin(π j/n),      g_j = ε cos(3π j/n),      ε=1/(100 n³).

The first pair of frequencies is ±1/2, the second ±3/2, coinciding with each other within that second pair only at n=3. Every interior real part is negative of magnitude at least 2/n. The angles run from π/2 through the same narrow interval around π to 3π/2. The changes are negated for the conjugate wave. Thus after restoring the ramp W=(c+1)/2 or (c−1)/2. These magnitudes differ.

Fill any missing frequencies in f by assigning each ρ=1/(10⁶ n⁶), keeping the support of g separate. This preserves the conjugate symmetry. The site perturbation at most nρ changes angles by at most 2nρ/ε since magnitudes were at least ε. This follows by integrating the angle derivative on the line segment. Even twice this change is smaller than the unused margin to π.

### Keeping sites nonzero throughout the movie

In either construction the initial regular windings persist for sufficiently small changes in the phase of the single pair in g. Insert a shift β inside its sine or cosine. At n=3 this just varies a single cosine amplitude. At any given site f(t) is a finite real trigonometric sum and is not identically zero. For even c the constant coefficient might also receive the Nyquist term at even n, but its magnitude is at most 1/n³ against at least cos θ−3/n³ from the zero mode. For odd c the dominant sine reaches magnitude one at some time and the added terms are smaller. Thus f(t) has only countably many real zeros. At each, making g vanish forbids only finitely many β modulo 2π. Arbitrarily small shifts avoid all these exceptions for all sites simultaneously. This establishes existence. The unshifted finite controls below only assert positivity at time zero for these examples.

### Small c=0 exceptions

Pointwise conjugation gives W↦−W on any regular signal. At n=4 take

    x_j=1+cos(jθ)+2 sin(jθ)+i (−1)^j.

The real and imaginary spectra are disjoint and together fill the four modes. The alternating imaginary component stays nonzero after the common time phase is removed. The negative real ray is crossed once downward, giving W=1.

At n=3 if a partner matches the powers, Σ_j Im(conj x_j x_{j+1})=Σ_k |a_k|² sin(kθ)=0. This is twice the signed area of a triangle. It is collinear and cannot wind if regular. Thus even the sign is known. At n=2 or 3 the choice a₀=3 with all other amplitudes i gives two distinct rays, matching powers and W=0, with positive site intensities by strict dominance.

## Forecasts and checks

No scoring pilot. The constructions above were developed analytically, including the two special edges. Use two standard-library implementations, no staged inputs. Save example records in `cases.csv` and checks in `controls.csv`.

1. At every 2≤n≤24 test c=0,…,floor(n/2) and the nonresonant φ=π/(4n), covering untwisted odd lengths separately too. For each nonzero spatial lag verify group membership, count and separation of the distinct gaps. Use rational angles to compare the sines and independent interval enclosures from the energies. Require alias-free separation at the stated spacing. Test whether reducing the number of frames by one below the largest group count leaves some Vandermonde system short of full column rank. This concerns independent coefficients, with no implication of minimality for pure states.
2. For n=2 through 5 and the same twists test **every** ray with Fourier values in {0,±1,±i}, up to overall phase, excluding the zero input. Use fixed unnormalized values and compare the labelled diagonal plus all complex gap sums with the predicted classification, including zeros and fixed rays. Record the class counts and ambiguous pairs. At c=1,n=2 predict no ambiguity. At every other resonant geometry here predict at least one ambiguous pair. Test the necessity of the diagonal with single Fourier modes giving identical site movies.
3. Test each displayed winding example through 24 at c=0,…,floor(n/2), except n=2,c=1. Check distinctness, Fourier pairing and positivity, all initial sites, both polygons and both turn counts. For n≡2 modulo 4 at c=n/2 predict only different parity plus the stated strict dot and site margins. Test those margins before the small fill. Verify one direction by transforming the specified Fourier amplitudes and another from the explicit site formulas and reverse transform. Symmetry of the powers follows exactly from the constructions. Use interval comparisons for the strict signs and check the paired spectra for consistency with those identities. Count oriented crossings of a ray through no vertex or use quadrant increments with exact orientation signs.
4. As negative controls use x=(1,−2,3,4) with all static powers positive and singular edges. At n=3 without twist replace the spacing by 2π/3. Verify all frames then repeat the initial view regardless of how many we take. Indeed E=(0,3,3). The [274 three-site pair](../274-shifts/PLAN.md#three-and-four-sites) then remains ambiguous. Check its two labelled spectra by cyclic correlations, and predict the correct spacing separates the pair.

Use rational arithmetic and outward rounding. Enclose π as in 274 via 4 atan(1/5)−atan(1/239)=π/4, with alternating remainders. Reduce angles to [−π,π] and use sine and cosine Taylor polynomials through degree at least 40 with remainder bounded by (22/7)^{41}/41! plus argument uncertainty. Bound square roots by integer square roots with outward rounding. Predict 2⁻⁶⁴ arithmetic or finer suffices. Distinguish unresolved signs from verified failures.

Retain misses. A wrong gap identity, product recovery or classification withdraws the dependent all-state result. A false winding, missing mode, zero site or unproved regular edge withdraws the corresponding example. The finite tests alone say nothing about all real times. That part requires the analytic arguments.
