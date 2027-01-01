# How many ordinary views can one packet have?

Experimental · [One view](PACKET_VIEWS.md) · [Two channels](twin_views.py) · [Matrix checks](twin_matrix.py) · [Slope](TWIN_SLOPE.md)

**One change to the internal shear gives a system with no real arithmetic view, exactly one, or two.** An ordinary view here means a single nonzero real function of the finished packet that respects both addition and multiplication on every preparation. The extra coordinate does not by itself choose a number system.

## The changed device

In the [transport model](PACKET_SHEAR.md) give each packet two horizontal and two vertical coordinates. Call the two horizontal coordinates U=(s,t), the two vertical coordinates V, and the observed mean of V the pair (a,p). Use unit mass, a fixed centered blank, and the same timing and track construction. At each longitudinal cross section the driver supplies its two local vertical moments (b,q). In the receiving internal space use one of these vector fields, multiplied as before by the relative speed two.

* Horizontal shift has U̇=(b,q) and V̇=0.
* Vertical shift has U̇=0 and V̇=(b,q).
* Shear has U̇=0 and V̇=(bs+kqt, qs+(b+ℓq)t).

The coefficients k and ℓ are fixed properties of the shear. The flow preserves four-dimensional volume by the triangular translation form. Each field depends linearly on the local driver pair. Complete crossings therefore insert the integrated pair along every ray. Translation followed by shear, starting from a centered blank, gives

    (a,p) × (b,q) = (ab+k pq, aq+bp+ℓ pq).

Two vertical shifts give componentwise addition. A finished pair drives later gates in its existing shape. The two moment channels and the cross terms are supplied by design.

## Why just two parameters?

Suppose the observed state is a pair with ordinary vector addition and a real bilinear product with two-sided unit (1,0). Use e=(0,1). The sole unspecified product on the basis is e²=k+ℓe. Bilinearity gives the displayed rule. It is associative and commutative, as seen by reducing polynomials in e modulo e²−ℓe−k. The independent matrix check uses its action by multiplication on the two basis vectors.

Any arithmetic view factors through the pair of means. Adding a fixed driver to two packets with equal means produces the identical new packet, so cancellation forces equal readings. The restriction to real scalars must be the identity by the [order argument](PACKET_VIEWS.md). Therefore the function has the form a+rp and its only constraint is

    r² = k+ℓr.

Every real solution works. Completing the square with e−ℓ/2 shows why the discriminant D=ℓ²+4k is decisive. These are the familiar two-dimensional real algebras, discussed for example in [Durakovic, section 5.3](https://www.imperial.ac.uk/media/imperial-college/research-centres-and-groups/theoretical-physics/msc/dissertations/2013/Amel-Durakovic-Dissertation.pdf#page=26).

| Rule | Example | Nonzero real arithmetic views |
|---|---|---|
| D<0 | e²=−1, complex numbers | None |
| D=0 | e²=0, dual numbers | One, a in the example |
| D>0 | e²=1, split-complex numbers | Two, a+p and a−p in the example |

For the same inputs (2,1) and (3,−1), the three examples give (7,1), (6,1) and (5,1). In the split case a+p gives 3×2=6 while a−p gives 1×4=4. Both are valid ordinary readings of that single output. They were already different readings of the inputs.

## What would force the middle case?

For the first coordinate itself to be ordinary we need k=0. For the second coordinate to admit an independent change of scale (a,p)↦(a,2p) as a symmetry of multiplication, apply it to e². The two sides give (k,2ℓ) and (4k,4ℓ). Thus k=ℓ=0 is forced and is sufficient. This is an imposed symmetry, testable by changing the scale of the entire auxiliary preparation without retuning the gate.

The one-view boundary is fragile under unrestricted changes of the shear. With ℓ=0, a small positive k splits the real view in two, while a negative k removes both. Only the sign of D survives general changes of the auxiliary basis. Numerical values of the parameters need a unit convention. The tests check 3,125 transported products and 3,969 independent matrix products. They do not identify any constants of nature.
