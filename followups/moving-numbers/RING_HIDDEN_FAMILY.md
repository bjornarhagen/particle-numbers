# Five kinds of one can hide an entire family of products

Experimental · [What four lights reveal](RING_FOUR_SIGNATURES.md) · [Verifier](ring_hidden_family.py) · [Control](ring_hidden_family_check.py)

**Five is the smallest number of named light types for which two different commutative, associative stochastic tables with the same known identity can give exactly the same weight histories at every packet size.** This remains possible with mixing. Assume common positive heading retention, the same label-independent motion and contact rates, controlled starting labels and sites, and the weight-only observation model of the four-light calculation.

Here every contact returns one light. Each table entry gives its probability distribution. Associativity means that either bracketing of three inputs has the same distribution, equivalently that the bilinear product on mixtures is associative. It does not require two independent samples to agree. In packet arithmetic, pooling adds the counts and one output per cross-pair multiplies the counts. The ordinary count reading is built into this construction.

## The example

Use the identity E and four more labels X₊, X₋, Y₊, Y₋ in that order. Each row below lists masses in order E, X₊, X₋, Y₊, Y₋. **Divide by 240**. Use i,j equal to +1 or −1 and extend by commutativity.

    Xᵢ Xⱼ   (40, 0, 0, 100, 100)
    Xᵢ Yⱼ   (20, 60−24i, 60+24i, 50, 50)
    Yᵢ Yⱼ   (34, 42+12sij, 42−12sij, 61−24(i+j), 61+24(i+j))

Every s from −7/2 to 7/2 gives nonnegative masses summing to 240. Every non-unit label paired with a suitable Y can produce every type across its possible partners. The unit already reaches all labels. The verifier checks all 625 associativity coordinates at four values of s. Each is polynomial of degree at most two, so three distinct exact checks suffice throughout the interval. The control checks that the multiplication matrices commute, an equivalent test here.

Take s = 0 and s = 1. The X types form the only pair of distinct labels having identical squares. Their set is therefore preserved by any renaming, and the identity must stay fixed. Products of two Y types split their X mass evenly in one table and unevenly in the other. More generally the magnitude of the split distinguishes different absolute values of s.

## A coupling for any number of particles

Treat the X labels as a single class and keep each other label separate. For any pair of input classes, the probabilities of the output classes are fixed. So are the probabilities of donation by each particular parent. For example Xᵢ with Yⱼ keeps the X direction with probability 36p/240, whichever X it is. Two X inputs never produce an X.

A donation determines the output class. Subtract its mass to obtain the remaining class distribution for a fresh heading. Thus both tables can draw the same donor or the same fresh class, then use the same headings, hops and reaction clocks. This preserves the classes at every step even if the exact output names differ. Hence all weight histories agree, including experiments with known initial labels, varied site assignments and stopping based on past weight. An instrument that conditions later motion on exact hidden output names would change the experiment.

## Why fewer types cannot do this

The [three- and four-light readings](RING_FOUR_SIGNATURES.md) determine p, both directed donation probabilities d and the unit output probability G for every pair. With up to three types these entries and normalization determine the table. For four types E,x,y,z they already determine every off-diagonal row.

Suppose xx differs between two such tables. Write vₓ for its difference vector. It must be a nonzero multiple of y−z, using labels for basis vectors. Define vᵧ and v_z analogously. Subtract the two associativity equations (xy)z = x(yz).

    Txy(z) v_z = Tyz(x) vₓ.

The directions x−y and y−z are independent, so Tyz(x) = 0. The E coordinates of (xx)u = x(xu) for u = y,z give Gyy = Gyz = Gzz = b since the right sides agree and the left differences are vₓ paired with the unit-return column for u.

Equality of M(x,x,u) gives d(y,u) = d(z,u). Hence put

    a = Tyy(y)/2 = Tyz(z),   c = Tzz(z)/2 = Tyz(y).

Now 1−b = a+c and both 2a and 2c are at most 1−b. So a = c and the products must be

    yy = bE + 2ay,   zz = bE + 2az,   yz = bE + a(y+z).

The z coordinate of (yy)z = y(yz) requires b+2a² = a². This contradicts nonnegativity and b+2a = 1. Thus even the diagonal rows agree. The lower bound did not need mixing.

This threshold concerns **the number of types**, not the number of particles in a launch. It concerns this observation model only.
