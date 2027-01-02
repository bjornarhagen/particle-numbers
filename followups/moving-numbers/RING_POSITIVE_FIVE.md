# Why five names stop working when every nonunit pair can return every name

Experimental proof · [Five-type example](RING_HIDDEN_FAMILY.md) · [Ten-type example](RING_POSITIVE.md) · [Verifier](ring_positive_five.py) · [Control](ring_positive_five_check.py)

With five names, strict positivity makes the entire table identifiable using **at most five particles per launch**. Here strict positivity means Tᵢⱼ(k) > 0 for every k whenever neither input is the identity E. We assume an associative, commutative stochastic table, the same named unit and the [controlled preparations, common rates, positive retention and exact time laws](RING_FOUR_SIGNATURES.md) of the earlier tests.

## What changes in the original example?

Keep E and Y fixed. Replace each Xᵢ basis vector by (1−ε)Xᵢ + ε(Y₊+Y₋)/2 and express all products in the new basis. Match labels in this new basis too. This changes which physical names count as matches. At ε = 1/10, 1/100 and 1/1000 all entries required to be positive are positive. Both original endpoints s = 0,1 still agree on the individual donor probabilities.

Now place [Y₊ Y₋][X₊][E] at three consecutive sites. The difference in the normalized shortest-history reading L between s = 1 and s = 0 is

    p ε(28−21ε)/(1600(1−ε)²).

This follows from the four-particle formula by substitution. At full retention the gap falls from about 0.0020 to 0.0000175 across the three examples. The control counts the histories directly. The proof below is general. It gives no uniform sample bound as probabilities approach zero.

## Measurements used in the proof

Write Dᵢⱼ = Tᵢⱼ(i)/(1+[i=j]) and bᵢ = Dᵢᵢ. The three-particle reading gives D after dividing by retention p. For any product W of m = 2 or 3 prepared names, we can also recover DW and DᵀW with m+2 particles.

Use the [middle stack calculation](RING_MIDDLE_STACK.md). In [z][W][z], W denotes the m inputs placed together. The term from one complete block has coefficient 2m Hₘ p on (DW)ᶻ, with H₂=1 and H₃=3. All other partitions use smaller block readings. In [W][z][E] subtract the reading with m units in the left stack. The crossing from the right cancels. The left stack must merge before leaving its site and contributes Hₘ p times the change in (DᵀW)ᶻ. Associativity makes the mixture independent of the internal ranking. The row for E gives half the E mass.

Suppose two tables agree on these observations. A mixed product already agrees on its two input coordinates, E and total mass. If only squares differ, put vᵢ = Tᵢᵢ−T′ᵢᵢ. For distinct nonunits x,y,z, subtraction of associativity gives

    Tₓᵧ(z) v_z = Tᵧz(x) v_x.

By positivity any nonzero square difference forces all to be proportional and nonzero. Each vanishes at its own coordinate and at E. A common direction would then vanish everywhere. Thus some mixed pair x,y must differ if the tables differ.

## An ideal in the unseen directions

Let z,w be the other two nonunits. The difference for x,y is a nonzero multiple of v = z−w, writing names for basis vectors. Both D and Dᵀ annihilate v. In particular all four mutual entries at z,w equal the same b. In the first algebra form the ideal K = Av, the span of v times any vector.

Both matrices also annihilate K. For a name t, subtract the readings of (xy)t. In the second mixture replace each t times a named input by its product under the first rule, which leaves the linear readings unchanged by the pair tests. The remaining difference is proportional to the reading of tv. Thus K lies in the three-dimensional space of nonunit differences. Multiplication Lᵢ by a name i satisfies, for h in K,

    (Lᵢh)ᵢ = bᵢ hᵢ,        trace Lₕ = Σᵢ bᵢ hᵢ.

Both follow by expanding the coordinate with Dh = 0 and restoring the missing half of each diagonal tie. The image of Lₕ lies in K, so its trace equals the restricted trace. Also

    (v²)z = Tww(z) > 0,     (v²)w = Tzz(w) > 0.

Hence v,v² are independent.

## The two dimensions left to check

**Dimension three.** K contains all nonunit differences. The nonunit block of D is constant, say b. All positive powers of Lₕ for h in K have zero trace by the trace formula, hence Lₕ is nilpotent. On K, (Lᵢ−Lⱼ)³=0 for any nonunits. For the j coordinate functional πⱼ, commutativity and πⱼLⱼ = bπⱼ give

    πⱼ(Lᵢ−bI)³ = πⱼ(Lᵢ−Lⱼ)³ = 0.

Thus Lᵢ has trace 3b on K. Its four-by-four nonunit block has trace 5b. The remaining quotient eigenvalue is 2b, the total nonunit output mass for every nonunit partner since this block preserves the zero-sum space. Yet Tᵢᵢ(i) alone takes 2b. Positivity excludes this case.

**Dimension two.** Put B = Lᵥ restricted to K. The basis v,Bv implies that every commuting operator there has the form aI+cB. Neither Lz nor Lw is scalar on K. For example if Lz=bI then (Lzv)w = (Lwv)w, contrary to (v²)w > 0. Therefore the z,w coordinate functionals are left eigenvectors of B. Their eigenvalues are (v²)z > 0 and −(v²)w < 0. Their sum is zero by the trace of B.

If x or y vanishes on all of K, then K is the full difference space on the other three nonunits. Their b values coincide, so trace B² = trace L_(v²) = 0, impossible for these two eigenvalues. Otherwise both x,y coordinates of v² are nonzero. The coordinate formula on v forces Lₓ and Lᵧ to be scalar on K. The z,w eigenvalues of multiplication define two multiplicative linear readings because Lᵣₛ = LᵣLₛ. Their difference vanishes on E,x,y and has opposite nonzero values of equal magnitude on z,w. Applied to xy it gives zero, so Tₓᵧ(z) = Tₓᵧ(w). The same proof in the second algebra gives the same equality there. Total mass then rules out the proposed difference.

The programs illustrate the loss of invisibility. The exclusion for all strictly positive tables is the algebraic argument above.
