# 100 · A longer memory can erase a difference

**Two 27-slot patterns give exactly the same cubic average for the first six ticks. They separate at tick 7 and tie again at tick 27 for every gain between zero and one.** Measuring the entire gain curve after a lap cannot recover what the shorter reading saw.

We can classify when this device distinguishes **every** binary mask up to rotation. The ring size n ≥ 2 is known. Keep the direction around the ring and include the empty and full masks.

| Ring size | Can the complete-lap curve distinguish all rotation classes? | Reason |
| --- | --- | --- |
| Odd prime or product of two odd primes, including squares | Yes | Selected Fourier products and the count suffice |
| Odd with at least three prime factors counted with repetition | No | An explicit family ties even with different three-point counts |
| Even, 2 through 10 | Yes | Finite enumeration |
| Even, 12 and above | No | Known examples already tie on every three-point count |

The odd result addresses the first two rows. The even result is a separate corollary below. The device in [99](../99-memory-ring/) starts every slot at zero and updates all slots together.

    y_i(t+1) = x_i + r y_{i−1}(t)          0 < r < 1
    U_t = 1 + r + … + r^(t−1)
    P_t(r) = Σ_i y_i(t)³
    reading = P_t(r) / (n U_t³)

Here x is the unchanged binary input. The signal reaches one extra slot per tick. We compare the **raw, uncentered** cubic reading. Equality as a curve means equality of every integer coefficient of P_t. It is also equivalent to equality at a single exactly known transcendental gain such as 1/e, by the [transcendence of e](https://web.math.utk.edu/~afreire/m400su06/transcendence%20of%20e.pdf). The classification makes no general guarantee at a single rational gain or at finite precision.

## A six-mark example

Both masks contain 0, 6 and 12. Move the other three marks as a group.

| | All marked slots | Starts of a marked triple with offsets 0, 4, 6 |
| --- | --- | --- |
| X | 0, 1, 6, 10, 12, 19 | 6 |
| Y | 0, 6, 7, 12, 16, 25 | None |

No rotation or reflection relates them. Their pair counts match at every separation. A seven-slot window first fits two of the shared marks. In X the window from 6 to 12 includes the additional mark 10. In Y neither 0 to 6 nor 6 to 12 includes a mark four slots past the start. All other contributions to the difference cancel. The three participating delays are 6, 2 and 0, in six possible orders. Hence

    P_{7,X}(r) − P_{7,Y}(r) = 6r⁸.

At r = 1/2 the normalized difference is about 0.00011109. Among the first 27 ticks the entire curves tie at 1–6, 9, 18, 26 and 27. All subsequent **complete** laps repeat the same normalized reading as tick 27. Intermediate ticks can separate the masks.

### Why the full lap loses it

The following computation works on any ring of length 9ℓ with ℓ ≥ 3. Keep the same shared marks A = {0,6,12}. Fill column 1 modulo 9 in X and column 7 modulo 9 in Y. Write a_i for the unnormalized steady response to A and D_i for the difference of the steady responses to the two columns. After a lap every memory is its steady value times 1−rⁿ, by summing the repeated geometric series.

Expand the difference of the two sums of cubes. The column-only terms cancel by translation. Terms involving just one a_i cancel too. Summing the input A over positions in each column modulo 9 puts one mark in each of columns 0, 3, 6. This column array has period three, which its filtered response keeps. The other two responses differ by a translation of six slots. The only remaining difference is 3 Σ_i a_i² D_i.

Squaring the update for a shows that a² is itself a memory with gain r². Its only inputs are 2a_j−1 at the three shared marks j. Consequently

    Σ_i a_i² D_i = Σ_{j in A} (2a_j−1) W_j
    W_j = Σ_{k≥0} r^(2k) D_{j+k}.

For [d]₉ the remainder from 0 to 8, D_i = (r^([i−1]₉) − r^([i−7]₉))/(1−r⁹). Summing the nine-term period in W gives

    (W₀, W₆, W₁₂) = r²(1−r⁶)/(1−r¹⁸) · (r⁶, −1−r⁶, 1).

The three weights sum to zero. They also cancel against the a values because a₆ = 1 + r⁶a₀ and a₁₂ = 1 + r⁶a₆. That is the exact cancellation behind the full-lap tie. It concerns this particular way of averaging. For example the individual triple count above still gives the distinction.

## Why the odd classification holds

**One or two prime factors.** As shown in [99's pole calculation](../99-memory-ring/PLAN.md), the complete raw curve gives the mean and the Fourier products F(k)² F(−2k). Here F uses the convention in [97](../97-bispectrum/). At odd sizes doubling preserves the order of the exponential. Within each group of frequencies of a given order, the [substitution argument](../97-bispectrum/README.md#proof-for-the-global-reading) fixes the coefficients up to a single translation. Different groups could still have different translations.

At a prime there is only one nonzero-frequency group. At p², align the order-p² group. What remains of the difference has period p, so it is constant in each column of slots with a given remainder modulo p. A binary column can change only from full to empty or vice versa. Column sums agree modulo p. The order-p group together with the mean says the column sums are also cyclic translates. A nonzero shift cycles through all p columns. If even one is partly filled, the sums must all be equal and no column can change. If every column is full or empty, matching their sums by a shift matches the masks.

At pq for distinct odd primes, draw a p by q array indexed by the two remainders of each slot. Align the order-pq group. With those mixed frequencies gone, the difference is a row function plus a column function. Its row sums are all congruent modulo q because two rows differ by a constant integer across q entries. Their common residue is zero since they sum to zero and p is coprime to q. The order-p group gives the same shift test on row sums as before. Repeat for columns. A full-or-empty arrangement along either axis gives a translated copy immediately. Otherwise the row and column sums agree without shifting. The only row-plus-column function with all these sums zero is zero.

**Three or more prime factors.** Group them as n = pqℓ where p,q,ℓ are any odd integers at least three. Write m = pq. Mark the q positions 0, 2p, …, 2p(q−1) in both masks. For the extra marks repeat a pattern B of period m. In each even block of p slots from block 0 through q−3, fill offsets 1 through p−1. In block q−2 fill the odd offsets only. Leave block q−1 empty. Use B in X and shift B forward by p in Y.

Every column modulo m that contains a shared mark contains exactly one. The other occupied columns are full. Any matching translation would have to preserve the shared progression, whose uniquely longest gap fixes its position. The masks have different counts at offsets 0, 2 and 2p. Through tick 2p the readings tie. At tick 2p+1 their numerator difference is the strictly positive sum

    6 Σ_{j=2,4,…,2p−2} r^(4p−j).

At the full lap the same weighted cancellation as in the six-mark example applies. The [coefficient proof](PLAN.md#counterexamples-with-three-or-more-factors) derives the weights for arbitrary q and verifies the cancellation term by term. This includes odd prime cubes such as 27 and 125. The full three-point counts still determine every mask at those sizes by [Keleti and Kolountzakis, Corollary 1.1](https://eigen-space.org/ps/three.pdf#page=5). Compressing the counts into this cubic average loses some of those distinctions.

## Separate corollary for even sizes

At sizes 2, 4, 6, 8 and 10 the independent finite check distinguishes 3, 6, 14, 36 and 108 rotation classes respectively, including the two constants. The check packs the polynomial coefficients in base 1,024. Each coefficient counts at most n³ choices of a slot and two delays, since the total degree fixes the third. Thus these small checks have no digit carries.

For every even n ≥ 12, [Keleti and Kolountzakis, Theorem 2.22](https://eigen-space.org/ps/three.pdf#page=12) construct two subsets of the cyclic group which differ up to translation but have identical three-point counts T(a,b), including repeated offsets. Expanding the cube gives

    P_t(r) = Σ_{0≤u,v,w<t} r^(u+v+w) T(u−v,u−w).

Their pairs of masks therefore tie at **every tick** and every gain. This is a deduction from the published theorem. We make no claim of priority for the arguments in this study.

## What the finite checks found

The [plan](PLAN.md) records the earlier searches, including the 27-slot example, checks on small even rings and some of the progressions used in the proof. The following counts test the arguments on specified inputs. The proofs above carry the conclusions to other sizes.

**Positive cases.** For each mask, count marked triples (a,b,c) by the remainder of a+b−2c modulo n. The Fourier transform of these integer counts gives all the products F(k)² F(−2k) up to normalization. The counts also sum to the cube of the number of marks. [The exhaustive rows](columns.csv) include the constant masks.

| Slots | Rotation classes | Distinct mark counts | Distinct lists of triple counts by remainder |
| ---: | ---: | ---: | ---: |
| 3 | 4 | 4 | 4 |
| 5 | 8 | 6 | 8 |
| 9 | 60 | 10 | 60 |
| 15 | 2,192 | 16 | 2,192 |

The other rows test selected masks on 25, 35 and 49 slots. Unions of full columns modulo 5 or 7 gave 8 or 20 rotation classes respectively. A singleton at 0 plus any union of the other columns gave 16 or 64. Within each test all classes separated.

[99's full-lap raw cube at 1/e](../99-memory-ring/classes.csv) omits the two constants. It separates all 58 and 2,190 remaining classes at sizes 9 and 15. At even sizes 4, 6, 8 and 10 the corresponding counts are 4, 12, 34 and 106. At 12, 14, 16 and 18 it loses 1, 1, 8 and 7 distinctions respectively. At 16 it gives 4,106 different curves for 4,114 classes, while the complete three-point counts give 4,110 different portraits. A tie in the cube can have more than one cause.

**Counterexamples and controls.** We took every ordered choice of p, q, ℓ from 3, 5 and 7, allowing repeats. Each main family contains q masks with the same A and shifts of B by 0, p, …, (q−1)p. The designated pair uses the first two shifts. The sparse families use just columns 1 and 7 modulo 9. We tried two changes to the shared marks of each main family. All [84 families](witnesses.csv) kept equal pair counts and equal diagonal Fourier products within each family. Every designated pair differed even after allowing rotations and reflections.

| Shared marks or change | Families | Designated pairs tied at tick n | Distinct curves at tick n per family |
| --- | ---: | ---: | ---: |
| Main progression | 27 | 27 | q−1 |
| Sparse example, n = 27, 45 or 63 | 3 | 3 | 1 |
| Move the mark at 2p forward by pq | 27 | 0 | q |
| Reduce the spacing from 2p to p | 27 | 0 | q |

The 30 designated pairs in the first two rows all first separated at tick 2p+1 with the predicted polynomial. Their **last difference within the first lap was at tick n−2**. At that tick every member of each family was still distinguishable. At ticks n−1 and n the designated pair merged. In each main family the first tick separating all q members ranged from 7 to 23 across the tests.

Both controls broke the full-lap tie in **all 54 trials**. Moving one mark also erased the difference in T(2,2p) in the nine cases with q = 3 and reversed it from +1 to −1 in the other 18. Reducing the spacing kept that difference at +1 in all 27. A single three-point count can therefore miss a change that the cube sees.

For each tick we also measured how many independent directions separate the polynomial coefficient vectors. This is the rank after subtracting the first vector from all the others. In every one of the [10,260 rows](prefixes.csv) this rank was the number of distinct curves minus one, the largest possible for that count. Only the three sparse families lost **all** their earlier distinctions at a complete lap.

### What one gain can see

At r = 1/2 the designated pairs gave the same 819 ties and 9,441 differences as the full curves. This check covers just that pair in each family. The normalized difference changed sign at least once in every main, sparse and reduced-spacing family, and in none of the moved-mark families. For example, the 27-slot reduced-spacing pair (id 2) went from +0.0010535 at tick 4 to −0.0003655 at tick 27.

The 343-slot main family (id 78) shows how fragile exact distinctions can be. Its designated pair differed by +4.45 × 10⁻⁸ at tick 15. At tick 23 all seven curves separated. By tick 341 the pair still differed, by just −1.19 × 10⁻¹⁰⁹. At 342 and 343 the difference was exactly zero. We subtract the integer numerators before dividing. A sensor that rounds the two readings separately could lose the distinction much sooner.

## Why the last two ticks agree

**Post-run observation and proof.** The loss at n−1 led us to ask why the last two ticks always agreed about ties in these families. For any two binary masks with the same pair counts, n ≥ 4 and any fixed 0 < r < 1, the gaps at ticks n−1 and n have the same sign and vanish together. The normalized gaps also have this property because the divisors are positive.

Write Δ for the difference between two masks. For now assume only equal mark counts. Set

    C_j = Σ_i x_i x_{i+j}             Z_i = y_i(n)         c = 1−rⁿ
    A = Σ_i x_{i+1} Z_i²             B = Σ_i x_{i+1} Z_i = Σ_{j=1}^n C_j r^(j−1).

Here A and B are sums local to this proof. The term at j = n in ΔB vanishes by equal mark counts. Directly from the last tap,

    Z_{i+1} = r Z_i + c x_{i+1}      y_i(n−1) = Z_i − r^(n−1) x_{i+1}.

Cube both expressions, sum over i and take differences. Use x² = x³ = x to get

    (1−r³) ΔP_n = 3r²c ΔA + 3r c² ΔB
    ΔP_{n−1} = ΔP_n − 3r^(n−1) ΔA + 3r^(2n−2) ΔB.

Eliminating ΔA gives the identity

    ΔP_{n−1} = [(1−r^(n−3))/(1−rⁿ)] ΔP_n + 3r^(n−2) ΔB.

For matching pairs ΔB = 0, leaving a positive multiplier.

**Further post-run deduction.** At the level of entire curves, for n ≥ 4, equality at tick n−1 is equivalent to equality at tick n **and** agreement of all pair counts. To prove the new direction, suppose ΔP_{n−1} vanishes identically. The first three coefficients of P_{n−1} are the mark count, 3C₁ and 3(C₁+C₂). The mark counts agree and ΔC₁ = ΔC₂ = 0. Pair symmetry C_{n−j} = C_j then gives degree at most n−4 for ΔB.

Multiply the identity by 1−rⁿ. The common polynomial factor of 1−rⁿ and 1−r^(n−3) is 1−rᵍ up to sign, where g = gcd(n,3). Cancelling it leaves

    D = (1−r^(n−3))/(1−rᵍ)

as a divisor of ΔB, since D is coprime to r and to (1−rⁿ)/(1−rᵍ). Write ΔB = D H. Then H has degree at most g−1 ≤ 2, and its first two coefficients vanish because D(0) = 1. Also ΔB(1) = 0 because the pair counts sum to the square of the mark count. Since D(1) > 0, H(1) = 0. Even when 3 divides n, this rules out the only possible remaining term, a multiple of r². Thus ΔB vanishes identically, so all pair counts agree and ΔP_n vanishes too. The argument includes n = 4 and 6 with D = 1 and n = 5 with D = 1+r. At n = 2 and 3 the mark count alone identifies the rotation class.

For odd n the [pole argument in 99](../99-memory-ring/PLAN.md#why-this-might-work) already gives the pair counts from the full curve, via the squared Fourier magnitudes. Thus for odd n ≥ 5 the complete curves at the last two ticks distinguish **exactly the same classes**. The converse proof uses polynomial equality. It gives no such implication from a tie at one arbitrary rational gain.

## Reproduce the checks

Run `python run.py 100` to regenerate the three tables. Run `python -B experiments/100-obstructions/check.py` to check the saved data.

The driver builds integer coefficients by separating terms with a zero delay from terms where all delays advance. It computes exact ranks by integer elimination on the matrix of dot products of the differences. The initial dot products fit in signed 64-bit integers since (3n−2)n⁶ < 2⁶³ for n ≤ 343. The checker independently adds each oldest tap, checks the designated full-lap pair by cubing packed integers, and updates the half-gain memories directly. It compares the exact ranks with a numerical singular-value calculation. These tests concern a fixed mask, a prescribed linear memory and a cubic average. They supply no autonomous counting mechanism.
