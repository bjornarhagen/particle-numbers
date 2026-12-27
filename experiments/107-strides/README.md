# 107 · A zeta connection in the time to tell two rings apart

**Changing the stride of a memory probe makes the waiting time depend on which slots it revisits.** On the original 27 slots, six strides needed three jumps to distinguish the two inputs, six needed four jumps, six needed six jumps and nine stayed blind forever. The six jumps include the familiar [seven-slot example](../102-windows/), since the first reading comes before any jump.

The average waiting time across all strides gives an exact reformulation of the [Riemann hypothesis](https://dlmf.nist.gov/25.10). The reason is the arithmetic of return periods. **Counting which probes succeeded removes the connection. Stopping one jump sooner puts it back.** This dependence on the measurement matters when interpreting patterns involving primes.

## What we measured

Place two sets of marks on a 27-slot ring.

    X = {0,1,6,10,12,19}
    Y = {0,6,7,12,16,25}

Stretch the ring by d, multiplying each position by d and leaving the new slots empty. For a stride m, every slot starts at zero. Each tick it takes its fixed input bit plus half the last reading from m slots back. Compare the sums of cubes around the two rings. Try every stride from 0 to 27d−1, including the stationary one. Stop at the first unequal sum or at 6d jumps. This deadline catches every distinction that can occur.

| Stretch d | Strides | Visible by 6d jumps | Visible one jump earlier | Mean wait W(d), jumps |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 27 | 18 | 12 | 4.889 |
| 2 | 54 | 36 | 30 | 8.333 |
| 3 | 81 | 72 | 54 | 11.630 |
| 9 | 243 | 234 | 180 | 31.210 |
| 27 | 729 | 720 | 558 | 89.737 |
| 81 | 2,187 | 2,178 | 1,692 | 265.246 |
| 137 | 3,699 | 2,466 | 1,650 | 666.910 |

The [full table](controls.csv) has 29 stretched sizes. Of 17,172 strides, 13,572 could distinguish the two inputs. Half retention and equal weights gave the same first delays at every stride. Cutting one jump lost 3,066 distinctions. The average charges the full waiting time to every blind stride.

## Why those times?

All marks lie at multiples of d. Set g = gcd(m,d), h = d/g and b = m/g. After visiting a position that could carry a mark, a path must take exactly h jumps to reach another such position, possibly the same one. Those jumps move by b on the underlying 27-slot ring.

* If b is divisible by three, the shared marks at 0, 6 and 12 can never meet the other three along the path. Those other marks just shift together by six. Counting every starting slot gives identical word counts for all times.
* Otherwise, relabel the original ring by the inverse of b modulo 27. The six residue classes of this inverse modulo nine give the three base delays from [102](../102-windows/controls.csv), each in two orientations. The stretched delay is 3h, 4h or 6h. At that moment only one alignment reaches the necessary span. Its extra marked triple contributes a single signed term ±6r^e at retention r. The exponent e scales by h. The [plan](PLAN.md) derives the table of exponents.

For example, on 81 slots (d = 3), stride two needs three jumps per eligible tap. Its inverse modulo nine is five, or −4, so the base delay is three. The result is nine jumps. Stride three reaches an eligible tap every jump and needs six jumps. A greater numerical stride can therefore give a shorter or a longer wait.

For each divisor h of d the successful strides correspond exactly to the residues coprime to 27h. Their count is Euler's totient φ(27h). The three delays occur equally often among them, so their mean is 13h/3. Thus the number visible C, sum of their delays D and overall mean W satisfy

    C(d) = Σ_{h|d} φ(27h)
    D(d) = (13/3) Σ_{h|d} h φ(27h)
    W(d) = [D(d) + 6d (27d − C(d))]/(27d).

If d = 3^a q with q coprime to three, exactly 9q strides stay blind. This explains the two-thirds visibility at d = 137. Every d coprime to three gives the same fraction, including 4, 10 and 20.

## Where the zeros enter

Use a Dirichlet series to combine the readings at different sizes. For each statistic A put F_A(s) = Σ_{d≥1} A(d) d^(−s). The [standard totient series](https://dlmf.nist.gov/27.4#E6) contains a reciprocal zeta factor. In C, summing over divisors introduces a factor ζ(s) that cancels it. In D, weighting by the delay h shifts the argument in one factor. The cancellation fails. The [derivation](PLAN.md) gives

    F_C(s) = 18 ζ(s−1)/(1−3^(−s))
    F_W(s) = ζ(s−1)/(1−3^(−s)) · [2−6·3^(−s) + (26/9) ζ(s+1)/ζ(s)].

These sums converge absolutely for Re s > 2. The right sides define their [meromorphic continuations](https://dlmf.nist.gov/25.2) beyond that region. A pole is a singularity where the magnitude diverges. In the open strip 0 < Re s < 1, F_C has none. There, ζ(s−1) and ζ(s+1) are both finite and [nonzero](https://dlmf.nist.gov/25.10), and 1−3^(−s) cannot vanish. At a zero of ζ(s) of order k the reciprocal term in F_W therefore has a pole of order k. The other terms are analytic there and cannot remove it. These are all the poles in this strip.

Consequently **RH is equivalent to every pole of the continued mean-wait series in that strip having real part 1/2**. The unaveraged sum D gives the corresponding poles shifted one unit to the right. The argument transfers the unknown locations of the zeros to another function. It provides no new bound on their locations. A finite list of actual ring measurements cannot by itself reveal such a pole.

### A one-jump change

The [planned cutoff check](PLAN.md) predicted exactly φ(27d)/3 fewer detected strides when stopping one jump sooner. They are the ones with h = d and base delay six. Every measured count passed. An additional deduction during review is that the new count series equals

    F_C(s) − 6 ζ(s−1)/[(1−3^(−s)) ζ(s)].

The detector now admits the same critical-strip poles as the mean wait. Conversely, lengthening the original waiting deadline from 6d to Kd for any fixed integer K ≥ 6 changes W only by (K−6)(d−C(d)/27). This adds no pole in the strip.

## Controls that change the geometry

* **Mirror triangles.** Stretch {0,1,3} and {0,2,3} instead. The 18 unit strides of the basic ring now average 188/18 jumps among visible cases. These new lengths change the constant 13/3 in D, preserving the reciprocal zeta term. At half retention 1,602 of 2,106 strides across twelve sizes succeeded. At equal weights **none** succeeded. Reflection gives every window its reverse, which equal weights cannot tell apart.
* **Repeated copies.** Tile the original pair d times instead of stretching it. Each base reading repeats d times. There are 18d successful strides. The mean wait is now 2d+26/9, so its series is 2ζ(s−1)+(26/9)ζ(s). It has no poles in the open strip. All twelve sizes passed.

## Reproduce

Run `python run.py 107` to regenerate the tables or `python -B experiments/107-strides/check.py` to check the saved ones. The [driver](strides.py) walks stride cycles and counts triples. The [checker](check.py) grows the memory one tap at a time using exact integers. It checked **21,384 strides**, the coefficient identities through size parameter 24, and all twelve numerical bounds in [series.csv](series.csv). These bounds compare partial sums with formulas at real s = 4, 5, 6 and 7, within absolute convergence.

[delays.csv](delays.csv) groups the first delays by the terms of the first unequal cubic polynomial. Each entry `e=c` denotes c times r^e. A delay of zero with an empty list denotes no distinction. In [controls.csv](controls.csv), `wait_num` and `wait_den` give the exact mean as a fraction. `cut` counts half-gain detections one jump before the stated deadline. `equal` counts equal-weight detections at the full deadline. The direct test assumes exact comparisons and a specified input. It makes no prediction of wave resonances or winding.
