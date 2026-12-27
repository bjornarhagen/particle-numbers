# 197 · When an entire power of a prime behaves like a prime

**The closest pairs still have just three marks or three empty
slots at every length n=pᵉ for primes p≥23.** This includes 529
and 12,167 slots, the square and cube of 23. The exponent has no
upper limit. Repetition of a prime alone cannot explain why powers
of three [allow many other answers](../188-columns/).

The measurement is the [paired window average](../172-precision/)
through width floor(2n/3). Compare rings with different directed
triple counts by the largest absolute difference of these readings.
Treat rotations as the same and group each ring with its mirror.
For the lengths here, exactly two such pairs attain the smallest
positive distance. One uses

    {0, floor(n/3)−1, floor(2n/3)−1}

and its mirror. Exchange empty and marked positions in both rings
to get the other pair.

## Why the power of the prime matters

Encode the ring as a polynomial X(z) with coefficient one at marked
positions and zero elsewhere. Counting triples around the ring means
multiplying three such polynomials at z,w and 1/(zw), with powers
wrapping every n steps. From [178](../178-nearest/) we know exactly
how the product must change when reversing the ring.

Why should this give any information about a potentially huge
number of coefficients? In arithmetic modulo p,

    zⁿ−1 = (z−1)ⁿ

for n=pᵉ. So one expansion near 1 sees all n coefficients. Also,
moving every mark by the same number of steps leaves the triple
counts unchanged. We can use shifts to eliminate certain differences
between the example and an unknown closest ring. The [proof](PLAN.md)
splits according to the number of marks.

### A multiple of p marks cannot work

In this case X(1)=0 modulo p. The known change under reflection
forces the expansion in three linked variables to satisfy the
same coefficient relations along three different lines. By order
six in the normalized series this already fails. The two columns
below would have to be proportional. The entries use the notation
of the [first case](PLAN.md#first-case-the-mark-count-is-divisible-by-p).

| Direction | Sixth coefficient of Z | Ninth power sum divided by ijk |
| --- | ---: | ---: |
| 1,1,−2 | −13263743/1512000 | 255 |
| 1,2,−3 | −166190587/1512000 | 3195 |

Their determinant is **28/45**. It cannot be zero modulo any prime
in scope. This one comparison suffices. All twelve [determinants](obstructions.csv)
together have numerators with greatest common divisor one.
The negative control uses a series formed from odd powers that
satisfies the proposed relations. Its twelve determinants all vanish.

### Every other mark count allows a starting comparison

Divide by the number of marks modulo p. The first few powers of
the slot numbers must now agree on average with the three-mark
example or its mirror, after translating. Here the
[certificate in 180](../180-witness/certificate.csv) applies
because this step allows repeated residues. It starts the comparison
through degree p−5, still far short of what we might need.

Suppose the first disagreement is at degree d. Odd d can be
removed by another shift. Even d can survive a first comparison
only if d+1 is a power of p. This leaves d=22 as an actual candidate
at 529 slots. Its binomial test passes. A second test that uses
another eight degrees gives the impossible requirement **−45=0**
modulo p. The same contradiction rules out every d+1<n in this
remaining family.

At d=n−1 the comparison stops. This last degree corresponds to
adding a constant to **every** coefficient. Since our ring is
binary and the multiplier of the example is nonzero, that leaves
only the example or its complement after matching orientation.

## Independent checks and scope

* [powers.py](powers.py) computes the slope U by a quotient of
  hyperbolic cosines. It squares the odd part of the triple product
  to obtain the direction equations and uses the inverse series of
  sinh. [check.py](check.py) instead takes a logarithmic derivative
  and solves the equations by applying the forward series for sinh².
* The [small prime comparisons](small.csv) show which divisions and
  degree ranges are justified here. A blank means the check was
  skipped. Some individual tests work at smaller primes. This
  argument uses p≥23 for the complete set. The [prime-only result](../180-witness/)
  already covers p=7 through 19 at exponent one.
* The [controls](controls.csv) compare all mixed coefficients in
  the even-degree step at 23² and 29². The last two columns give
  coefficient mismatches and whether the proportionality holds.
  A zero proportionality factor fails even if no coefficient
  mismatches. The low control d=4 passes. We also checked the
  shifted example, its complement and the constant offset at both
  squares and cubes.
* Run `python run.py 197` to regenerate and
  `python -B experiments/197-powers/check.py --details` to check.
  The inherited integer certificate is tested with
  `python -B experiments/180-witness/check.py --details`.

The conclusion concerns the best hidden nonzero change in triple
counts under this measurement. It says nothing by itself about
which launch will produce a lasting turn.
