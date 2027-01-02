# When does the golden ratio enter the model?

Experimental probability calculation · [Second table](SIX_RECEIVER.md) · [Adverse schedules](UNORDERED_SIX.md) · [Verifier](random_orientation.py) · [Control](orientation_paths.py)

**The reciprocal golden ratio describes one extinction risk under fair choice of contact orientation.** It comes from the two possible jumps and their probabilities. It is neither an input to this experiment nor an explanation of the underlying table.

Permit only AB and BA contacts in the six-weight model. Ignore the inactive I,C output. At each contact choose AB independently with probability p. The changes in (a,b) are (+2,−1) or (−1,+2). The run stops as soon as either count reaches zero. This section uses event number as time.

## One coordinate is enough to see the constant

Continue tossing the coins even after the other population runs out. For the resulting single A walk, when p>1/3 and p<1, the chance of ever hitting zero from a is rᵃ. To see why, solve

    rᵃ = p r^(a+2) + (1−p) r^(a−1),
    p r³ − r + 1−p = (r−1)(p r²+p r+p−1) = 0.

The root in (0,1) is (√(4/p−3)−1)/2. Stop the bounded process r raised to the current A count at the first zero. Its expectation stays rᵃ at every finite step by this recurrence. On paths that never hit zero, the positive drift makes the count tend to infinity by the law of large numbers. Taking the bounded limit proves the formula.

At p=1/2 the root is (√5−1)/2. Changing p to 0.4 or 0.6 gives 0.822875656 or 0.457427108. For B use 1−p. If either coordinate has negative drift it hits zero almost surely. At zero drift stop at zero or first reaching a high level K. Exit occurs almost surely since long runs of identical steps have positive probability. The stopped count is bounded by K+1 with mean its starting value a, so the upper exit probability is at most a/K. Let K grow. Thus nontermination requires 1/3<p<2/3, and sufficiently large starts there have positive survival by the union bound.

## Both populations share the same coin

Their survivals cannot be multiplied. Count the still-live paths after 400 fair choices using integer multiplicities. From any survivor (i,j) the chance of a later exit is at most rⁱ+rʲ. Use 0.619 as a rational upper bound on r and subtract this bound from the live probability to get a lower endpoint. The upper endpoint is simply the live probability.

| Starting A, B | Probability of never stopping, outward bounds |
| --- | --- |
| 1, 1 | 0 |
| 1, 2 | 0.0985175525 to 0.0985175526 |
| 2, 2 | 0.2657419039 to 0.2657419040 |
| 3, 3 | 0.5314838079 to 0.5314838080 |
| 4, 4 | 0.7086450772 to 0.7086450773 |
| 8, 8 | 0.9574276248 to 0.9574276249 |

The control compares integer-path counting with literal table reactions on 8,188 short orientation histories. The ideal model admits unlimited production. Each contact increases a+b by one. A finite stock or a capacity limit changes the question. These are probabilities for an idealized event process, with no assertion about perpetual motion or physical universality.
