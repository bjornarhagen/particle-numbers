# Reading a sequence of turns from weight alone

Experimental timing design · [Informed observer and lower bounds](RING_DIRECTION_WORD.md) · [Small-ring control](RING_DEADLINE_DESIGN.md) · [Verifier](ring_turn_windows.py) · [Control](ring_turn_windows_check.py)

For the two smallest delayed examples we can get close enough to the informed observer to give **finite upper and lower bounds**. The design trades time and space for fewer repeated preparations. No particle heading or label is observed. Each error is at most 1% in the idealized stochastic model.

| r | Particles | Necessary for any placement | Sufficient at rate 8 | Sufficient at rate 198 |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 2,757 | 42,000 | 22,000 |
| 3 | 5 | 1,756,062 | 66,500,000 | 28,200,000 |

The lower bounds allow adaptive decisions. The upper bounds use a fixed design and cap. The experiment can take 70,001 time units per launch on a 140,000-site ring. Counting launches alone leaves out most of this cost.

## What to measure

Set L = 10,000, circumference 14L, hop rate one, pair rate κ as in the table and full retention. Use Y₊ and Y₋ together at zero and put a particles at L and −2L for r = 2, or at L, 4L and 6L for r = 3. Give every particle an independent fair heading.

Require exactly one loss by time 1. Record the next r losses in windows centered on 1 + jL/2 with half-width 0.225L. Reject unlisted tuples. Each listed tuple represents one word of persistence P and reversal R.

| Word | Accepted window indices |
| --- | --- |
| P | (1,12) or (2,13) |
| R | (1,3) or (2,3) |
| PP | (1,4,6) or (8,10,13) |
| PR | (1,4,12) or (8,10,11) |
| RP | (8,9,12) or (1,9,11) |
| RR | (1,9,12) or (8,9,11) |

Write Pᵢ and Qᵢ for the word probabilities from the [enhanced observer](RING_DIRECTION_WORD.md), in table order for the chosen r. For r = 2 these are (7,2)/9 and (29,7)/36. For r = 3 they are (35,15,15,7)/72 and (839,361,361,167)/1728. Multiply Qᵢ/Pᵢ for each accepted trial. A rejection contributes a factor one and still counts against the cap. Decide for the second rule if the product is at least one.

## Why the decoding works

First consider an ideal comparison. Allow only the Y pair to react through time 1. The chance a of this early reaction is at least q(1−exp(−κ−2)) > q−0.0001, where q = κ/(κ+2). This counts only the first race. On acceptance X starts with a fresh fair heading.

Replace each remaining path by a line of speed one through its nominal starting site. Each opposite-heading pair meets at its oriented distance divided by two. Distances are distinct, less than the circumference, and measured in units L. At a meeting use the same reaction race with success chance q. A missed contact passes through. On success follow whichever of the two original lines has the output heading. The final heading is irrelevant.

The verifier enumerates every heading choice, skip and surviving line. Among 13 and 73 distinct loss tuples, respectively, each accepted tuple fixes all initial signs, has no skip and places all prefinal contacts on the X lineage. There are two initial heading assignments for each word out of 2^(r+1). Thus each word has unconditional probability θPᵢ or θQᵢ with

    θ = a (q/2)ʳ ≥ ρ = (q−0.0001)(q/2)ʳ.

## Discrete motion error

Through time 1 at most five rate-one hop clocks run. The chance of 125 or more hops is below exp(−115) by applying the exponential moment at 1. On the complement the only possible early contact is YY. For the next 70,000 time units, use independent rate-one Poisson lines, following a surviving parent's future hop clock by memorylessness. For any of up to four paths, the probability of a deviation above 2,000 in either direction at any time is at most 2 exp(−27). Apply the exponential martingale maximal bound at ±1/40. The exponent is at least

    50 − 70000 × (1/3200) × (120/119) > 27.

Here exp(x)−1−x ≤ (x²/2)/(1−|x|/3) follows term by term. Together with the initial offset each position stays within 0.2125L of its nominal line. Parallel lines cannot meet. Opposite paths have unit jumps and cannot cross without contact. Contact and separation or reaction occur within the corresponding disjoint 0.225L window. There is no second wraparound crossing before the end.

Couple races as they occur by memorylessness and complete the ideal races independently if coupling fails. We never condition the race law on future motion being good. A union bound gives disagreement below 2 × 10⁻¹¹ per trial.

## Error bounds

Under rule one let W be the square root of the decision factor, and under rule two its reciprocal. An error requires the product of W to reach at least one. Both W and its reciprocal are below two. The expected W in either case is at most

    B = 1 − ρ(1−A) + 10⁻¹⁰,

where A bounds Σ√(PᵢQᵢ) upwards. The small allowance covers discrete motion. The simple bound Bᴺ gives sufficient counts of 61,486 and 98,072,553 at rate eight or 32,444 and 41,766,313 at rate 198.

The smaller caps in the headline use the following refinement. Tilt each independent trial by W divided by its expectation. If S is the sum of log W, the error is bounded by Bᴺ times the tilted expectation of exp(−S) on S ≥ 0. Group P with R for r = 2. For r = 3 group PR and RP together against RR. Under the tilt, each unnormalized word mass differs from θ√(PᵢQᵢ) by less than 4 × 10⁻¹¹. The group has probability at least d and its smaller conditional fraction v lies between 0.18 and 0.22. The control checks d = 0.127, 0.026 at rate eight and 0.24, 0.061 at 198 in ascending r order.

The number K of grouped trials is at least 0.9Nd except with probability at most exp(−Nd/200) < 10⁻¹⁰ by the binomial lower-tail bound. Condition on group membership and all outcomes outside the group. S is now an affine function of a binomial count with parameters K,v. Its lattice spacing g satisfies 1−exp(−g) > 0.08 or 0.0043 respectively. Write x = Kv(1−v), at least 675 or 215,000.

The largest binomial atom is at most 0.41/√x here. By Fourier coefficient extraction it is bounded by the average of exp(−2x sin²(t/2)) over [−π,π]. On |t| ≤ 0.5 bound sin(|t|/2) below by (95/96)|t|/2. The integral contributes at most 96/(95√(2πx)). The remainder contributes at most exp(−0.12x). Summing a geometric series over S ≥ 0 gives a conditional expectation at most 0.41/(√x (1−exp(−g))) < 0.21. The control checks N(1−B)>3.1, so the error is below (0.21+10⁻¹⁰) exp(−3.1) < 0.01. These are calculated guarantees, not simulations of millions of launches.
