# 296 · Can random viewing points help?

Use the pure winding of [291](../291-eyes/). The direction at position
x is nx modulo one turn. Give the observer only chosen positions and
reported directions, with a calibrated origin. The integer n≥2 is
hidden. Allow a probability of error for each n.

**Predictions.** No fixed budget of point readings beats guessing by
a fixed positive margin on every n under independent uniform direction
errors of fixed positive width. This includes observers who choose
new points according to previous results and private random draws.
Allow the budget to grow with the hidden number and a sequential
procedure recovers the entire count with high probability.

## Balanced test with random points

Draw m positions x independently and uniformly around the circle.
Report y=nx+error modulo one in each coordinate. Errors are independent
uniform on [−ε,ε], 0<ε<1/2, independent of x. For each n let fₙ
be the joint density of x,y. It equals 1/v on its allowed region
and zero outside, where v=(2ε)ᵐ. Thus

    ∫ fₙ² = 1/v,       ∫ fₙ fₖ = 1     for n≠k.

For the second identity generate a report under n. The difference
(n−k)x is uniform modulo one and independent of the error. Thus
the chance of fitting k too is v.

Use N distinct primes and N distinct composites. Choose uniformly
within each class, giving the classes equal probability. Write P
and C for the two averaged densities. Then

    ∫(P−C)² = 2(1/v−1)/N,
    best success = 1/2 + ∫|P−C|/4 ≤ 1/2 + √((1/v−1)/(8N)).

Pointwise the best rule chooses the more likely class. The bound
uses Cauchy–Schwarz on a space of volume one. The same calculation
works with uniform counting measure on a prime grid of size q,
distinct counts modulo q and independent uniform errors on w grid
positions. Then v=(w/q)ᵐ. Multiplication by a nonzero difference
permutes the positions.

## Choosing new points after seeing earlier arrows

The points can have **any** distribution. Keep the independent
uniform direction errors. Take measurable decisions and at most m
observations. After an early stop add unused readings. Fix the
random seed z and the reported directions y. This fixes every
xⱼ=xⱼ(z,y₁,…,yⱼ₋₁). Against the product of the seed law and
uniform volume in y, the density on this path is

    Fₙ(z,y) = ∏ⱼ k(yⱼ−n xⱼ),     k(t)=1{‖t‖≤ε}/(2ε).

Here ‖t‖ is distance to the nearest integer. Replace k by a finite
trigonometric polynomial density h within any chosen L¹ error δ.
For example, convolve k with |Σ_{r=0}^{b−1} exp(2πirt)|²/b.
This is nonnegative, integrates to one, and outside any fixed
neighborhood of zero the kernel tends uniformly to zero by the
geometric sum. Small translations of the box change little in L¹.
Replacing the factors one at a time costs at most mδ in L¹,
uniformly in n. Integrate later readings out from last to first,
then the changed factor, then earlier readings.

Compare the average paths for the first N primes p with those for
the composites (1+L!)p for integers L≥1. Every term of the polynomial
product has a bounded coefficient depending on y times exp(2πinα),
where α is an integer combination of the chosen xⱼ on that path.

* For irrational α the averages for both classes tend to zero
  as N grows for fixed L. This is Vinogradov's equidistribution
  theorem, applied to α and (1+L!)α. See
  [De Koninck and Kátai, section 5](https://doi.org/10.1017/S0004972722000880)
  and [Walker](https://arxiv.org/abs/1702.07365).
* For rational α the two terms agree exactly once L reaches its
  denominator. The denominator may vary from path to path.

For each term, bound the integral of the absolute difference of
averages on irrational paths by dominated convergence as N grows.
On rational paths the remaining integral is bounded uniformly in N
by twice the coefficient bound times the probability, in the reference
measure, of denominators above L. This tends to zero as L grows.
The polynomial has finitely many terms. Thus the L¹ difference of
the original class averages has iterated upper limit at most 2mδ
(first N, then L). Let δ decrease to zero. The optimal balanced
success for these transcripts approaches 1/2 in this sense.
This rules out uniform advantage for every such strategy. The
argument gives no finite cutoff for a particular observer.

Even a uniformly bounded **expected** number of observations would
fail. Truncating at a sufficiently high fixed budget changes success
by at most the uniform expected cost divided by that budget. A
positive uniform margin would survive truncation, a contradiction.

## Why an increasing budget changes the answer

Set ε=1/16 turn (22.5°). Now even adverse errors within that bound
are allowed. At stage j=1,2,… take one reading at 1/4ʲ. Recover n
modulo 4ʲ by subtracting the known lower digits' contribution, then
rounding to the nearest quarter turn. The four options are separated
by 1/4, so the choice is certain. Set c to the representative from
1 through 4ʲ, using 4ʲ for remainder zero.

Test c against j+3 fresh independent uniform positions. Accept and
stop if every reported direction lies within ε of the prediction
for c. Otherwise continue. Count all positions in each batch. A
wrong c needs ‖(n−c)x‖≤2ε at every point, an event of probability
at most (4ε)^(j+3). This bound holds without conditioning on earlier
decisions by preassigning all random positions. With independent
uniform errors the probability for a wrong batch is (2ε)^(j+3).
The true count passes with certainty. For J the first positive j
with 4ʲ≥n, stopping is guaranteed by J. Consequently

    chance of any wrong count ≤ Σ_{j≥1} (1/4)^(j+3) = 1/192,
    maximum readings = 4J + J(J+1)/2.

With independent uniform errors the sum is 1/3584. For a simpler
cost bound test only at j=1,2,4,8,… with the same batch sizes
and retain all digit readings. The final j is less than 2J and
the sum of tested j is below twice the last. Thus total cost
is O(log n) for the same error guarantee.

This assumes exact places and ideal uniform sampling. A position
error of 1/(8n) can change a direction by an eighth of a turn,
already half the digit spacing. A fixed grid can defeat the
checks below. After recovering the count one must still determine
the prime label. No advantage over direct arithmetic on a supplied
n is claimed.

## Tests and rejection

Use exact finite grids for the numerical checks. No simulation of
continuous randomness or fitted decisions. These sizes and cutoffs
are design choices made without a numerical pilot.

1. In `mixtures.csv` take q=127 and one uniform position. Use
   w=15 and 31 consecutive direction errors centered at zero.
   Take the first N odd primes and the first N odd composites
   for N=1,2,4,8,16,24. All inputs must be below q. Enumerate
   all (x,y). Check the square integral, save the exact best
   balanced success and compare with the bound above. Predict
   success above .85 at N=1 for both widths and below .61 at
   N=24 for width 31. As a control replace each composite by
   (1+q) times the corresponding prime. Predict exactly 1/2
   at every size and width. This control repeats residues.
2. In `sequential.csv` test every n=2,…,256. Use exact digit
   positions and test all digit errors −1/16,0,1/16 at each step.
   For validation use a grid q=257 with independent uniform
   integer errors from −16 to 16 measured in grid steps. Use
   tolerance 16 steps there. For each possible stage through
   J enumerate the one-point agreement count, then combine exact
   probabilities for independent batches. Summarize by J with
   equal weight per n within each group. Report mean wrong-count
   and wrong-prime-label probabilities and mean observations.
   Label one nonprime. Predict that every early candidate passes
   one check with probability 33/257 and that the wrong-count
   probability in each group is below 1/3000. At n=1030 the
   first candidate 2 should always pass and give the wrong
   prime label, since the gap is 4·257.
3. In `costs.csv` use J=1,…,8 for the ideal continuous procedure.
   Check both finite sums of failure bounds through J−1 and
   the maximum number of readings. At J=4 predict fewer than
   30 readings. Retain counts for larger ranges as well.

Use standard Python in `look.py` and independent `check.py`.
Each contradiction rejects the corresponding prediction. Report
all misses. Finite averages do not verify the analytic limits.
