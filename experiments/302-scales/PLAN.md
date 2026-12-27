# 302 · A camera for Fibonacci numbers

Can a fixed weight on the circle recognize Fibonacci numbers?
In [300](../300-aperture/) the detector for powers of three
repeats its design at triple frequency. Here the repetition
comes from adding two angles. We supply that rule, the starting
angles and the way we mix the results.

The input is the pure wave e(nx), with e(t)=exp(2πit), n a
positive integer and x in turns. Average the arrows against a
nonnegative weight of total mass one, then keep the magnitude.
A constant initial phase has no effect. This uses a whole lap
and both components of the average.

## The rule

1. Start a pair of angles (u,v) at (0,x). At every step
   replace them by (v,u+v) modulo one. The values of u
   after steps 2,3,4,… are x,2x,3x,5x,8x,… modulo one.
   This is a fixed map on a two-dimensional torus, a pair
   of circles. Its step counts generate the frequencies by
   the Fibonacci recurrence, with F₀=0 and F₁=1.
2. Keep three products starting at one. Apply the factor
   1+cos(2πu)/3 to one product per step from step two on,
   cycling through the three. At a finite depth average the
   three products. This is the spatial weight at x.
3. For the ideal instrument take the limit of the weighted
   averages as the number of steps grows. Predict **Fibonacci
   exactly when the length exceeds 1/24**. The unknown n does
   not enter the mask. A finite instrument stops at a supplied
   range and needs finer details for a larger range.

### Why use three products?

Consider one product with frequencies d₁<d₂<… and dⱼ₊₁≥3dⱼ.
The largest frequency in any prefix exceeds twice the sum
of all smaller ones. Consequently all sums with coefficients
−1,0,1 have unique representations, by considering the last
place two representations differ. The finite product has
integral one. Its coefficient for any represented sum with
r nonzero places is 6⁻ʳ. The others vanish. Later frequencies
cannot change any coefficient up to the sum of the current
frequencies, since even subtracting all earlier ones leaves
more than that sum. This yields a limiting probability measure
by the uniform approximation argument in [300](../300-aperture/).
We apply the map to a line of starting points at each finite
depth before taking the limit.

The Fibonacci sequence has Fₖ₊₃=3Fₖ+2Fₖ₋₁ for k≥2, so each
product has the required spacing. Any target contributes at
least (1/6)/3=1/18 to the mixture. Each n≥1 outside the list
needs at least two nonzero places in any channel that sees it.
Thus its reading is at most 1/36. Errors strictly below 1/72
work at threshold 1/24. These are sufficient margins.

More generally any union of k such positive frequency lists
works. Use a factor 1+2a cos(2πu), a=1/(2k), in each of k
products. Average the results. The guaranteed gap is at least
a/k−a²=1/(4k²). Any increasing positive integer sequence
growing by a fixed factor >1 admits such a split by taking a
large enough stride. A finite initial prefix can be handled
with additional singleton products. This construction explicitly
uses the sequences. A compact map describes the Fibonacci case.
No new law selecting Fibonacci numbers is assumed.

## Which part chooses the numbers?

Keep the same factor and threshold. Change just the initial
point to (2x,x) and start at step one. This gives positive-index
Lucas terms 1,3,4,7,11,…, excluding index zero. The same
three-step inequality holds. Changing the map to (v,u+2v)
with the original start, and using step one onward, gives
Pell numbers 1,2,5,12,29,…, also with adequate spacing.
Finally double x repeatedly starting with x, using two
alternating products. The two lists now grow by factors of
four and detect powers of two, including one. The same 1/24
threshold works since targets give at least 1/12.

### What if we mix frequencies within one product?

Try a **single** product with all the Fibonacci factors.
Normalize by its own integral, keeping the same threshold.
Signed sums can coincide since 1+2=3. We conjecture at least
one false light for each of the ranges below. This is a
finite control. The test leaves other single products open.

## Tests and rejection

Use every integer n from one through N, for N=16,64,256,
1024,4096. Stop each mask after the last target ≤N. This
guarantees the same **labels** as the infinite detector on
the test range. Individual readings can change with depth.
The largest frequency in a product is the sum of its positive
labels. Its peak weight at x=0 is (4/3) to the power given by
the factor count. Average these peaks for the mixed mask.

1. In `masks.csv` report the number of factors, highest frequency,
   peak weight, weakest target, strongest n outside the list
   and error counts against the mask's intended sequence. Use
   the four split designs. Require every guarantee above for
   all ranges. Compare independently with the first terms of
   the elementary recurrences. Check the normalized integral.
2. In `recurrences.csv` score each split mask **against
   Fibonacci** as well as the one-product control, reporting
   false lights, misses and the first of each. Predict the
   Lucas, Pell and doubling rules each give both kinds of error
   on every range. Predict the first false light for the single
   Fibonacci product is four, with no missed targets. The
   single-product predictions are guesses.
3. In `masks.csv` also try the smooth blur F_q of 300, which
   multiplies every tested reading by max(0,1−n/q). At q=8N
   require all own labels correct. At q twice the last target
   predict that target missed, with no false lights in either
   blur. For three lists the top target gives at most
   (1/6+2/36)/3 before blur. For two lists of powers of four
   scaled by one or two, the power of two dividing a signed
   sum equals the smallest power used. The other list therefore
   contributes zero to a target. The blurred top reading is
   exactly 1/24 in this case. Equality leaves the lamp off.

Use standard Python in `scales.py` and an independent `check.py`.
Compare finite Fourier polynomial multiplication with signed
digit tests and counts of signed representations. Use exact
arithmetic. Reject each forecast separately and preserve misses.
No numerical pilot. These algebraic and numerical comparisons
assume ideal preparation. Report the rule, depth, resolution
and work to read a weight. Compare with generating the sequence
by addition and checking n directly.
