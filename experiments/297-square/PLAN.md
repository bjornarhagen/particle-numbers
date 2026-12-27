# 297 · Can one fixed reference wave recognize a square?

## Instrument

An unknown positive integer n is supplied as a **pure** n-turn wave,
with arbitrary overall phase. Supply M≥2 and promise 1≤n≤M². A
constant-speed scan in the negative direction over one unit of
time gives b(t)=exp(iφ)e(−nt), where e(x)=exp(2πix). Scanning
once converts the winding into a frequency. If the arrow turns
unevenly this need not work.

Use a **different** wave as the reference. Launch modes k=1,…,M
on the free ring of [27](../27-revivals/), each of magnitude 1/√M.
At a fixed position, in the scaled time of 27 after removal of
the carrier, the trace is

    r(t) = Σₖ aₖ e(−νₖt)/√M,       |aₖ|=1.

Keep this preparation, gain, time interval and position fixed
across all n in range. The quadratic limit has νₖ=k². The finite
radius comparison in 27 has

    νₖ = 2k²/(1+√(1+k²/R²)).

Thus the square law in the limit comes from the equation.
We supply consecutive modes and the rule for comparing two
signals. Preparing an oscillator for each k² by hand would
already supply the square list.

Measure four integrated brightnesses on [0,1],

    I(q) = ∫ |r+q b|² dt,      q=1,−1,i,−i.
    C = [I(1)−I(−1)+i(I(i)−I(−i))]/4 = ∫ conj(b) r dt.

Call n square if X=√M |C| exceeds **2/π**. Equality stays off.
This can use four simultaneous channels or repeatable scans.
Both quadratures matter. A lone real part can vanish at a match.
Scaling the two signals together requires a corresponding gain
change in the decision. All conclusions concern these equations
and ideal preparations.

## Geometry and margins

Follow one reference arrow **relative** to the input. In the
limit its net rotation is n−k² turns. A rotating arrow averages
to zero over any nonzero whole number of turns. At zero relative
speed it sits still. Thus X=1 at a square and X=0 otherwise,
for every choice of phases.

Our threshold allows arbitrary complex errors smaller than
(1−2/π)/√M in C in the ideal case. If each brightness integral
has additive error ≤η, the error in C is at most η/√2. A
threshold at 1/(2√M) in **raw units** would give the best ideal
separation, protecting against errors strictly below 1/(2√M).

Can a different fixed reference improve that margin? Restrict
this comparison to one complex overlap, arbitrary input phase,
and unit integrated reference power. The M square frequencies
give orthogonal unit vectors over one cycle, so the sum of squared
overlaps with them is ≤1 by subtracting the orthogonal projection.
At least one match has size ≤1/√M. For a rule calling larger
magnitudes square, the gap to the largest nonsquare response is
at most 1/√M. Equality is attained here. At half the gap the
unknown phase permits identical corrupted readings. This optimality
concerns the **best ideal threshold** in that class. We use 2/π
after scaling to handle the finite radii below. Finite-radius
traces keep unit spatial mean power on the reference ring, and
their integrated power at the detector can differ from one.

## Replacing the integral by equally spaced samples

In the quadratic limit take N samples at t=j/N, j=0,…,N−1.
The average now keeps exactly the terms with k²≡n modulo N.
For N≥M² only a true match can occur. At N=M²−1 the two endpoint
squares coincide in the samples. All aligned phases still work,
but reversing the last mode erases both answers.

For N<M²−1, if 1+N is not square it copies the samples of 1.
Otherwise 1+N=q², 2≤q≤M−1. Now 4+N=q²+3 is between q² and
(q+1)² and copies the samples of 4. Thus M²−1 is sharp for
aligned phases, and M² for the overlap to work for all phases.
This counts equally spaced times in one cycle. The repeated
inputs cannot be distinguished even from their complete complex
samples. No lower bound for irregular sampling is implied.

## What the finite radius does

Fix c>0 and put R=c M² and d=1/(4c²). From νₖ+νₖ²/(4R²)=k²
the detuning is

    δₖ = k²−νₖ = νₖ²/(4R²) ≤ d(k/M)⁴,      δ_M → d.

Write S(x)=sin(πx)/(πx) with S(0)=1. Averaging the rotating
arrow gives

    K(x) = exp(iπx) S(x),      X = |Σₖ aₖ K(n−k²+δₖ)|.

A half turn gives length S(1/2)=2/π. On [0,1] S decreases
strictly, by differentiating the numerator of S′. For |x|≥1,
|S(x)|≤1/π.

**Above c=1/√2.** Now d<1/2. Let j² be a closest square
among the modes. For k≠j we have |n−k²|≥|j²−k²|/2 and
|n−k²+δₖ|≥(1−d)|n−k²|. Also |sin(πδₖ)|≤πδₖ.
The total contribution in absolute value outside j is at most

    Σ_{k≠j} 2d k⁴/[M⁴(1−d)(j+k)|j−k|]
       ≤ 4d H_{M−1}/[(1−d) M],

where Hₘ=1+1/2+…+1/m. We used k⁴/(j+k)≤M³. This tends to
zero uniformly. If n is square the j term has length ≥S(d).
Otherwise its length is ≤max(S(1−d),1/π). The threshold 2/π
strictly separates the two for all sufficiently large M, for
**every** choice of phases.

**Below c=1/√2.** Then d>1/2. Compare n=M² with n=M²−h
for a nearest integer h to d. Here h≥1 is fixed. The latter
input is nonsquare for large M. Every lower mode has
|n−k²+δₖ|≥(M²−k²)/2 for large M, hence their absolute
contributions sum to at most 2H_{M−1}/(πM). The two readings
therefore tend to |S(d)|<2/π and |S(d−h)|≥2/π respectively.
Their order is reversed at large M, ruling out every common
threshold with larger magnitudes called square.

**At c=1/√2.** Here δ_M=(1−δ_M/M²)²/2, so
0<1/2−δ_M≤1/(2M²). The two top responses therefore approach
2/π from opposite sides with errors O(1/M²). That alone
does not distinguish their order after adding the lower modes.

Reverse just the top mode. Set a_M=−1 and all other aₖ=1.
Rotate the output by exp(−iπδ_M). At n=M² and M²−1 the top
terms now have opposite signs, respectively −S(δ_M) and
+S(1−δ_M). At either input the sum T of the lower modes is

    Σ_{k<M} exp(iπ(δₖ−δ_M)) sin(πδₖ) / [π(n−k²+δₖ)].

All real parts are positive because both detunings lie in
(0,1/2). For k=M−1 the detuning also tends to 1/2. This
one real part times M tends to 1/(2π). Meanwhile |T| is
O(log(M)/M) as above, so |T|²=o(1/M). Expanding the squared
lengths, the terms ±2S Re T dominate both |T|² and the
O(1/M²) errors. The square falls strictly below threshold and
its neighbor rises above. This disproves uniform success across
phases at equality, leaving individual phase choices separate.

## Checks before scoring

1. In `samples.csv` take M=2,…,32. For each M try every
   N=1,…,M² and every input. Count the sample sizes giving
   all labels correctly and give the smallest one. Predict
   exactly the last two with all phases aligned and exactly
   the last one after reversing the top mode. Verify the
   two erased endpoint answers at N=M²−1. Use integer residue
   counts and check independently via progressions of repeated
   inputs. Summing whole rotations gives the exact decision.
2. In `radius.csv` take M=8,16,32,64 and try **all** inputs
   for both phase choices. Use the quadratic limit, c=1/2,
   1/√2, 3/4, 1, 2 and a linear control νₖ=k. For each row
   save the least square and greatest nonsquare responses, false
   positives and misses with the first example of each, and
   the readings at M² and M²−1. Predict no errors in the
   quadratic limit or for c≥3/4. For c=1/2 predict reversal
   across the threshold for the two endpoint readings. At
   c=1/√2 predict success on every aligned input and reversal
   for those endpoints with the flipped mode for M≥16. Retain
   M=8 in both tests. The finite cutoffs and the success with
   aligned phases at equality are guesses. The linear control
   should light up on exactly the inputs 1 through M.
3. Use the uniform error bound above for c=1 and M≥32.
   Predict a margin at least .09 in X. Bound H₃₁ exactly,
   use the decreasing H_{M−1}/M for M≥32, and use
   3.14<π<22/7 with 1.414<√2<1.415. As ideal controls
   check errors at 49%, 50% and 51% of the raw gap with the
   **midpoint** threshold. Move the square signal radially
   toward zero and a nonsquare outward along that radius.
   Predict correct separation, an identical reading, then
   swapped decisions.

Use standard Python. One calculation may use the detuning and
the kernel above. The independent check should use the original
frequencies and integrate the four intensities by expanding
them in pairs. The reference power term can be reused for all
inputs. Use a nonzero input phase for this second path. Compare
responses to within 10⁻⁸. Require every numerical decision to
clear threshold by more than that tolerance, or give an exact
resolution. Failure of a prediction rejects that prediction.
A numerical disagreement or unresolved tie leaves the test open.

No numerical pilot was used. Compare the number of modes, peak
power, noise margin, scan and integration cost, and the original
time 4πR² for a unit scaled interval with direct integer arithmetic.
This is an interference test in a model. It gives no complexity
or hardware claim.
