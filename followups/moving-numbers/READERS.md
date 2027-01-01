# One reader, many representations

Experimental · [Collision rule](METER.md) · [Coefficients](POLYNOMIAL.md) · [Replay](marked.py) · [Timing](TIMING.md) · [Composition](compose.py)

**Two launches can look identical to arithmetic yet give different answers under a second consistent reading.** Each row below uses exactly the same motion for both readings.

Call each recorded list of coefficients a polynomial. For the first reading evaluate at −2. For the second evaluate at 1, which just counts the units. There is no change to the dynamics between readings.

| Input packets before adding markers | Reading at −2, sum and product | Reading at 1, sum and product |
|---|---|---|
| 0 and 1+x+x² | 3 and 0 | 3 and 0 |
| 2+x and 1+x+x² | 3 and 0 | 6 and 9 |

At −2 the second row represents the same zero as the first. At 1 the first input in that row is three. Multiplying by another packet cannot distinguish the zeros at −2. It can distinguish them at 1. These are alternative evaluations of supplied data. The distinction did not emerge from noise.

## Both operations in one run

Let A and B have degree at most d. Choose a marker position J=2d+1. The senders independently prepare A+xᴶ and B+xᴶ. Use the [same launch rule](POLYNOMIAL.md) with degree limit J and one extra unit per input. The same position measurement now gives the coefficients of

    AB + xᴶ(A+B) + x^(2J).

Three disjoint ranges of links carry the product, sum and a unit indicating that both marked packets arrived. A valid zero still sends its marker. A wholly missing packet sends none. This is a check for absence under the stated timing. A [timing fault](TIMING.md) can fool the simple marker.

Read the two coefficient ranges with the same fixed weights 1,z,z²,… starting at the beginning of each range. At z=−2 this yields signed integer addition and multiplication, even for inputs with different spellings. The entire measurement can use fixed linear combinations of recorded positions. Checking receipt is a separate validity test. The program that computes the readings gets no ordinary inputs to combine.

## Why −2?

Suppose a reader is defined on **all** finite polynomials with nonnegative integer coefficients, preserves 0 and 1 and respects addition and multiplication. It must read each constant n as n by repeated addition. Write z for the reading of x. Repeated multiplication forces the reading of xᵏ to be zᵏ. Adding the terms forces evaluation at z. Conversely every integer z works. This is the elementary substitution argument behind the [universal property of polynomials](https://www.math.mcgill.ca/darmon/courses/24-25/algebra4/leinster.pdf#page=37). It classifies readers on the recorded polynomials, leaving open what a different observable of the moving system could do.

* With unrestricted nonnegative coefficients, every negative integer z reaches all signed integers. For z=−q, the polynomial (q−1)+x represents −1. No nonnegative z reaches a negative number.
* Require each input digit to be in 0 through b−1 for a fixed b≥2 and demand one finite representation per signed integer, ignoring leading zeros. If q<b, then q+x gives a second zero. If q>b, the available final digits miss a residue modulo q. Only q=b survives.
* At z=−b, take the least nonnegative remainder r modulo b and continue with (n−r)/(−b). The absolute value decreases for |n|≥2. The remaining values 1 and −1 terminate in at most two steps. Each remainder is forced. This proves existence and uniqueness.

So binary digits and unique signed spellings select −2 within this class. Negative-base numeration is [established mathematics](https://www.math.uwaterloo.ca/~wgilbert/Research/GilbertNegBases.pdf). The forces contain no preference for it. Redundant outputs and the example above deliberately allow coefficients beyond the input digit range.

## Does the calculation continue?

[Composition replay](compose.py) sends the **actual output coefficients** back through the launcher. It checks (A+B)C and AC+BC on 64 triples. The whole uncarried results agree. No conversion to ordinary integers is required in between. The launcher still has to collect the coefficients, prepare fresh steps and supply the next pair of starting rows. This is a controlled restart.

At −2, the packet 2+x represents zero. Its second, third and fourth powers also read zero, yet need 9, 27 and 81 units before markers. Reading them at 1 instead gives exactly those counts. Reducing the coefficients to canonical base −2 digits would save space but erase that other reading. In the moving system the outgoing packets also retain timing information. Equality of arithmetic readings does not mean equality of complete states.

The [marked replay](marked.py) checks 729 input pairs at four evaluation points and 21 signed examples. The code uses integer arithmetic. Precision, memory, capacity and the choice of evaluation point all belong to the cost of the observer. This is a construction for signed integer arithmetic. It does not derive ordinary mathematics in full or single out the actual universe.
