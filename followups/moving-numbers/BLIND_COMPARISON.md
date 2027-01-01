# A fixed comparison for unknown lengths and a shared unknown preparation

Experimental algebra · [Preparation sweep](IDENTITY_SWEEP.md) · [Three readings](THREE_READINGS.md) · [Verifier](blind_comparison.py) · [Control](comparison_gate.py)

**Three ordinary cross-pair contacts per input particle suffice to prepare a word comparison at every common integer setting t≥2.** If t≥3 is guaranteed, one suffices. No length, positional lookup or moving threshold is supplied to this stage. The result is a hidden difference. Making it visible is a separate operation.

## Which table?

Here we switch from the six-weight writer to the earlier binary table. Counts are in I,A,B,C order, I is the multiplicative unit and the three scalar readings are

    w = i+a+2b+2c       u = i−a       v = i+a−b−c.

Set d=b−a. Direct substitution on the sixteen basis pairs gives

    d(XY)=u(X)d(Y)+d(X)v(Y).

Unlike a scalar reading, d has a different multiplier on each side. At preparation t, use L=tI+B and R=tI+C. Set q=t−1. On a word s of length n, multiplying from left to right gives

    w=(t+2)ⁿ       u=tⁿ       v=qⁿ
    d=z(s)=Σ t^(j−1) q^(n−j) over positions j carrying L.

Appending R multiplies z by q. Appending L also adds tⁿ. At a fixed length, reduction modulo t identifies the first letter because q is coprime to t. Remove its contribution, divide by t and repeat. At t=2 this is binary with the first letter at the low end. The empty word is I.

## A fixed setting for the reader

Form a packet by two ordinary right multiplications and a pool.

    Z = X(2I+B) + Y(A+2C)
    d(Z) = F(X)−F(Y)       with F(s)=tⁿ+z(s).

The fixed packets have (v,d) equal to (1,1) and (−1,−1). Thus the lengths are recorded automatically by u. Summing every place value gives tⁿ−qⁿ. Each code lies in [tⁿ, 2tⁿ−qⁿ], strictly below t^(n+1). Together with fixed-length recovery this proves that d(Z)=0 exactly on equal words, including words of different possible lengths.

For example at t=2 the words R and RR both have z=0. They give F=2 and 4. At t=2 the letter L and at t=3 the letter R both give F=3. A common preparation is essential. At fixed input lengths the scalar readings of Z still ignore the words. An ordinary polynomial expression in these packets cannot change that fact because each reading preserves addition and multiplication.

## A cheaper reader and a sharp exception

Form XA+YB. Now d=G(Y)−G(X) with

    G(s)=tⁿ−z(s)=qⁿ+Σ t^(j−1) q^(n−j) over R positions.

For q≥2, assume a longer and a shorter word agree. If the longer ends R its value exceeds t^(n−1), an upper bound on every shorter value. So it ends L and its value is divisible by q. An empty word has value one, and a word ending R has value congruent to one modulo q. The shorter must also end L. Remove both final letters and divide by q. Repetition gives a contradiction. At t=2 the empty word and L already agree, as do all strings of L.

## What changes when a missing input must erase the output?

The linear preparation can treat one missing word as a mismatch. If a complete word or a zero packet can appear at each port and a missing input must instead produce zero, one option is

    U=2I+2A+3B       V=I+A+3C
    Z = X U Y + Y V X.

Now d(Z) = F(X)v(Y)−F(Y)v(X), since both middle packets have u=0. With W=w(X)w(Y) the counts are (3W,3W,3W+d,3W−d). A missing operand gives the zero packet by bilinearity. For present words this compares F(s)/qⁿ.

* For q=1 the earlier proof applies.
* For q≥3 the longer numerator is 1 or 2 modulo q according to the last letter. It cannot be divisible by q as required by equality to a shorter fraction.
* For q=2 divisibility requires a final L. Its place alone raises the longer fraction to at least 2(3/2)^(n−1), above the upper limit for any shorter one.

This version uses cross-products of the two input populations. In a nonzero positive polynomial that vanishes when either input is zero, every nonzero expanded term must contain both inputs. All basis products are nonempty and there is no subtraction. The stronger condition has a real cost.

None of these preparations certifies delivery. A partial packet can cancel a genuine difference. Completion, orientation at the two ports and a final observation rule all need separate accounting.
