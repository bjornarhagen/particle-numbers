# Why exactly three relative moments?

Experimental · [Measured shapes](MOMENTS.md) · [Ordinary reading](FORGET.md) · [Rank](origin.py) · [Finite translations](origin_check.py)

**For two senders described by area, first moment and second moment, every bilinear reading independent of the coordinate origin is a combination of the three separation moments.** The restrictions matter. We have assumed an order of moments and linearity in each input separately. This statement does not select that order, the dimension of physical space or the wave equation.

## Before choosing the launch

Suppose each sender retains moments through degree d. Every bilinear combination has the form

    ∬ K(z,y) g(z) h(y) dz dy,

where K is a polynomial of degree at most d in each variable. If the value is unchanged for all pulses when both coordinates gain the same offset, K itself must be unchanged. Otherwise two localized smooth pulses about a point of discrepancy would detect the difference. An open range of allowed locations and offsets suffices by the polynomial identity principle.

Set the offset to −z in that identity. Then K(z,y)=K(0,y−z). Conversely every polynomial of the difference through degree d has the required degrees and symmetry. There are exactly d+1 independent choices. A useful basis is (y−z)ʲ/j! for 0≤j≤d.

For d=2 there are nine possible moment pairs at first. Exactly three independent combinations survive a common translation. All three occur in the [field expansion](MOMENTS.md) through order four with distinct shapes. Some other terms there, including the [deformation response](DEFORMATION.md), are nonlinear in an individual sender and fall outside this classification.

## Why polynomial multiplication appears

Make a list of divided moments for the first pulse in the reflected coordinate −z and the second in y. Write each list as coefficients of a polynomial in t. The coefficient of tʲ in their product is exactly the jth divided separation moment by the binomial theorem. In this notation a translation multiplies the lists by the truncated series for exp(−ut) and exp(ut). Those factors cancel.

Thus symmetry explains the space of possible relative readings. The factorial convention gives ordinary coefficient convolution. The [integer calibration](TRIPLES.md) also removes the slot distance and the variance of the launch envelope. On the resulting truncated polynomial algebra the [unique ordinary scalar reading](FORGET.md) sees the constant coefficient. That algebra is an extra choice. Symmetry alone does not force a particular basis or an operation for joining two experiments.

A fourth coordinate could fit the same reasoning with d=3. It still requires a detector that isolates a third separation moment. The result for d=2 supplies no evidence for that physical step.

The [mixed-response calculation](RELATIVE_SERIES.md) tests the next coordinates separately. See also the [finite example](FIVE_WORDS.md).
