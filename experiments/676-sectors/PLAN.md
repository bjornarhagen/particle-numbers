# 676 · Which part of a wave predicts the next turn?

Before trials use the three-mode family of [674](../674-closure/).
One tick multiplies by a supplied plane zᵐ and waits a fixed t.
Continue from the full outgoing wave. No reinitialization. The
same P is read at each endpoint. Start with known carrier n
unless explicitly withheld. The normalized phase y=s/π lives
modulo one for winding. Expect

    n ← n+m,       y ← y+t/π mod 1
    P = n + [cos(2πy)>0].

Discard exact boundary phases, with no guarantee uniformly
near them. A hidden angular translation or overall phase
should never matter. A repeated fixed t=π/4 should give
four cyclic states, only **one more bit** beyond P and
known n. One earlier winding should supply the missing
bit. With n unknown expect four possibilities even at one
given P, and two earlier windings should suffice. Use an
independent intensity measurement to recover the bit without
a known spatial origin. Try to falsify this using a reflected
readout. Do not supply a later reading to the predictor.

## Comparisons

In tests.csv record integer columns

    n sector shift step input carrier observed predicted extra

Use n=−2,0,2, sector=0…3, shift=0,1,2, step=0…12 in that order.
Start at s=(2 sector−1)π/8, position shift .39·shift, phase
.71·shift. Set input=0 at step zero. Subsequently multiply
by z to powers [2,−1,0,−3,1,1] twice in order, each time
waiting π/4. Update actual coefficients by mode. Compute
winding and the extra bit from the sign of the imaginary
part of I₁² conjugate(I₂), with Iⱼ the Fourier coefficients
of intensity in the exp(ijx) convention. Use 1 for positive.
Use only carrier, initial reading and initial extra bit
for prediction along with known inputs. Require exact
integer agreement, and require an error under a wrong sign
on the extra bit. Independently check powers, phase and
the minimal amount of winding history with and without n.

In controls.csv, give

    numerator denominator length words per_label

in order of step ratio t/π = 0/1, 1/2, 1/4, 1/3, 2/5,
3/8, 5/12, 1/7, 8/21, 13/34 and √2−1 coded as 0/0.
Use lengths 1…24, 32 and 64, including the initial reading.
For each ratio cut the phase circle at every boundary of the
successive readings. Use every open interval. Record the
number of distinct binary words and the largest number after
fixing the initial bit. Predict 2 min(length,D) words and
half as many per label, where D is the denominator of twice
the rational ratio in lowest terms, infinite for the irrational.
Require exact integer agreement between a cut enumeration and
an independent partition calculation. Justify the irrational
cut order. Report a clock error test at s=−π/8, actual
ratio 1/4+1/130 against 1/4 through step 24. Predict a
first disagreement at step 17. Test a perturbation of c
away from √(8/5) for which a single previous winding no
longer suffices. Record failed predictions. This is a
finite-horizon information bound, separate from the total
resources a decoder or physical measurement requires.
