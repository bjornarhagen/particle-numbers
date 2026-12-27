# 583 · Does a charge correction transfer to new probes?

[580](../580-origins/) found that a
single threshold using normalized
energy A, momentum B and moment K
could not separate six launches when
pooled. An exploratory fit used the
absolute charge to choose one of two
thresholds. Keep that direction and
predict the threshold at new probe
amplitudes. Freeze the rule before
viewing any new measurements here.

## Reader

Use A,B,K as in [573](../573-centroid/)
and report matching signs when

    W = K − 2.43A + 10.12B > H(n),
    H(n) = −6.1879 + .0055 (1/n²−1/54²)/(1/30²−1/54²).

The charge gives 1/n² through
|Q|=√5 J₁₆/n². In the scaled detector
v/b with launch amplitude b=1/n the
coupled equations depend on b². This
motivates first-order interpolation in
|Q|. There is no reason the optimal
threshold must be linear. A control
ignores charge for choosing the threshold
and always uses the midpoint −6.18515.
It still uses |Q| in the normalization.
Also ask if **any** threshold on W
could work per group of launches at
fixed n, and when pooling n.

## Cases and predictions

Retain the three pulse settings of 580
with shifts a/8 for a=−5,0,3 and heights
(.68,.71),(.73,.66),(.66,.73). Keep
the first sign positive, flip the second.
Sample releases at spacing 1/64 over
[12.875,15.5]. Measure at release, as
the same integrals persist until t=16.

* Compare n=30,54 on the denser time
  grid as controls. Predict all correct.
* Test interior n=36,42,48 left out of
  fitting. Predict all correct here too,
  beating the rule ignoring charge.
* Extrapolate to n=24,72. Seek failures
  of the same rule and report margins.
* With n=30,42 vary one input parameter
  at a time from each original setting.
  Test shifts a−1,a+1, or vary only
  the first pulse height by −.01,+.01.
  Predict at least one failure on these
  altered launches. Test if W preserves
  the ordering within each pair.

## Tables and verification

Use the same two Fourier and two scaled
finite difference grids as 580, 128 and
256 steps per unit. Check coordinate
differences to 10⁻⁶, energy and charge
relative drift to 10⁻⁵ and edge error
to 10⁻⁷ at |s|≥40. Report disagreements
of near-threshold decisions across
resolutions. Use exact integer arithmetic
on the table to check each comparison.
Keep all failures. These are sampled
numerical tests. Separate error margins
on the table from guarantees on the
underlying waves.

Use tests.csv for 45 launches × 169
release times, sorted by den, base,
change, tick.

    den,base,change,a,signal,reference,tick,Aplus,Bplus,Kplus,Aminus,Bminus,Kminus,Wplus,Wminus

Use base 1,2,3 in order of increasing
original a, and change 0,1,2,3,4 for
unchanged, shift down or up, signal
height down or up. Give actual a,
heights in hundredths, tick=64q.
Give A,B,K rounded to 10⁻¹⁰ and W
on those integers in units of 10⁻¹².

In controls.csv pool all three base
settings per n and change, with 15
rows sorted by den,change.

    den,change,plus,minus,blindplus,blindminus,ordered,low,high,gap,margin,blindmargin

Report counts of correct predictions
for each product with H and without
its charge dependence, then the number
of strict W₊>W₋ orderings. Give the
minimum W₊, maximum W₋, their difference
and the minimum signed margins to
the two thresholds in 10⁻¹² units,
rounding down. Replay all rows by
default with optional --details.
