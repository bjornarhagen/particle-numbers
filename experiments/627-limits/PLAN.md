# 627 · What can any calibrated phase reader recover?

Use the ideal linear marker of
[600](../600-beats/). All phases
are in turns modulo one. Write
w₀=√(5/2) and allow one constant
w in w₀±δ for a whole run.
The reading at peak i is β+iw
with independent adversarial errors
of magnitude ≤ε, including a final
query at one unknown peak after
training. β is known or entirely
free. No elapsed time, retained
count or second query is supplied.

## Predictions

Train at labeled indices in [0,L]
with first a and last b, b>a.
For query hypotheses n>m>L, d=n−m,
predict ambiguity exactly when the
distance of dw₀ from the integers
is at most

    dδ + (m−b)min(2δ,4ε/(b−a)) + 4ε    free β
    dδ + m min(2δ,2ε/b) + 2ε           known β.

Check the required unwrapping regime.
Give both an indistinguishable pair
of histories and a decoder when
these intervals are disjoint.
Challenge tightness via independent
linear programming over admissible
slopes and phase differences.

* Lag 456 should defeat any reader
  with δ≥2·10⁻⁶ whenever that lag
  occurs, even with exact training
  and query. Check 721/456 against
  the coupling range in 600.
* At δ=10⁻⁷, ε=.00016, free β,
  L=16 and future labels 17,…,511,
  expect perfect worst-case recovery.
  Erasing the final training label
  should destroy this guarantee.
  An interior deletion should leave
  worst-case recovery unchanged.
* With one missed training peak
  of **unknown** index, distinguish
  a detectable interior gap from a
  shift by one of the entire training
  sequence. Expect a shift ambiguity
  for free β, even at zero error.

## Exact tables

In tests.csv write 864 integer rows

    known L loss delta7 eps5 lag margin15 first

Take known=0,1 for free,known β.
Use L=8,16,32,54,55,64,128,256.
Loss=0,1,2 means retain all 0…L,
erase 0, erase L with surviving
labels given. Take δ=delta7·10⁻⁷
with delta7=0,1,4,15,20,40 and
ε=eps5·10⁻⁵ with eps5=0,1,16.
Scan all future labels L+1…511.
Give the lag of minimum signed
margin, that minimum times 10¹⁵
rounded down and first larger label
n admitting ambiguity (512 if none).

In controls.csv write 128 rows

    known L missed possible

Use known=0,1 then L=4,8,16,32,
missed=0,…,L with the largest
δ,ε above. Observe the remaining
training phases in order without
labels. Record a bit mask of other
missing indices including the truth
that can yield an identical transcript
for some allowed parameters. Retain
misses. Use Python rational arithmetic
and integer bounds on radicals.
