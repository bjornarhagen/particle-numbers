# 665 · Can an oscillator supply the bit's random gate?

An exploratory project note proposed
the random one-bit reader in
[663](../663-coin/). The project
asked whether physical fluctuations
could supply its randomness. Test
one ideal thermal model and try to
break the benefit by keeping its
state or coupling it to the stream.
The source, interpretation and
couplings below are supplied.

## Prediction and update

Use [660](../660-counter/)'s equal
initial law A or B. Flip it independently
after each query with probability
r=H/100, H=0,2,10. Fresh s is
uniform on −1,0,+1 and independent
of noise q. Weights of q=−2…2
are (1,16,6,16,1) under A and
(4,4,24,4,4) under B, over 40.
Only d=s−q is visible.

Initially false. If false predict
sign d. If true use sign d at
|d|≥2, zero at |d|=1 and +1 at
d=0. Then odd d clears the bit.
On even d an open gate sets it,
a closed one leaves it alone.
Generate the gate every query,
used or not. Compare expected
accuracy with 7/12. Never change
the update or retune from the data.

## Thermal phase model

Take a harmonic oscillator at
positive temperature with canonical
initial conditions. One existing
query interval advances the phase
by 1+v/64 turns. On a renewal draw
a new independent thermal state.
Use independent renewal probability
c each interval. This idealizes
complete exchange with a fresh
bath mode, or at least one such
exchange in a Poisson interval.
For c=1 use a fresh mode every
query. Test an aperture [0,w/64)
in turns with a fixed passive
gate. Derive the exact reduction
to 64 sectors and account for all
auxiliary randomness, timing,
measurement and state. No further
observation of the stream enters
this system except as deliberately
specified below.

| Mode | v | c | w | Purpose |
|---:|---:|---:|---:|---|
| 0 | 0 | 1 | 2 | Independent thermal phases |
| 1 | 0 | 0 | 2 | Same phase every time |
| 2 | 0 | 1/8 | 2 | Slow exchange |
| 3 | 0 | 1/2 | 2 | Faster exchange |
| 4 | 1 | 0 | 2 | Open two consecutive times per 64 |
| 5 | 2 | 0 | 2 | Open once every 32 |
| 6 | 32 | 0 | 2 | Half-turn alternation |
| 7 | 2 | 1/8 | 2 | Rotation with exchange |
| 8 | 0 | 1 | 1 | Narrow aperture |
| 9 | 0 | 1 | 4 | Wide |
| 10 | 0 | 1 | 8 | Wider |
| 11 | — | — | — | Replay open at query indices 0,32,… |
| 12 | — | — | — | Replay open at indices 31,63,… |
| 13 | 0 | 1 | 4 in A, 0 in B | Forbidden leak |
| 14 | 0 | 1 | 0 in A, 4 in B | Reversed leak |

## Predictions before calculation

* Mode 0 should reproduce 663.
  Expect a gain at 0 and 2% and
  loss at 10%. Mode 10 should
  lose at 2%. Modes 1,2,4,6
  should lose even at 0 and 2%
  despite the same open fraction
  as 0. Test whether observing
  only that fraction could also
  miss a useful illegal cue at 10%.
* For a stationary gate independent
  of the stream, the age of the
  last opening should mix run
  counters with nonincreasing
  weights. We derived a candidate
  cutoff 1/27 from the infinite
  sum of their surpluses. Try to
  prove this for arbitrary temporal
  dependence of the gates. At the
  three tested rates expect mode 5
  to maximize long-run accuracy
  among all such gates with opening
  probability 1/32. Try an upper
  supporting line at length 32
  for the partial sums. Compare
  stationary and replay startup.
* Investigate phase precision and
  whether calibration error or
  timing can remove a small gain.
  Distinguish fresh fluctuations
  from a clock or a stored tape.

## Verification

Save tests.csv, 45 rows in H then
mode order. Query index n means
n completed earlier updates.

    H mode open adjacent a b next first late

Use exact probabilities floored
in units of 10⁻¹². Save opening at
index 0, joint opening at 0 and 1,
and conditional true probabilities
given current A,B at n=128. Next
is accuracy there. First averages
indices 0…127, late averages 128…159.
Bound late versus long run using
loss of initial bit information on
the first odd d. Include zero-rate
and periodic cases.

Save controls.csv, 96 rows in H then
j=1…32 order. For U as in 660 set
(aⱼ,bⱼ)=Uʲ(1,1), Rⱼ=aⱼ−2bⱼ,
Sⱼ=Σᵢ₌₁…ⱼ Rᵢ. Use exact integers
over 500³² for the last five columns.

    H j a b surplus sum slack

Slack is S₃₂+(j−32)R₃₂−Sⱼ.
Check the proposed signs and
the extension past 32 separately.
Use a run calculation for ordinary
gates and a law-conditioned update
for leaks. Independently reconstruct
the joint evolution of bit, phase
and law from the inputs. Require
all stored integers to agree exactly.
Report failed predictions.
