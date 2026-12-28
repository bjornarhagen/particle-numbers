# 668 · Can one pointer change another's loss?

The project proposed controlling
the fraction of motion sent into
blank oscillators. Implement
[667](../667-switchboard/)'s
arithmetic design with harmonic
motion, reciprocal impulses and
fresh [654](../654-pointer/)
wave preparations. Separate
changes to storage, input strength
and the final measurement.

## Schedule and constants

Use 654 at h=1/64, Ω=√2,
P=2π/Ω, S=.01h. Take D=−C′/(2S)
at release and W=(1−C)/(ΩS)
one quarter period later. Use
the rounded readings in 654's
tests.csv and verify each is inside
[659](../659-enclosure/)'s
tests.csv intervals. Treat them
as inputs. Also use a matched
linear receiver driven by the two
rectangular pulses −.02X,−.02Y.

Use three unit-mass harmonic
pointers of frequency Ω. At
release set (M,p_M)=(m,0),
(U,p_U)=(u,0), (V,p_V)=(0,Ωv).
Initially m=u=0, v=.040.
Use ordinary cuts ±.5 with ties
misses. Do all of the following
at every comparison.

1. At release apply the read
   impulse 2S(C−1)(7/16+M/2),
   passively observe −C′/(2S),
   then immediately apply its
   inverse before any motion.
2. At P/4 rotate M and U separately
   into two identical blank loss
   oscillators R. For pointer Z
   the integrated Hamiltonian is
   θ(Z p_R−R p_Z), with cos θ
   equal to a(V) for M or .95 for
   U. Then kick with potential
   Ω(.0125M+.05U) cos(πW).
3. At P/2 rotate V similarly with
   retained factor .998. Then kick
   with potential .002Ω V U².
   Continue to the next release.
   Discard the receiver and loss
   modes. No action depends on
   the measured answer.

Use t=clip((V−.030)/.020,0,1),
a(V)=.8+.1875 t²(3−2t).
Predict zero reaction of the
rotation on V at the prescribed
phase, zero kickback on C and U
at writes, and the exact map

    score = D+7/16+m/2
    x = cos(πW)
    m_new = a(v)m + .0125x
    u_new = .95u + .05x
    v_new = .998v + .002 u_new²

Compare the mechanical flow with
the map. Account for energy sent
to the three outgoing modes,
work of the impulses and the
required timing and initial states.

## Comparison streams and outputs

Use exactly 667 arm 1, j=1,16,
seeds 667201…667204, 4096 steps
and all four coupled paths per
seed. Before advancing, on each
actual history average hits over
all possible current labels and
noise with their true weights at
the same Y and law. Then use only
the sampled value to advance.
The randomness, initial four
states, changes and draw order
are specified in 667's [frozen
plan](../667-switchboard/PLAN.md).
No rate or label information goes
to the reader.

| Mode | Change from mechanical system |
|---:|---|
| 0 | Arithmetic, D=W=d, x=(−1)ᵈ as in 667 rule 7 |
| 1 | None |
| 2 | Matched linear receiver in place of C |
| 3 | Fixed retention .9875 |
| 4 | Fixed retention .8 |
| 5 | Hold control input at .040 |
| 6 | Reverse cue by replacing t with 1−t |
| 7 | Replace .0125 input gain with 1−a(v) |
| 8 | Fixed .9875, multiply m at read by .0125/(1−a(v)) |
| 9 | Reset m before each read |
| 10 | Add .01 to W at each write |
| 11 | Round only v_new to nearest 1/256 |
| 12 | Round only v_new to nearest 1/4096 |
| 13 | Replace x by W/3.01 |

The controls may use arithmetic
or an extra reader. Keep these
costs explicit. Rounding ties
go upward.

In tests.csv record 112 rows in
j,seed,mode order.

    j seed mode cases hits expected tight safe differ margin

Cases is 16384 and hits the sampled
correct count. Expected is the
correct weight over 120·cases.
Tight and safe count only correct
answers preserved for all final
score errors up to .000002 and .01
respectively. Differ is the weight
of answers disagreeing with mode 0.
Margin is the smallest distance to
either cut over all fresh trials.
All distances and physical values
here and below use nearest 10⁻¹²
units. Counts stay integers.

In controls.csv record eight rows
in j,seed order using mode 1.

    j seed low high differ peak mLoss uLoss vLoss work final

At each sampled update excluding
the last in each path, intervene
on v alone at the first rotation.
Set it to .03 or .05 separately,
keeping the previous M,U and
sampled input. Compare measured
answers at the next release,
weighted over the same fresh
inputs there. Low, high are
respective hit weights and differ
counts disagreements, with common
denominator 120·4·4095. Peak is
the maximum absolute score change
between the two interventions.
Never feed the probes into the
working histories. As an additional
control take a prepared m=.13
and block its drive for one write.

For the three loss energies sum
by outgoing channel, work sums
signed pointer write energies
and final sums stored pointer
energies after 4096 updates,
all over the unmodified four paths.
Use energy units with mass one.
Read and inverse cancel in this
idealization. Check their reactions
by derivation.

## Predictions and checks

* Expect at least one controlled
  next answer to change. Expect
  exact agreement of the score
  difference with .1875m/2. Test
  whether a changing threshold
  alone explains the effect.
* Expect mode 1 to beat reset
  on pooled long dwells, a smaller
  gain on short dwells, and under
  1% disagreement with arithmetic
  separately for modes 1 and 2. Expect .01
  final error to reduce the score.
  No claim that changing retention
  beats all fixed readers.
* Predict 1/256 rounding traps
  the control coordinate, erasing
  its benefit. Challenge the role
  of the supplied parity conversion,
  values of a, and the raw gain.
* Use independent stream generation,
  reader scores and implementations
  of the motion. Require exact counts,
  margin and intervention agreement
  within 10⁻⁹ and energy agreement
  within 10⁻⁷, with energy residuals
  below 10⁻⁸. Investigate distances
  within 10⁻¹² of any decision,
  safety or rounding boundary.
  Report failures. The four seed
  totals are paired observations.
  These are numerical comparisons
  conditional on sampled histories.
