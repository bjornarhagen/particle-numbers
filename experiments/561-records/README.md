# 561 · Where are the path records?

**The same fringe can hide very different
records.** With eight weak detectors one
group of seven identifies the input path
in 98.89% of calibration trials with the
best measurement. Reversibly process just
the detectors and now **any** seven do no
better than guessing. Yet all eight
together still score just as well as
before. The path signal never changes
during that processing.

One detector now suffices to tell us how
to correct the path phase, even though
it cannot tell us which path. Erasing
the path clue, recovering the fringe and
reversing the whole experiment are three
different tasks.

This is a simulation of standard quantum
mechanics based on [544](../544-eraser/).
It addresses how a record is distributed,
a question studied by [Blume-Kohout and
Zurek](https://arxiv.org/abs/quant-ph/0408147)
for many spins and [branching states](https://arxiv.org/abs/quant-ph/0505031).
We use binary path discrimination as our
score. We prescribe the gates below.
The classical [particle-wave detector](../545-detector/)
has different dynamics.

## Many weak detectors

The [planned rotations](PLAN.md#predictions)
produce

    (|0⟩ d₊⊗…⊗d₊ + |1⟩ d₋⊗…⊗d₋)/√2,
    d±=(c,±s),    c²=(1+r)/2,    s²=(1−r)/2.

Each path leaves m identical detector
states with single-detector overlap r.
The joint overlap is V=rᵐ. The reduced
path density matrix has both diagonal
entries 1/2 and both off-diagonal entries
V/2. Its purity is (1+V²)/2. After
phase φ and recombination the probability
at port 0 is (1+V cos φ)/2. Thus even
weak couplings eventually suppress the
fringe when r<1. Nobody has to inspect
the detectors.

For the path test, prepare one path or
the other with equal probability. This
does not assign a hidden path to the
superposition. Define D as twice optimal
success minus one. For any k detectors
the possible pure states have overlap
u=rᵏ. In the basis of their normalized
sum and difference, those states have
coordinates (√((1+u)/2),±√((1−u)/2)).
At u=1 just use the common direction.
Thus as in [544](../544-eraser/README.md#how-the-record-changes-the-signal),

    Dₖ = √(1−r²ᵏ).

Measuring each qubit in X (the sum and
difference basis) gives a correct vote
with probability (1+√(1−r²))/2. The best
use of these fixed votes is a majority,
breaking ties at random, by comparing
the two binomial likelihoods. For the
two distributions P,Q of vote strings,
the score is half the sum of |P−Q|.
Since Σ√(PQ)=rᵏ, Cauchy–Schwarz on
|√P−√Q| and √P+√Q bounds this by Dₖ.
For 0<r<1 and k≥2 the ratio of these
factors differs between unanimous votes
and a single dissent. The inequality
is strict. This comparison only tests
a fixed, nonadaptive readout.

### Reading the phase instead

In the original Z basis, a detector word
with w ones has the same probability on
either path. The path amplitudes pick up
relative sign (−1)ʷ. Over k readings,
the probability of even parity minus the
probability of odd parity is (c²−s²)ᵏ.
So the two weights are (1±rᵏ)/2.
Remaining detectors have overlap r^(m−k).
Each nonempty parity group therefore gives

    P(port 0 | parity) = [1 ± r^(m−k) cos φ]/2.

Summing the weighted groups returns the
original probabilities. A phase flip on
the path for an odd outcome **before**
recombination restores fringe visibility
r^(m−k). Coherently undoing k couplings
gives that same visibility and also
resets those detectors. A later comparison
of records only reveals the correlations.

For m=8 and r=.8, V=.16777216. These
[values](tests.csv) are scores, so for
example .977763 gives success .9888815.

| k | Optimal D | X majority | Corrected visibility |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | .167772 |
| 1 | .6 | .6 | .209715 |
| 2 | .768375 | .6 | .262144 |
| 4 | .912265 | .792 | .4096 |
| 7 | .977763 | .933312 | .8 |
| 8 | .985826 | .933312 | 1 |

## Change where the record lives

Take d±(rʲ) on the first qubit and d±(r)
on the next. In order 00,11 the amplitudes
are (cⱼc,sⱼs), with cⱼ,sⱼ computed at
rʲ. In order 10,01 they are ±(sⱼc,cⱼs).
Apply the [two plane rotations](PLAN.md#redistribute-the-records)
to send the positive vectors to the first
axis in each plane. Their squared lengths
are (1±r^(j+1))/2. This leaves d±(r^(j+1))
on the first qubit and a blank on the next.
After m−1 such gates, one qubit holds all
the available path information. An X test
on it achieves Dₘ.

Then use the first qubit to control a flip
on every other qubit. The two conditional
detector states become

    cₘ|0…0⟩ ± sₘ|1…1⟩.

The path is untouched. This operation
preserves the overlap rᵐ. Discarding even
one detector kills the cross terms between
the two words, leaving the same mixture
on both inputs. Every proper subset gives
score zero. With all m, an X word of
weight w has probability

    [1 ± (−1)ʷ Dₘ]/2ᵐ.

Its parity attains the full score. And
the joint state with path equals

    cₘ|+⟩ |0…0⟩ + sₘ|−⟩ |1…1⟩.

Any one Z result therefore tells us how
to restore the path phase perfectly.

## Can the fringe return even after a measurement?

Measure the first detector in Z and
discard the result. The states on all
m detectors now give identical calibration
statistics, including for joint readouts.
The path is unchanged. Undo the detector
gates and all the original couplings.

To see what happens, represent unread Z
by a fair mixture of identity and a phase
flip Z. Both descriptions remove the
off-diagonal blocks and leave the diagonal
blocks alone. The identity branch returns
to the initial joint state. The flip
swaps the two conditional detector states.
After reversing the detector-only gates,
each path now has the other path's m
detectors. Each inverse coupling therefore
rotates a detector twice in the same
direction starting from 0, giving
(r,∓√(1−r²)). The overlap is 2r²−1 per
detector and each branch has amplitude
rᵐ on all blanks. Averaging gives

    return visibility = [1+(2r²−1)ᵐ]/2,
    joint launch probability = (1+r²ᵐ)/2.

At full strength r=0 the flipped branch
has all ones, with relative sign (−1)ᵐ.
For even m both branches agree on the
path phase. For odd m they cancel. In
**both** cases the joint initial state
returns with probability only 1/2.
The lost outcome has no role in the
inverse circuit. With no inserted
measurement, the whole state returns
perfectly in every [control](controls.csv).

## Costs and checks

* The explicit vector has 2^(m+1) complex
  entries. At m=8 it occupies 8,192 bytes
  for two doubles per entry, before
  auxiliary arrays. For k=m the computed
  calibration matrix uses 4ᵐ entries
  and the dense eigenvalue calculation
  costs O(8ᵐ) arithmetic operations.
* The initial detector branches fit in
  4m complex slots plus path weights as
  products. The redistributed state is
  also a sum of just two products. The
  four amplitudes there for r<1 would
  need four winding labels in the
  [546 format](../546-density/). Before
  processing, every one of 2^(m+1)
  amplitudes is occupied for r<1. As in
  [552](../552-bonds/), the choice of
  representation matters. With a shared
  recipe, even m and r suffice.
* There are m marking gates, m−1 two-qubit
  rotations and m−1 controlled flips.
  Inversion costs as many again. Product
  X or Z measurements need k local results
  for a k-bit vote or parity. Parity takes
  a one-bit accumulator, a vote takes a
  counter, and phase correction requires
  time to get the result to the path.
* Knowing r to absolute error δ on [0,1]
  limits the predicted visibility error
  to mδ by the mean value theorem.
  Resolving rᵐ itself at fixed relative
  precision needs order m fractional
  bits on a fixed absolute scale for
  fixed 0<r<1. Empirically estimating it
  from ±1 port results at phase zero
  gives variance (1−V²)/L for L independent
  shots. Direct relative accuracy at
  small V can thus cost order 1/V² shots.
  These calculations use probabilities,
  without simulated sampling.

The [driver](records.py) acts on complex
joint vectors, traces out detectors,
projects Z branches separately and scans
four path phases. The [checker](check.py)
uses binomial sums, overlaps and the
random phase flip argument at 60 decimal
digits. It matched all 145 main rows
within one saved unit of 10⁻¹⁰ and all
30 controls exactly at that precision.

    python run.py 561
    python -B experiments/561-records/check.py --details
