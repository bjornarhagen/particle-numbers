# 544 · A quantum detector that nobody reads

**The interference fades even when we leave
the detector alone.** At full coupling the
two output ports are equally likely at
every phase. Sorting by a suitable detector
reading reveals two fringes shifted by
half a cycle. Their sum is still flat.
We computed the joint results with either
system read first. The probabilities agreed
in both orders.

This is a numerical simulation of prescribed
quantum rules. [545](../545-detector/) tries
a related experiment with our classical
waves. The algorithms use different state
spaces and different readouts.

## How the record changes the signal

Use three qubits as in the [plan](PLAN.md).
A qubit has two basis states. A pure state
of all three has eight complex amplitudes.
The detector rotates one way on path 0
and the other way on path 1. With c=cos(θ/2)
and s=sin(θ/2), its conditional states are

    d₀ = (c,s),    d₁ = (c,−s).

An unused environment qubit stays in 0.
The joint state of path and detector is

    (|0⟩ d₀ + |1⟩ d₁)/√2 = c|+⟩|0⟩ + s|−⟩|1⟩.

Here + and − are the normalized sum and
difference of the path basis states. Both
paths retain weight 1/2. Their interference
term acquires the overlap ⟨d₀|d₁⟩=cos θ.
After a relative phase φ and recombination
the probability at port 0 is

    ‖d₀ + exp(iφ) d₁‖²/4 = (1+cos θ cos φ)/2.

The relative phase matters only where the
two detector amplitudes overlap. This
explains why recording the path can reduce
visibility without a later detector read.

The path density matrix has diagonal .5
and off-diagonal cos(θ)/2. Its purity,
the trace of its square, is (1+cos² θ)/2.
When this falls below one while the joint
state stays pure, path and detector are
entangled. We know the simulated state.
Port data alone would not justify this
inference.

| θ | Visibility V | Detector score D | Path purity |
| --- | ---: | ---: | ---: |
| 0 | 1 | 0 | 1 |
| π/4 | .707107 | .707107 | .75 |
| π/2 | 0 | 1 | .5 |

For two equally likely single-path inputs
the difference of the detector density
matrices has zero diagonal and off-diagonal
sin θ. To guess path 0 on a positive test
operator M with 0≤M≤I, the success rate
is (1+tr(M difference))/2. Its maximum
uses the positive eigenvector, the sum
direction in the X basis. Thus D, twice
the optimal success rate minus one, is
sin θ. This case saturates the bound of
[Englert](https://doi.org/10.1103/PhysRevLett.77.2154)
with V²+D²=1.

## Which reading makes the fringes visible?

X distinguishes paths. Sorting by X gives
the same port distribution in both groups.
Z reads the original detector coordinates,
which have identical probabilities on
either input path. Sorting by Z gives

| Z | Group weight | Port 0 probability in that group |
| --- | ---: | --- |
| 0 | c² | (1+cos φ)/2 |
| 1 | s² | (1−cos φ)/2 when s≠0 |

These are conditional correlations. No
result at the detector can change the
earlier unsorted record. A comparison of
entangled and mixed optical sources by
[Gogo, Snyder and Beck](https://people.reed.edu/~beckm/QM/qe/qe.pdf)
also illustrates why a fringe after sorting
does not by itself establish entanglement.
Their apparatus differs from our gates.

## Four ways to challenge the explanation

All four [controls](controls.csv) passed.

* **Reverse the coupling.** The amplitudes
  recombine with full visibility. Neither
  detector nor environment carries a path
  record.
* **Move the record.** Swapping the detector
  into the environment leaves a blank
  detector. Visibility stays cos θ. The
  environment now gives the same calibration
  and eraser groups as the original detector.
* **Start with a mixed detector.** With an
  equal incoherent mixture of 0 and 1, the
  local detector state stays I/2 on either
  path. The port fringe still has visibility
  cos θ. Neither X nor Z on the detector
  improves it. Reduced visibility alone
  therefore fails to diagnose a readable
  path record.
* **Apply a fixed phase instead.** At θ=π/2
  and φ=0, port 0 has probability 1/2,
  just as for a complete record. The scan
  gives (1+cos(φ+θ))/2 with full visibility.
  A single port reading at a single phase
  would miss the distinction.

## Checks

The [driver](eraser.py) applies unitary
gates to complex vectors. It traces out
unused subsystems, computes the two
calibration eigenvalues, and tests explicit
projections in both orders, including
zero-weight branches. It obtains the
unread port marginal directly by summing
squared amplitudes before any detector
projection. No simulated counts or
random sampling enter the result.

The [checker](check.py) derives the joint
probabilities analytically and extracts
visibilities from the first Fourier
harmonic. It finds 65 empty conditional
groups across the choices of case, θ,
readout and result. It skips division for
these groups and checks their joint
probabilities are zero. Every entry in
144 [main rows](tests.csv) and 576 control
rows agreed to the last saved unit of
10⁻¹². See the [table key](PLAN.md#tables-and-checks).

    python run.py 544
    python -B experiments/544-eraser/check.py --details
