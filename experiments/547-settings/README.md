# 547 · A detector setting that reveals a missing correlation

**Two very different preparations gave
the same joint measurements in the entire
two-basis eraser scan.** One is entangled
for any nonzero interaction in the test.
The other is a mixture of two product
states. They agree even when we keep both
detector results, both output ports and
all 16 phases. This concerns the two-arm
scan in [544](../544-eraser/). The other
measurements in that study can tell the
preparations apart.

Adding a third detector basis Y separates
this pair. A different separable mixture
matches even that new Y scan. The
combination of measurements matters.

## Which measurements match?

Use c=cos(θ/2), s=sin(θ/2), r=sin θ and
v=cos θ. The path states + and − are the
normalized sum and difference of paths 0
and 1. The detector's Z basis is 0,1,
its X basis uses their sum and difference
and the Y basis uses (1,±i)/√2. The
[plan](PLAN.md) defines all three inputs.

| Input | X detector scan | Y detector scan | Z detector scan |
| --- | --- | --- | --- |
| 0. Pure c\|+0⟩ + s\|−1⟩ | Reference | Reference | Reference |
| 1. Dephase the detector after coupling | Same | Different when θ>0 | Same |
| 2. Mix the detector before coupling | Same | Same | Different |

Each match means equality of the full
joint probability distribution at every
phase. Input 1 keeps the product states
|+0⟩ and |−1⟩ with probabilities c² and s².
Dephasing the detector in Z would also
remove X information in a single-arm
calibration. Input 2 is the mixed-detector
control from 544.

### Why the first two look the same

Give each output a value +1 or −1. For
two such readings A,B, the probability of
the pair a,b is

    [1 + a ⟨A⟩ + b ⟨B⟩ + ab ⟨AB⟩]/4.

The phase scan measures A=X cos φ−Y sin φ.
The path mean is v cos φ for all three
inputs. For inputs 0 and 1 the detector
means for X,Y,Z are 0,0,v. The first
two states differ only by the cross terms
between |+0⟩ and |−1⟩. Their contribution
to a correlation is

    2cs Re(⟨+|A|−⟩ ⟨0|B|1⟩).

The first factor inside is −i sin φ.
The second is 1 for X and 0 for Z. Neither
leaves a real contribution. With B=Y it
equals −i, giving the real term −r sin φ.
Thus at φ=3π/2 the Y,Y correlation changes
from r to zero on dephasing. For both
inputs the X correlation is zero and the
Z correlation is cos φ. A full eraser
fringe in each nonempty Z group survives
the loss of coherence.

### A different way to imitate Y

The maximally mixed detector in input 2
can be prepared as a fair mixture of the
two Y eigenstates. The real detector
rotations of 544 preserve these rays.
For Y label q=±1 the path state becomes

    (|0⟩ + exp(iqθ)|1⟩)/√2.

Each component is a product state. Sorting
on q gives phase-shifted fringes whose
average has visibility v. The detector
means all vanish. The Y correlation is
−r sin φ, just as for input 0, while the
Z correlation vanishes. This random phase
mechanism resembles the swapped classical
seeds in [545](../545-detector/). Here the
probabilities still follow quantum rules.

## Four independent setting pairs

We use the [CHSH test](https://doi.org/10.1103/PhysRevLett.23.880).
Each side independently uses either
setting with probability 1/2. We sum all
outcomes with their exact statistical
weights up to floating-point roundoff.
For each θ put h=√(1+r²) and keep it
fixed. Measure A₀=X, A₁=Y on the path
and B₀=(Z+rY)/h, B₁=(Z−rY)/h on the
detector.

For the mean products Eₓᵧ, the combination
S=E₀₀+E₀₁+E₁₀−E₁₁ is

    S = 2 (⟨X Z⟩ + r ⟨Y Y⟩)/h.

| Input | ⟨X Z⟩ | ⟨Y Y⟩ | S | At θ=π/2 |
| --- | ---: | ---: | ---: | ---: |
| Pure | 1 | r | 2h | 2.828427 |
| Dephased at end | 1 | 0 | 2/h | 1.414214 |
| Mixed at start | 0 | r | 2r²/h | 1.414214 |

Only the pure case with θ>0 exceeds 2.
This is a simulation of an ideal test.
The two logical systems are qubits in the
same program. The calculation establishes
no physical spacelike separation.

### The classical signals

For the 80 swapped-seed records in 545,
take the sign of the signal intensity
difference at φ=0 or 3π/2. The detector
uses either the seed order determined by
its conserved charge or a threshold on
the difference of its two fields. Each
side has access only to its own pair of
observables and its own setting. The
classical detector observables are defined
in the [plan](PLAN.md#classical-paired-records).
They make no claim to implement the
quantum detector axes.

The 80 cases gave S=2 in 42 and S=0 in
38. Uniform pooling gave mean products
(0,.10,.95,0), hence **S=1.05**. This
readout uses the rounded values in
[545's table](../545-detector/controls.csv).

There is a stronger statement independent
of these thresholds. For each shared state
include any independent local random seeds
in that state. Local answers A₀,A₁,B₀,B₁
are then fixed signs. In

    A₀(B₀+B₁)+A₁(B₀−B₁)

one bracket vanishes and the other equals
±2. If the same state distribution applies
to all four pairs and every trial counts,
averaging gives |S|≤2. The interaction
may have produced very complicated shared
records before the settings were chosen.
This proof includes them.

### A misleading score of four

Choose one side at random and let it
detect only for one preselected setting t.
On detection it returns a fair shared
sign q. The other side always detects.
It returns q with a sign change only if
t and its own setting are both 1.

Each side detects 75% of the time. At
**every** setting pair exactly half the
trials have both detections. Those trials
always give the product (−1)^(xy), with
fair individual signs. Keeping only these
cases gives S=4. The accepted shared
states depend on the settings even though
the acceptance rate is constant. This is
the data rejection issue illustrated by
[Pearle](https://doi.org/10.1103/PhysRevD.2.1418)
in a different model.

Return +1 for every missing answer. On the
previously rejected trials the other side
has mean zero. With all trials restored,
each correlation halves and **S=2**. Our
main comparisons retain every trial.

## Verification

The [driver](settings.py) projects complex
vectors onto each product basis, and
enumerates classical states and settings.
It checks that remote setting changes do
not affect local marginals. The [checker](check.py)
uses the closed forms above and direct
sign identities. All 432 [scan rows](tests.csv)
and 110 [CHSH rows](controls.csv) agreed
to the last saved unit of 10⁻¹².

Reproduction uses the sibling 544 and 545
tables or the same tables staged by the
runner as 544-tests.csv and 545-controls.csv.

    python run.py 547
    python -B experiments/547-settings/check.py --details
