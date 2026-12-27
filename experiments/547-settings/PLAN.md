# 547 · Which detector setting exposes the difference?

Test whether the observed eraser groups
in [544](../544-eraser/) distinguish a
pure entangled state from a separable
mixture. Keep k=0,…,8, θ=kπ/16,
φ=jπ/8 for j=0,…,15. Write c=cos(θ/2),
s=sin(θ/2), r=sin θ and h=√(1+r²).

## Three quantum preparations

Use path and detector in that order.
In the path slot ± are the eigenvectors
of X, the normalized sum and difference
of 0 and 1. Z has entries 1,−1 on its
diagonal, X flips the two states and
Y has first row (0,−i), second (i,0).

0. Pure state c|+0⟩ + s|−1⟩ from 544.
1. Drop the coherence between these
   terms by dephasing D in Z after the
   interaction. Keep their weights c²,s².
2. Instead use 544's maximally mixed
   detector **before** the interaction.
   Keep both 0 and 1 inputs with equal
   weight. Apply no final dephasing.

Scan A(φ)=cos φ X−sin φ Y on the path,
the signed output of 544, with independent
X,Y,Z readouts on the detector. Index 0
denotes a +1 outcome and index 1 a −1
outcome on either side.

Predict that cases 0 and 1 give **identical
joint probabilities** on the entire X,Z
both-open grid, including eraser fringes.
Verify these observables against 544, not
its global purity or single-path calibration.
In calibration the final dephasing should
remove the X information. Predict that
at j=12 the Y,Y correlation is r for case
0 and zero for case 1. Case 2 should mimic
case 0 in the Y scan despite separability.
Explain the distinct responses in Z.

## CHSH comparison

Choose independent fair settings x,y.
Enumerate all four pairs with probability
1/4 each, independent of every preparation
and any shared random variable. Keep every
trial in the main comparison. Test local
marginals against changes on the other side.
Let Eᵪᵧ be the mean product at those
settings. Form S=E₀₀+E₀₁+E₁₀−E₁₁.

Use A₀=X, A₁=Y, B₀=(Z+rY)/h,
B₁=(Z−rY)/h. Fix θ for the entire
four-setting test. Predict S=2h for
case 0, 2/h for case 1 and 2r²/h
for case 2. Only case 0 at k>0 should
exceed 2.

### Classical paired records

Use each swapped row of [545's controls](../545-detector/controls.csv)
and its other seed order with equal weights.
Read the final signal and detector as
separate local systems, after coupling
ends. Use the *saved* rounded quantities
in this replay.

* On the signal side take the sign of
  the intensity difference at φ=0 for
  x=0 and φ=3π/2 for x=1. These are
  signs of the real and imaginary parts
  of C. The reversed seed order conjugates C.
* On the detector side at y=0 take +1
  for arm A detector charge below .5,
  −1 otherwise, as checked in 545. At
  y=1 take the sign of |v_A−v_B|−.55.
  The threshold .55 lies within the
  range already seen in 545. Use +1
  at every sign tie on either side.

Show results separately and with uniform
weight on all 80 rows. Predict |S|≤2.
No adjustment of a threshold based on
the remote setting or remote outcome is
allowed. The two detector measurements
are classical choices. We assume no mapping
onto the quantum detector axes. Establish
the same bound for arbitrary local binary
readouts under the stated assumptions.

### Adversarial filtering

Use independent shared random bits for a
side, a setting t and a sign q=±1. If the
selected side is A, it detects only at
x=t and then gives q. B always gives
q(−1)^(ty). If the side is B, exchange
the roles of x and y and of A and B.
This is local. For a missing detection
report +1 in the all-trials analysis.

Predict S=2 over all trials. As a deliberate
negative control, recompute from pairs with
both detections. Predict the same retention
of 1/2 at every setting pair, unbiased
retained marginals, and an apparent S=4.
Track all rejected weight. Explain precisely
which assumption fails in this calculation.

## Tables and independent checks

Use standard Python. Compare a complex
state calculation and explicit outcome
weights with an independent analytical
replay. Require unrounded normalization
and marginal agreement within 10⁻¹².
Round real columns in units of 10⁻¹²,
allowing one last-place unit against
the analytical probabilities, S, scores
and relevant 544 entries.

Write tests.csv in case,k,j order for 432
rows, with the following columns in the
same joint outcome convention as 544.

    case,k,j,x00,x01,x10,x11,y00,y01,y10,y11,z00,z01,z10,z11

Write 110 rows in controls.csv with

    case,k,g64,d,keep,e00,e01,e10,e11,s

Use cases 0,1,2 in order of k, then case
3 in the order of the swapped 545 rows,
case 4 for their uniform average, case 5
for the all-trials filtering example and
case 6 for the accepted subset only. Use
−1 for unused k,g64,d. The keep column
is the fraction used at each setting
pair and must be common to all four.
