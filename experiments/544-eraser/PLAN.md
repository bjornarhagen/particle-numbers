# 544 · Two paths and an unread detector

Use a path qubit P and detector qubit D.
Path 0 and path 1 are the two arms. A
third qubit E starts in 0 and provides a
place to move the record. This is a small
state-vector simulation of quantum mechanics
on a classical computer. Compare with the
same phase scan in [545](../545-detector/).

## Sequence

Launch P in 0. Apply a Hadamard to split
it equally, then a real rotation R(+θ/2)
to D on path 0 and R(−θ/2) on path 1.
Here R(t) has first row (cos t,−sin t)
and second row (sin t,cos t). Default
detector input is 0. Use θ=kπ/16 for
k=0 through 8.

After interaction, leave the subsystems
uncoupled. Apply a phase exp(iφ) to path
1, then another Hadamard on P and read
both ports. Use φ=jπ/8 for j=0 through
15, exactly as for the classical signal.
Use the Born rule and retain all outcomes.
Calculate the path marginal without ever
measuring D. Compare it to the sum over
both detector results when D is measured
in either basis, including detector-first
and port-first measurements. Test all
zero-weight branches without conditioning
on an impossible event.

## Predictions

* With both arms open, path populations
  stay equal before recombination. Expect
  Pr(port 0)=(1+cos θ cos φ)/2 without
  a detector read. Visibility V=cos θ.
  The reduced path purity just before the
  scan is (1+V²)/2. For this pure joint
  state a value below one indicates
  entanglement. The joint purity stays one.
* For calibration send only path 0 or only
  path 1, equally often. A detector read in
  the X basis (sum and difference) guesses
  the path with probability (1+sin θ)/2.
  Check this against optimal discrimination
  from the two detector density matrices.
  With D defined as twice optimal success
  minus one, predict D²+V²=1.
* In the Z basis (original coordinates),
  the two nonempty groups have opposite
  unit-visibility fringes. The weights are
  cos²(θ/2) and sin²(θ/2). This basis gives
  no path information. Changing basis never
  changes the port marginal.

## Try to break the interpretation

Repeat the same scan with these changes
before the phase shift. Recalibrate with
the same changes for each case.

1. Undo the physical coupling with its
   inverse. Predict V=1 and D=0.
2. Swap D into E. Predict the original V
   and D=0 on the now blank D. E must give
   the original path information and eraser
   correlations. Discarding an accessible
   record need not undo the interaction.
3. Use a maximally mixed detector at launch,
   an equal ensemble of 0 and 1. Predict
   V=cos θ but both local records have
   D=0. Neither Z result restores contrast.
   Test the claim that loss of visibility
   alone proves a readable path record.
4. Replace the coupling by a fixed phase θ
   on path 1. Expect a fringe shift with
   V=1 and D=0. A change at a single port
   at one phase can mimic contrast loss.

## Tables and checks

Write 144 rows in tests.csv and 576 in
controls.csv. Order by case (0 for the
main scan, 1 through 4 above), k and j.
Save these columns

    case,k,j,port,purity,joint,d,e,x00,x01,x10,x11,z00,z01,z10,z11,w00,w01,w10,w11

Use port for Pr(port 0), purity for path
purity, joint for global purity, d and e
for optimal distinguishability on D and E.
The last twelve columns give joint
probabilities in port-first index order.
Use x and z for D measured in X and Z
respectively, and w for E measured in Z.
Round real columns to nearest in units of
10⁻¹². Use a separate analytical checker.
Allow one unit in a saved value and 10⁻¹²
in unrounded probability and norm checks.
Compute probabilities directly with no
Monte Carlo error. There are no fitted
parameters or discarded trials.
