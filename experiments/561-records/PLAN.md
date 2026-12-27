# 561 · Where are the path records?

Join [544](../544-eraser/) and
[552](../552-bonds/). If many weak
detectors collectively suppress a fringe,
which subsets can identify the path?
Can reversible processing of the detectors
change the answer without touching the path?
See also [Blume-Kohout and Zurek](https://arxiv.org/abs/quant-ph/0408147).
We use binary discrimination, with equal
priors on single-path calibration inputs.

## Predictions

Prepare path |+⟩ and m blank qubits in 0.
On path 0 or 1, respectively, rotate each
detector by the real matrix with columns
(c,±s) and (∓s,c), where c=√((1+r)/2),
s=√((1−r)/2). Write d±(r)=(c,±s).

* Path visibility V=rᵐ with all detectors
  unread. Path purity (1+V²)/2.
* Given k detectors the optimal score D
  (twice success minus one) is √(1−r²ᵏ).
  Compare with measuring each in X and
  taking the majority, breaking ties
  randomly. Predict a strict gap for
  0<r<1 and k≥2.
* Undo k interactions to obtain r^(m−k).
  Alternatively read those k in Z and sort
  by parity. Group weights (1±rᵏ)/2.
  Signed cosine contrasts ±r^(m−k)
  on the nonempty groups. Summing both
  joint records recovers the unread port
  probabilities. Correcting the path sign
  on odd outcomes before recombination
  restores contrast r^(m−k).

## Redistribute the records

Use only gates on detectors. Concentrate
them on the first, which should now hold
d±(rᵐ). At step j=1,…,m−1 take the first
and detector j+1. Write cⱼ,sⱼ for c,s
computed at rʲ. Rotate in two planes.

| Ordered basis | Vector to send to the positive first axis |
| --- | --- |
| 00,11 | (cⱼc,sⱼs) |
| 10,01 | (sⱼc,cⱼs) |

Use the identity on zero vectors. Then
apply controlled NOT from the first
to each remaining blank detector.
Predict the conditional outputs

    cₘ|0…0⟩ ± sₘ|1…1⟩.

Predict unchanged path statistics. Every
proper subset now gives D=0, but all m
in X with parity decoding attain the old
full D. A single Z result should permit
unit contrast with sign correction even
when that detector gives no path clue.

## Try to break reversibility

Insert an unread projective measurement
of the first detector in Z immediately
after the controlled NOTs. Sum over both
results, retaining their actual weights.
Predict no path information detectable
even on the whole detector register.
The path by itself should still show V.
Apply all inverse gates to path and
detectors with no access to the result.
Predict

    return visibility = [1+(2r²−1)ᵐ]/2,
    joint launch probability = (1+r²ᵐ)/2.

At r=0 the path should return perfectly
for even m and fail completely for odd m.
Check the joint launch separately and
compare with inverting without the inserted
measurement. In the latter case predict
perfect joint return.

## Tables

Use m=1,2,3,4,5,8 and R=0,60,80,95,100
in that order, r=R/100. Take k=0,…,m
first detectors, k innermost. Treat all
zeroth powers as one.

In tests.csv write 145 rows

    m,R,k,V,purity,D,majority,undo,even,plus,minus,corrected,spread

Give the even group weight, the **weighted**
port 0 contrasts for even and odd groups
(joint probabilities at phase 0 minus π,
zero for an empty group), then corrected
visibility and D for k after spreading
the record by controlled NOTs.

In controls.csv write 30 rows in m,R
order

    m,R,first,parity,one,clean,lost,V,back,launch

Give D for the first qubit just after
concentration, X parity score after
spreading, corrected visibility from
one Z result there, clean joint return,
full D and visibility after the unread
measurement, then return visibility and
joint launch probability after inversion.
Round all observables after the input
columns to nearest in units of 10⁻¹⁰.

## Checks

Use NumPy and explicit joint state vectors,
unitary gates, partial traces, eigenvalues
and squared projected norms. Check port
probabilities at 0, π/2, π, 3π/2, gate
inverses, normalizations and the state
form after concentration and spreading.
Use an independent analytical checker
with binomial weights and a different
dephasing construction. Replay every row
by default, add detail with --details.
Allow one last saved unit for agreement
and 10⁻¹¹ on internal numerical identities.
Preserve failed predictions. Compare
structured and dense storage, gate counts,
precision and readout costs. Distinguish
phase correction from physical reversal
and from conditioning on recorded data.
