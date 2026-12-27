# 563 · How much of a fringe can a reader restore?

[561](../561-records/) changed the
distribution of path records. Now split
a pure detector into accessible A and
inaccessible B. Can the reader restore
interference if B reveals no path clue?
Does that require a joint measurement
even when the reader can access every
part of A?

Use the [limited-access eraser of Miatto
et al.](https://arxiv.org/abs/1410.2313)
and [Uhlmann's overlap](https://doi.org/10.1016/0034-4877(76)90060-4).
Launch

    (|0⟩ e₀ + |1⟩ e₁)/√2.

Let E₀,E₁ be the normalized detector
amplitudes with rows A and columns B.
The reader can measure A and apply an
outcome-dependent phase to path 1 before
recombination. Keep every trial. No
other action on path is allowed.

## Predictions

Put T=E₁ E₀† and let ‖·‖₁ be the sum
of singular values. With ρⱼ the two
reduced states on B predict

    V_unread = |tr T|,
    V_best = ‖T‖₁ = ‖√ρ₀ √ρ₁‖₁ = F,
    D = ‖ρ₁−ρ₀‖₁/2,
    1−D ≤ V_best ≤ √(1−D²).

Here D is twice optimal path calibration
success on B minus one. Seek a projective
readout attaining V_best from the singular
value decomposition of T. Check strict
inequalities and equality cases.

## Two readers

Give each reader one d-level register,
A₁,A₂. Each initially shares the state
Σⱼ |j⟩|j⟩/√d with its own B register.
On path 1 apply U=cI+i sS to A, where
S swaps the readers, c=cos θ, s=sin θ.
Also give B a hidden bit, 0 on path 0
and (h,√(1−h²)) on path 1.

Predict D=√(1−h²) and

    V_unread = h√(c²+s²/d²),
    V_best = h,
    V_separate = h[c+(1−c)/d].

The last is a proposed sharp limit for
any measurement with separable positive
effects on A₁,A₂. For effect M consider
x=tr(MS)/tr(M) and convexity of
√(c²+s²x²). Test computational bases
on both sides, then replace the second
by the normalized Fourier basis. Expect
the former to attain the separate limit
and the latter to stay at V_unread.

A collective reading of swap sign ±
should attain V_best. Corrupt the reported
sign by an independent flip of probability
p=.10,.25,.50. Optimize the phase given
the reported sign. For w±=(1±1/d)/2 put
z±=w± exp(±iθ). Predict visibility

    h [ |(1−p)z₊+pz₋| + |(1−p)z₋+pz₊| ].

At θ=π/2 predict h max(1/d,1−2p).

## Unread measurement challenge

In a fresh trial copy the computational
value of A₁ after U to a fresh d-level
register of B by controlled modular
addition to zero. Do not read it.
Predict that even with unrestricted
collective access to A,

    V_best falls to V_separate,
    D becomes √(1−h²)/d + (1−1/d)√(1−h²c²).

The unread fringe should stay unchanged.

## Tables

In tests.csv use d=2,3,4, t=0,…,6
with θ=tπ/12 and H=0,60,100 with h=H/100
in that order, H innermost. Write 63 rows

    d,t,H,unread,D,best,aligned,fourier,sign,p10,p25,p50,copy,Dcopy

Give the uncorrected visibility, path
score on B, optimal visibility by the
general algorithm, the two local settings,
joint sign readout, three noisy sign
reports and the optimal visibility and
score after the unread copy.

In controls.csv use code 0,1 and j=1,…,9
in that order, j innermost, x=j/10.

* 0. E₀=diag(√(1−x),√x,0),
  E₁=diag(i√(1−x),0,√x).
  Predict V_best=1−D=1−x.
* 1. Take E₀=[[2,i],[1,3]]/√15,
  E₁=[[1,ix],[1,2]]/√(6+x²).
  Predict noncommuting states on B
  and both inequalities strict.

Write 18 rows

    code,j,unread,D,best,lower,upper

with lower=1−D and upper=√(1−D²).
Round all observables to nearest in
units of 10⁻¹⁰.

## Checks

Use NumPy to generate state amplitudes,
obtain a projective readout and calculate
actual joint port probabilities at
0,π/2,π,3π/2 including phase correction.
Verify unitarity, complete sampling and
the visibility optimum against singular
values to 10⁻¹¹. Independently verify
every row from the formulas, including
the inaccessible-state overlap by block
decomposition in the copied case and a
two-dimensional determinant formula in
the noncommuting controls. Check to one
last saved unit by default, with extra
output on --details. Preserve any misses.
Discuss preparation and decoding costs,
privacy of the inaccessible register,
classical communication and precision.
