# 642 · What would reveal a nonlinear interaction?

After the [638 oscillator](../638-oscillator/)
comparison, seek observations that
separate mechanisms. Test a residual
rather than count correct comparisons.
[632](../632-contrast/) already derived
the leading residual and the cubic
mixed term in the reciprocal model.
Do those terms require reciprocity?

## Models

Start with C=1 at rest. Write x=C−1
and p=x′. Use two durations h=j/32,
j=1,2,4,8,16. Start spacing T=π/√2
except in timing controls. X,Y here
are **physical** intensities. Use
the following models in order.

0. Full 632 fields and rotating launches.
1. Freeze the supplied intensity at
   Z=X then Y, zero in the gap.
   Keep the receiver force

       x″=−2x−3x²−x³−2Z(1+x).

2. Same as 1 but replace 1+x with 1.
3. Same as 1 but omit −3x²−x³.
4. Both omissions, giving linear 638.
5. Same as 4 with spacing T+.16h.
6. An input-dependent timing fault
   in 4, only on the crossed trials.

Models 1–6 are designed drives without
source recoil. They supply work through
the force. Distinguish agreement on
receiver measurements from agreement
on the whole physics.

## A repeated signal

Give both contacts the same intensity
Z=.03,.04,.05,.10,.11,.12. The last
three are high. Read free energy E
after release. In models 3–6 use the
harmonic energy, otherwise use 632.
Report high if E/h⁴ > 16(.08)⁴.
Predict perfect classification in
0,1 for j≤2 from the asymptote
E/h⁴→16 Z⁴. Predict the linear
receiver 4 cancels exactly, and the
mistimed linear receiver 5 also
classifies perfectly at j≤2 since
E/h⁴→4(.16 Z)². Check sensitivity
to additive uncertainty of 10⁻⁴ in
the score. Either input alone carries
this label. No memory or learning
claim follows from this task.

In tests.csv write 180 rows in
j,100Z,mode order, modes 0 through 5

    j Z100 mode velocity scaledEnergy high

Use 10⁻¹⁵ units for velocity at
release and 10⁻¹² for scaled energy.

## Can two independent responses explain a crossed test?

Let i=0,1,2 and use the four pairs
from X₀=.03+.01i, X₁=.10+.01i and
Y₀=.035+.01i, Y₁=.095+.01i. Define

    M=p₁₁−p₁₀−p₀₁+p₀₀,
    L=8(X₁²−X₀²)(Y₁−Y₀),
    H=−4(X₁−X₀)(Y₁−Y₀)[1+8(X₁+X₀)]/3.

Predict M/h³→L in both 0 and 1,
zero in 2 through 5. Any fixed
sum of independent responses gives
exactly M=0, even with a fixed timing
error. In mode 6 advance only the
second start for both high Y trials
by βh, where β is the smaller root of
β(1−β)=4(X₁+X₀)(Y₁−Y₀). Predict
M/h³→L even though the plant is
linear. The schedule is now a hidden
channel from Y.

From the feedback into the physical
source expect (M_full−M_frozen)/h⁵→H.
Seek relative errors under 5% at j=1
on the three nonzero cubic predictions
and the fifth-order prediction.
Use M/h³ > L/2 as a diagnostic
decision at j=1 for all modes.
This uses four experiments and an
external reader. Report all failures.

In controls.csv write 105 rows in
j,i,mode order, modes 0 through 6

    j i mode p00 p01 p10 p11 cubic exceeds

Use 10⁻¹⁵ units for velocities,
10⁻¹² for M/h³. Derive the
fifth-order comparison from these
rows. Keep keys and decisions integer.

Use 632's two solvers, separate drive
implementations and independent
readers. Compare at two resolutions.
Check absolute disagreements below
10⁻¹⁰ in velocity, 10⁻⁷ in scaled
energy and cubic, 10⁻⁵ in fifth-order
coefficients. Check conservation in
each segment below 10⁻⁸ and identical
decisions. Report any changes needed.
