# 635 · What if the time between encounters is unknown?

Use the nominal [632](../632-contrast/)
homogeneous two contacts with common
duration h. Let d be the interval
**between starts**, so the free gap
is d−h. The reference clock is
d₀=π/√2. Keep the same intensity
unit δ=.01 but make the unfamiliar
intensity continuous. In this study
write Y in units of δ, so 4≤Y≤12
and X=Y−s for s=−1,0,1. The source
intensities are δX and δY.

## Predictions before shooting

Observe all of released C and C′,
even allowing its entire free future.
No independent clock reveal or access
to either source. Compare observations
relative to release. Put

    z=−(C′+i√2(C−1))/(2hδ).

Predict the limit Y+X exp(i√2d)
with first derivatives in Y,d.
For common z with real part x>s
the limiting inverse is

    Y=(|z|²−s²)/(2(x−s)),
    d=arg(z−Y)/√2

using the angle in (0,2π) for
our examples. Predict determinant
√2(x−s). Seek an implicit-function
proof of exact triple ambiguity
for all sufficiently small h.

For clocks in |d−d₀|≤ε, challenge
two conjectured sharp asymptotic
half-widths

    pair    acos(119/169)/√2,
    triple  acos(73/169)/√2.

For any fixed smaller half-width
try to exclude the corresponding
ambiguity for sufficiently small h.
For any strictly larger one try to
prove existence even at positive h.
Do not infer the boundary case at
finite h. Give precision and delay
requirements for the timing advantage
of 632.

## Finite checks

Try Newton shooting against the same
complex targets at h=j/32 with
j=1,2,4,8,16. Use the first limiting
inverse as starting point. The two
near-threshold examples move slightly
inside the intensity range relative
to the boundary calculations above.

| code | z | s |
|---:|---|---|
| 0 | 8+8i | −1,0,1 |
| 1 | (35+43i√3)/13 | −1,0,1 |
| 2 | (12+59i)/13 | −1,0 |

Expect feasible solutions for
j=1. Keep out-of-range roots and
any unresolved cases at larger j.

In tests.csv use 40 rows in order

    code,j,s,initialY,initialD,Y,d,real,imag,
    determinant,inverse,energy,solved,valid

where real and imag are the measured
z, determinant is the Jacobian of z
against (Y,d), inverse its inverse
matrix infinity norm, energy the free
observer energy on release. Solved
requires absolute complex residual
<10⁻⁸, valid additionally requires
Y in [4,12] and d≥h. If no solution
is obtained keep the best available
positive-input iterate with d≥h.

In controls.csv use the same 40
launches. Store

    code,j,s,early,late,low,high,future

for the absolute complex change in z
from shifting d by ±10⁻⁴, then Y
by ±10⁻⁴, followed by absolute
difference after three additional
free units between the nominal and
target z evolved from release,
in the same scaled complex units.
Shifts past a range endpoint are
sensitivity diagnostics only. Report
condition estimates and any failures.

Use standard Python. Reuse 632's
independent solver families. Compare
two resolutions and independently
solve for the roots where possible.
Seek absolute agreement below 10⁻⁶
on reported quantities and the same
flags. Check energy drift <10⁻⁸
including both switches and free flight.
Keep all diagnostics in the report.
Save key and flag columns as integers,
all other columns in 10⁻¹² units.
