# 578 · Can any of the six original common releases match?

Take the six launch settings and both
sign products from [568](../568-shared/).
Use the same q for the two signs,
anywhere in [14,16]. Can
R=(E,P)/|Q| be identical? The 568
calculations suggest a gap at all six
settings. Their smallest interpolated
gap was about .00393. Here we seek an
exclusion on the continuous model under
the arithmetic assumptions of
[569](../569-certificate/). This tests
neither the number of zeros in each
coordinate nor the dependence between
launch settings.

## Method and predictions

Reuse the split-array polynomial
candidate and residual estimate of 569
with the indicated shift, both pulse
heights and the correct probe amplitude
1/n. Keep its time step, degree, space
grid and initial error budget. Adapt
the readout for the known value
|Q|=√5 J₁₆/n². Use a vector readout
allowance 60r+10⁻⁶ for n=30 and
200r+4·10⁻⁶ for n=54 including table
rounding, where r is the 569 bound
on the wave error.

For each coupled trajectory read R
at spacing h=1/512 from 14 through 16.
Predict nodal error below .0001 per
vector and nodal A below 2.48. If the
bounds put A below 2.5 at the nodes,
apply the curvature estimate of 566.
Both curves vary in q, so allow .000121
**twice** for interpolation, plus the
maximum error for each curve. Compute
the minimum distance to the origin on
all segments of the polygon for
R₊−R₋. Subtract these four allowances.
Predict a positive lower bound above
.003 at all six settings.

## Tables and checks

Use the 568 launch order. In tests.csv
store 1025 rows per setting in ascending
time with these columns

    den,a,signal,reference,tick,Aplus,Bplus,Aminus,Bminus,errorplus,errorminus

Here tick=512q. Give A,B to the nearest
10⁻¹⁰ and errors rounded up to 10⁻¹².
In controls.csv give one row per setting

    den,a,signal,reference,distance,errorplus,errorminus,bend,lower

Use units of 10⁻¹². Give the segment
minimum rounded down, the two maximum
errors, the combined interpolation
allowance and the resulting lower bound.
Treat failure to stay within the tube,
failure of an arithmetic prerequisite
or an unresolved gap as inconclusive.

Replay every row by default, with
optional --details. Recompute the bounds
with the same candidate generator and
569 residual subroutines. Cross-check
the launches independently. Recalculate
the geometry by a second exact method.
Run the scaled finite difference solver
of 568 at its higher resolution to 14,
then use 512 steps per unit through 16.
Expect agreement to 10⁻⁶ per vector
with charge and energy drift below
10⁻⁵ and edge deviations below 10⁻⁷.
Compare the six minima to 568's finer
polygons to 10⁻⁶. These comparisons
are numerical controls. The continuum
claim must stand on its error bound.
