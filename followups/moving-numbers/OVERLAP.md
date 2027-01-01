# What does the shape of a passing wave contribute?

Experimental · [Overlap integrator](overlap.py) · [Independent area check](windows.py) · [Grouping test](GROUPING.md)

**Two identical readings of 1 can lead to the same total product and different local results.** Take two right-moving profiles made of adjacent blocks a quarter unit wide. Give one heights 3 then 1 and the other 1 then 3. Both integrate to one. Against a left-moving profile of heights 3 then 1, a small receiver measures 9/32 or 3/32. A receiver spanning the complete encounter measures 1 in either case.

This model uses prescribed traveling profiles and an ideal local detector measuring their product. It tests the arithmetic of the recorded field. It assumes a detector law and an integration window. A reciprocal physical mechanism for making and relaunching such records is a separate question.

## From motion to a field

Let f and g be integrable signed profiles. Consider rightward speed v>0 and leftward speed w>0. The fields at x and time t are f(x−vt) and g(x+wt). Record

    R(x) = (v+w) ∫ f(x−vt) g(x+wt) dt.

Use the entire encounter. For compact initially separated packets in the correct order a finite interval suffices. The gain v+w converts time to distance. Write u=x−vt and z=x+wt. The absolute Jacobian is v+w, and the meeting position is

    x = [w u + v z]/(v+w).

For any bounded measurable receiver weight φ this gives

    ∫ φ(x)R(x) dx = ∬ φ((wu+vz)/(v+w)) f(u)g(z) du dz.

Taking absolute values first bounds the total absolute output by the product of the two input L¹ norms. The formula holds for signed profiles and defines an output almost everywhere. With φ=1 the output integral equals the product of the two integrals. Pointwise addition of profiles adds those same readings. The signed total need not equal energy.

For equal speeds the output is twice the ordinary convolution evaluated at twice the recorded coordinate. The factor of two in the coordinate changes which readings are preserved on reuse. In probability language the normalized positive case is a distribution of the midpoint of two independent samples. [Bartoszek, Domsta and Pułka, Definition 3](https://link.springer.com/article/10.1007/s40840-017-0575-8) give this midpoint rule within a more general family that includes noise. This is an established operation.

## Exact example

Use v=w=1. Start the right mover at −1 and the left mover at 1, measuring the left edges of their two adjacent blocks. In a unit-speed linear wave equation these can be traveling velocity profiles with matched strain of opposite signs for the two directions. The two alternative right movers have the same integrated velocity and the same integrated squared velocity. These are prescribed traveling waves on the line. The [finite string comparison](STRING.md) uses a different boundary preparation.

| Right mover | Output at x=1/8 | Integral over [0,1/8] | Total | Center of output |
|---|---:|---:|---:|---:|
| 3 then 1 | 9/2 | 9/32 | 1 | 3/16 |
| 1 then 3 | 3/2 | 3/32 | 1 | 1/4 |

Ending the detector window at tick 1 halves both quoted point readings. Replacing the packets by (2,−2) and (2,2) gives a zero-total answer with a positive lobe and a negative lobe. A local receiver still sees motion. An empty first packet would erase both lobes.

One implementation computes exact time intersections at all changes of slope and integrates the resulting piecewise linear profile. Another cuts rectangles in the two input coordinates by position windows. Both use rational arithmetic. The checks include varied speeds, signed inputs and independent finite receiver windows.

## Which direction is the input indexed?

Here each profile is indexed by its spatial coordinate at time zero. If a laboratory specifies two input **time traces** F(t−x/v) and G(t+x/v) instead, one of those axes has reversed. At equal speeds a time integral at each location then gives ∫F(s)G(s+2x/v)ds, a cross-correlation for real signals. A spatial integral at a fixed time gives v∫F(s)G(2t−s)ds, a convolution. Test with different asymmetric inputs to expose a reversal.

[Kino's acoustic convolver design](https://patents.google.com/patent/US3816753A/en) uses opposing waves and integration over a region. [Zhang and colleagues](https://www.nature.com/articles/s41467-026-74291-7) report a chip measuring optical autocorrelation with a detector array. These are useful comparisons for the role of the detector. The input conventions and physical interactions matter.

## Observer work

A linear detector on a sum of two unaltered waves sees only a sum. The bilinear overlap reading already contains multiplication at each point. The motion routes contributions to particular locations. The next question is whether the requirement that multiplication group consistently singles out the total as a reading of the resulting field.
