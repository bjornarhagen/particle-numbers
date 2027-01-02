# Two visible differences predict a different part of the spectrum

Experimental · [Visible test](OPTICAL_PREDICTION.md) · [Infrared test](OPTICAL_INFRARED.md) · [Verifier](optical_closure.py) · [Control](optical_closure_check.py)

If two transitions start at the same upper level, their difference should depend only on their lower levels. This is the familiar [Ritz combination principle](https://physics.nist.gov/PhysRefData/ASD/Html/lineshelp.html). It supplies a test independent of the assumed power law.

Use reciprocal vacuum wavelengths as units of energy difference. Write Bₙ for n → 2 and Pₙ for n → 3. For either n = 7 or 8,

    Pₙ = Bₙ − B₃.

Thus one can predict both infrared wavelengths using three visible troughs and **no fitted exponent**. A common wavelength scale cancels from fractional errors. A common frequency offset spoils the comparison with B₃ but cancels in B₇−P₇ = B₈−P₈.

## A rival with exactly the same visible output

Give every level two copies separated by δ B₃. Preserve the copy for all visible transitions. Allow only the upper copy of 7 to reach the lower copy of 3, and the lower copy of 8 to reach the upper copy of 3, for the two selected infrared transitions. The imposed shifts are +δ B₃ and −δ B₃. We chose δ = 1/80 for a detectable disagreement, with no claim of a known physical splitting.

| Infrared wavelength divided by red | Shared levels, ideal p = 2 | Crossed copies |
|---|---:|---:|
| 7 → 3 | 49/32 | 3920/2609 |
| 8 → 3 | 16/11 | 40/27 |

## Smallest adjustment to fit five readings together

Allow each true wavelength to differ by at most a fraction η < 1 of the selected wavelength. Set

    D = (B₃, B₇−P₇, B₈−P₈)
    R = (B₃, B₇+P₇, B₈+P₈)
    k = (1, 1−δ, 1+δ).

For |δ| < 1 divide D and R coordinate by coordinate by k, giving d and r. Reciprocal intervals give the possible values of the shared red wavenumber as (dᵢ ± η rᵢ)/(1−η²). These three intervals use disjoint readings. They must have a common point and that condition suffices, since each interval can attain every intermediate value. Here the centers are positive. Pairwise intersection suffices for intervals on a line, so

    η* = max over i < j of |dᵢ−dⱼ|/(rᵢ+rⱼ).

Each ideal example takes over 0.53% tolerance to fit the other rule. With δ = 0, ignoring the red reading checks the offset-insensitive relation alone. This calculation addresses selected centers, independent adjustment bounds and specified transitions. Copies that preserve their index on both branches are still invisible.
