# A shared spatial offset imitates a different product

Experimental · [Four locations](FOUR.md) · [Calibrating strain](alignment.py) · [Translation check](cubic_shift.py)

**Moving the four receivers together can make an ordinary one look like one with a hidden minus one.** To leading order in the calibrated readings, an offset u in s sends the intended triple (a,b,c) to

    (a, b, c − (392a+14b)u).

An offset of 1/392 therefore sends (1,0,0) to (1,0,−1). This is an ambiguity of the three reported numbers. It does not establish equality of the four original samples or the rest of the field. It assumes a positional shift at a common observation time.

## Where the extra term comes from

For the [four-pulse carrier](FOUR.md) the cubic coefficient is unchanged by translating its argument by u. The quadratic coefficient gains three times u times the cubic coefficient. Thus the normalized second separation moment loses u times the first. Transforming to integer coordinates gives the expression above. The shift appears only in the third target at leading order. A common average of translations has the same effect with u replaced by its mean.

## A fifth reading on the same device

Consider point sensors with one unknown common offset |u|≤1/112. Place an additional probe for q₀ at the center of the first rise, nominal s=3/56. All five positions have the same offset. Use ε=1/(2048N), and the same capacities and velocity tolerances as in the four-point proof. The new strain probe can have additional absolute error up to 1/(200N²).

The carrier rises as 3z²−2z³ with z=(s−1/28)28 on the first ramp. Under the allowed shifts z lies in [1/4,3/4]. Its slope with respect to s is at least 63/2. The [positive series bound](MARGIN.md) with unit carrier envelope and k=1, applied to q₀ in place of the final velocity, gives |q₀−f|≤0.027 ε². This includes reaction from the multiplier pulses, even when their ordinary areas vanish.

Invert the rise by bisection, clamping outside the permitted range. Stop at bracket width 10⁻⁵/N². The estimate differs from u by at most

    [(1/200 + 0.027/2048²)/(63/2) + 10⁻⁵]/N² < 0.00017/N².

Round the first two coefficients, which have the same bounds as before independently of u. Use those integers and the estimated offset to add (392a+14b) times that estimate to the unrounded third value. Since |a|≤N² and |b|≤2N² the remaining shift error is below 0.0714. Combining with the other errors gives a total below 0.35. No assumption about the sign or magnitude of the product is needed.

The added channel measures strain and needs a nonlinear inverse and a correction at the reader. The result does not apply to unequal shifts, unknown time drift or a fifth detector whose own averaging profile is unknown. It spends extra observation and arithmetic to reduce a specific calibration cost.
