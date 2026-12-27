# 279 · Three adaptive directions are enough and two can fail

**Three is the exact minimum to guarantee the winding magnitude** of a normalized pure d orbital on a specified zero-free great circle. Each setting gives the full exact angular momentum distribution on identical copies. The axis of a later setting may depend on earlier lists.

* [272](../272-adaptive/) identifies the entire state up to overall phase with three settings. The third needs only one outcome probability.
* [273](../273-twoaxes/) rules out two settings starting at the target normal. [278](../278-oblique/) rules them out for every strictly oblique start.
* This study treats a perpendicular start. For a fixed first axis, one list defeats **every choice** of second axis, with different pairs of states allowed at different choices.

This is a guarantee problem in a fixed angular model. It assumes exact probabilities and imposes no minimum distance from zero beyond a zero-free path. It covers neither arbitrary quantum measurements nor the number of physical copies needed for estimation.

## A concrete example for one pair of axes

This illustration was derived after the plan. Take the orbital around the circle (0,cos θ,sin θ). Both states give these same probabilities.

| Measurement axis | +2 | +1 | 0 | −1 | −2 | Divide by |
|---|---:|---:|---:|---:|---:|---:|
| +z | 48 | 75 | 200 | 75 | 48 | 446 |
| −x | 303 | 120 | 125 | 120 | 447 | 1115 |

One field winds twice. The other stays on or below the real axis and makes no turn. The second axis is the target normal with opposite orientation. Using +x instead just reverses the five entries.

Here is a way to verify it. In the [270 basis](../270-dipole/PLAN.md#coordinates-and-the-ellipse) take coefficients (εu,εv,1,εw,εz₄) before normalizing, with ε=√6/5. Use the sums and differences R=u+z₄, U=u−z₄, S=v+w, V=v−w.

| State | R | U | S | V |
|---|---|---|---|---|
| A | 0 | 2i | 12/25 + i√(25/4−144/625) | 0 |
| D | (6+8i)/5 | 0 | 3i/2 | 2 |

Thus |u|=|z₄|=1 and |v|=|w|=5/4. The squared norm of the coefficient vector is 223/100. The real spin rotation of the plan at π/2 gives the five unnormalized amplitudes, in order,

    (√6+εR−2εS)/4,     ε(U−V)/2,
    (−1+(3/5)R)/2,
    ε(U+V)/2,           (√6+εR+2εS)/4.

Squaring the moduli and dividing by the norm squared gives the second row of the table.

On the target circle with Y=cos θ and Z=sin θ, the field up to a positive factor is

    √(2/3)(2Z²−Y²) − εRY² − 2i εS YZ.

For A the imaginary part vanishes only on the two axes. The real part is positive at Y=0, negative at Z=0. Both crossings of the positive real ray are upward, so W=2. For D the imaginary part is −8εY²/5. The field touches the positive real ray at Y=0 and never vanishes. Thus W=0.

## Why a different second choice still has an obstruction

The [proof](PLAN.md) uses the same form of first list for every sufficiently small positive ε. It gives no numerical ceiling. The value √6/5 in the illustration applies only to the two displayed axes.

With the central coefficient alone the wave is real and has two simple zeros on each half-circle. Small imaginary contributions can send those two crossings past opposite sides of the origin. That changes the size of the winding while leaving room to match a second set of probabilities.

At most azimuths a reflection hides the change. On the exceptional meridians, most tilts see only real parts to first order. Three inclinations require extra work. At repetition, at cosine 1/√3 and at a right angle, some signals shrink faster than others. The proof rescales the weak readings separately, including when the tilt itself varies with ε. For each limit, two states agree and the second state's four readings can still vary independently as its phases change. This last condition lets the phases adjust to make the readings exactly equal for small positive ε.

## Checks

All 17 limiting pairs and 20 controls passed. [limits.csv](limits.csv) records the determinant sign at the second state. The parameter is the scaled shift d except in the right-angle rows, where it is T from the plan. The five right-angle ties for the first state's y test are deliberate. Perturbing that state alone resolves the tie and loses equality. A local inverse supplies the matching adjustment to the second state for sufficiently small changes. The tested perturbation size itself carries no such guarantee.

Run `python -B check.py --details` here. The driver uses exact sums of square roots and full angular derivatives. The checker works in local real coordinates and verifies the determinant signs. The finite computations concern the limits. The existence of exact matches over every possible angle follows from the analytic argument.
