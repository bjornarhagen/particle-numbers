# 298 · Three and four turns in identical cloud pictures

**One cloud can have three turns and another four with the same brightness at every point.** Both have the same local charge, energy density and current magnitude at launch. Their total linear and angular momenta are zero. Viewed down the axis, even the first three time derivatives agree in every pixel.

One local measurement can separate them immediately. Measure the part of the phase current that goes **around** the axis. Some of the same energy can go into changing the arrows **outward** from the axis instead. Brightness misses that distinction.

## How to make the pair

Take the two-field equations of [04](../04-core/), without damping. Prepare the second field as two identical bright tubes, one above the other, each wrapped around the vertical axis. All the arrows turn in time at the same initial rate, 3/4 radian per time unit. The first field starts uniform and still. These are launches, with no assumption of lasting stability.

In the upper tube give the arrows n turns on every circular walk around the axis. Also let the direction change by p times the change in log radius on walking outward. Reverse **both** spatial changes in the lower tube. This cancels the angular momentum. We choose n and p before release.

| Upper tube | Turns n | Radial coefficient p | Squared phase slope at radius ρ |
| --- | ---: | ---: | ---: |
| First | 3 | 4 | 25/ρ² |
| Second | 4 | 3 | 25/ρ² |

The two directions of change are perpendicular, so the energy sees n²+p². This explains why simply increasing n with p held fixed can give a misleading impression of which properties reveal n. In [09](../09-turns/) the steady profile search also changed the radius. In this experiment we keep the amplitude profile fixed.

## Which measurements separate the clouds?

Write I for brightness, H for its volume integral and q for charge density. Use the phase current j = Im(conj(v)∇v), whose divergence is the time derivative of q here. The [exact comparison](clouds.csv) uses ρ=3 at height 2 inside the upper tube.

| Local reading at launch | Three turns | Four turns |
| --- | ---: | ---: |
| I | 1/16 | 1/16 |
| Second time derivative of I, divided by I | −551/8 | −551/8 |
| First time derivative of q, divided by I | 32/9 | 8/3 |
| Third time derivative of I, divided by I | 32/3 | 8 |
| Azimuthal component of j times ρ/I | 3 | 4 |

The last reading gives the signed count directly anywhere bright in the upper tube. It requires a spatial derivative, a known axis and calibrated brightness. For an arbitrary phase it measures a local slope. In our family that slope around the circle is constant. The two local brightness derivatives in the table also give the absolute count if we know the launch envelope and rotation rate. The second gives n²+p² and the third gives p.

## When we look down the axis

Add brightness through both tubes at each image location. The third time derivative has opposite signs in the two tubes, so it cancels. Weighting the top three times as strongly as the bottom removes this cancellation.

With equal weights the fourth derivative of H differs. The [calculation](PLAN.md#what-does-a-camera-miss) gives

    fourth derivative at three turns − fourth derivative at four turns
      = 224 ∫ (A_ρ/ρ)² d³x,

where A is the starting amplitude and A_ρ its radial derivative. Dividing by H gives about 218. For 19 and 49 turns with radial coefficients exchanged the corresponding gap is about 63,578. Both comparisons use the same calibration. Given the launch family, the second and fourth derivatives of H together determine |n| even without knowing p. The fourth-order difference in brightness at short times is suppressed by a factor t⁴/24. No finite exposure accuracy or waiting time has been established.

Reflect the entire launch across the horizontal midplane. This negates n and p and leaves the projected brightness movie unchanged for as long as both solutions exist.

**A further consequence.** Before time one even a view resolving height can miss the sign of n. Until then the two disturbances cannot meet. For each tube alone, a rotation about the axis multiplies v by a constant phase and leaves u unchanged, by uniqueness. Brightness is therefore axisymmetric. Reflecting a vertical plane through the axis flips n alone and preserves brightness. This applies separately to both tubes while they are apart.

For that last argument, disturbances travel at most one length unit per time unit. On a backward light cone subtract the two smooth solutions and integrate half the sum of the squares of the difference, its time derivative and its gradient over the shrinking balls. The boundary flux is nonpositive by twice the product bound. The force is Lipschitz on the bounded field range there, so the energy derivative is at most a constant times that energy. Zero difference on the base forces agreement throughout the cone. The initial tube supports are separated vertically by two units.

## Checks

Run `python run.py 298` or `python -B experiments/298-carrier/check.py --details`. All 48 launches and eight [comparisons](controls.csv) passed the [planned checks](PLAN.md#tests-before-scoring). The [driver](carrier.py) integrates polynomial products after integration by parts. The [checker](check.py) differentiates the spatial field twice with the launch operator and then integrates the local fourth derivative. Both use exact fractions. These are continuum calculations at launch. No new time-stepping experiment was run.

In the launch table `H_scaled` means H/(4π). Suffixes `_I` and `_H` mark division by I and H. Numbers in column names indicate time derivatives. In the comparison table each difference uses the first launch minus the second, with brightness derivatives divided by H.
