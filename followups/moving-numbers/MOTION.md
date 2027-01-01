# Which part of the product belongs to the collision?

Experimental · [Motion check](motion.py) · [Separate rank and area checks](areas.py) · [Two trains](TRAINS.md)

**A product can appear in the total motion even when the ordinary linear wave equation runs the experiment.** This makes it a poor test for a special arithmetic law. The distribution of the signal among sites and between different physical quantities gives a better test.

Use normalized position z, velocity v(t)=z(t)−z(t−1), gap hᵢ=zᵢ₊₁−zᵢ and force f(h). Begin with a positive unit gaps moving right and b positive unit gaps moving left, all distinct, with the right movers to the left of the left movers. Write N=a+b. Use zero background on the infinite path, with stationary outer plateaus −a and b, or a sufficiently long free path. Stop after separation and before any boundary disturbance.

## A control from the endpoints

Form Q(t)=Σᵢ zᵢ(t)vᵢ(t). Updating each velocity by f(hᵢ)−f(hᵢ₋₁) and summing by parts gives an exact discrete virial identity

    Q(t+1)−Q(t) = Σᵢ vᵢ(t+1)² − Σᵢ hᵢ(t)f(hᵢ(t)).

Suppose the velocities at each end of the experiment are those of separated trains of unit gaps moving one step per tick, the counts unchanged and the two trains now in reversed spatial order. Every moving gap at j gives vⱼ=−1 on arrival from the left or vⱼ₊₁=+1 on arrival from the right. All other velocities vanish. Initially Q sums 1 through a and 1 through b. At the end the a right movers sample values higher by b and the b left movers values lower by a. Thus Q drops by 2ab, irrespective of the exact outgoing spacings. Consequently

    D = Σₜ (N−Σᵢ vᵢ(t+1)²)/2
    S = Σₜ (Σᵢ hᵢ(t)f(hᵢ(t))−N)/2
    D + S = ab.

Here D is the integrated deficit of kinetic energy relative to the separated trains. S is half the excess of force times extension. Neither term is generally a conserved quantity. The endpoint assumptions matter.

| Path law | D | S |
|---|---|---|
| Calibrated saturation, f=sign(h) | all ab pairs | 0 |
| Linear, f=h | pairs starting an odd distance apart | pairs starting an even distance apart |

For saturation the [ordered solution](GAPS.md) stays nonnegative and sums to N. Thus Σhf=N. In the linear path each even-distance pair occupies the same gap on exactly one row, adding two to Σh². An odd-distance pair crosses between adjacent gaps, cancelling its two contributions to one site velocity. The same incoming trains can therefore shift the signal between the two columns.

## When does the motion change?

Use the [rank offsets](TRAINS.md). In the transformed coordinates the right movers have one parity and the left movers the other. At one update a pair one step apart in the transformed coordinates exchanges order. Both sorted positions stay fixed. All other sorted positions move by one. Subtracting fixed offsets leaves these rank movements unchanged.

There is no duplicate moving step across a physical link between gaps. In a stack, transformed positions are consecutive and directions alternate. Only the outermost rank can leave in each direction. Opposite steps attempting to exchange two adjacent physical gaps would be at transformed distance one or two. Opposite parity forces distance one, so those ranks stay still. By summing gap changes from the stationary left end, each actual step therefore gives exactly one nonzero velocity of magnitude one. If Zₜ transformed pairs exchange order on this tick,

    Σᵢ vᵢ(t+1)² = N−2Zₜ.

A meeting on a single gap and a passage between adjacent gaps have the same kinetic contribution. Only the former produces a hold in the gap record. For example two units starting at −1 and +2 pass without a hold. The kinetic deficit is still one.

## Is this a mechanical energy scale?

Even the potential assigned to the integer force needs a convention. Interpolate F between adjacent nonnegative integer distances i and i+1 by F(i)+(F(i+1)−F(i))sʳ, where 0≤s≤1, and extend oddly. Both r=1 and r=2 match every original integer sample. Saturation starts at 480. With M=8080, integrate this interpolated force from zero to M|h| and divide by M². On integer gaps the result is

    U(h)=|h|−c·1[h≠0],    c=(480M−area from 0 to 480)/M².

The two choices give c=289919/6528640 and c=870161/19585920. For a nonnegative row the total potential exceeds the separated value by c times the number of units in excess of one per occupied gap. Across the experiment this sums to 2c times the number of held encounters. The effective sign potential |h| would give c=0. The trajectory alone cannot select this constant.

For a single held pair the kinetic deficit on the exchange tick is one and the contemporaneous excess potential is c, so even their sum differs from its incoming value. The same conclusion holds with the effective sign potential. Discrete mechanical methods can preserve momentum without conserving this energy exactly. [Marsden and West](https://authors.library.caltech.edu/records/1h96d-ymc40) review the wider variational setting. The identities here follow directly from the update, with no smoothness assumption at a force threshold.

The [position reader](POLYNOMIAL.md) distinguishes the calibrated and linear paths by where and how long gaps overlap. Squaring velocities is already a nonlinear operation by an observer. Recovering a total this way does not show that a moving system has produced a reusable multiplication output.
