# Can a smooth chain do the same calculation?

Experimental · 1 January 2027 · [Discrete apparatus](HANDOFF.md) · Based on [METER](https://github.com/bjornarhagen/particle-numbers/blob/48b779335cb7ff689f09501ded8429ab4fa62030/followups/moving-numbers/METER.md) and [POLYNOMIAL](https://github.com/bjornarhagen/particle-numbers/blob/48b779335cb7ff689f09501ded8429ab4fa62030/followups/moving-numbers/POLYNOMIAL.md).

**The integer rule alone does not determine how a mechanical chain will compute.** We can match every force value used by the discrete calculation and preserve momentum and mechanical energy in continuous time. With one pulse from each side, some of these chains provably miss at least one of the two prescribed readings. They include infinitely differentiable springs that respond to every nonzero displacement.

For the discrete answer (2, 1), the sum of the ten center samples must be 4. An energy and travel-time bound puts it below **3.89** for a whole class of continuous springs. Separately, the original clipped cubic with only its rounding removed gives approximately **(8.46, 3.90)** on the 3 and 5 launch under time refinement. A continuously differentiable interpolation gives **(12.33, 2.23)**. Both give (8, 15) at one step per tick. The integer theorem still holds on its stated domain.

[Run the checks](mechanics.py) · [Numerical evidence](mechanics.txt) · [Predictions and sequence of tests](#prediction-recorded-before-simulation)

## What the observer measures

Use a free path with sites −R through R. Let qᵢ be a scalar displacement and uᵢ=qᵢ₊₁−qᵢ a signed difference. Neighbor identities stay fixed even if displacements cross. For a window ending at H define

    Lᵢ = sum of uᵢ(t) for integer t from 0 through H
    S = L₋₁                 P = (L₀−L₋₁)/2.

Thus L₀=S+2P. For the polynomial test replace L₀ by each coefficient link's sum. These are sums of samples at a fixed cadence. Taking more integration steps between samples never changes the reader.

Prepare the left and right trains as in the linked studies. For one pulse each, put unit gaps on edges −5 and 5, with both central positions zero. The preceding preparation row q⁻ places both pulses one edge farther out. The integer unit is 8080 grid steps. Every attained integer gap in normalized units receives its sign as the normalized kick, including zero. The original cap gives 480/6 + (480/24)³ = 8080. The integer trajectories alone place no constraints on the force between adjacent normalized integers.

## From ticks to mechanics

Choose a displacement scale ℓ, time scale T and common mass m. Physical displacement is ℓq, physical time Tt and bond force (mℓ/T²)f(u). The dimensionless continuous model is

    qᵢ″ = Aᵢ(q) = f(uᵢ) − f(uᵢ₋₁)
    W(u) = integral of f from 0 to u
    E = Σ vᵢ²/2 + Σ W(uᵢ)          momentum = Σ vᵢ.

The missing end forces vanish. Opposite forces cancel in the total acceleration. Differentiating kinetic energy gives −Σ f(uᵢ)uᵢ′, canceled by the potential derivative. The units of E and momentum are mℓ²/T² and mℓ/T. Numerical energy errors are measured against this exact conservation law.

Choose the centered initial velocity v(0)=q(0)−q⁻+A(q(0))/2. The preparation row specifies the launch. It need not equal an actual mechanical position at t=−1. Use the [Störmer–Verlet update, Hairer, Lubich and Wanner, §1](https://www.math.mcgill.ca/gantumur/docs/down/gniverlet.pdf#page=3). A velocity half-kick, displacement step and final half-kick of step size h give

    q(h) = q(0) + h v(0) + h² A(q(0))/2
    q(t+h) − 2q(t) + q(t−h) = h² A(q(t)).

At h=1 the first row equals 2q(0)−q⁻+A(q(0)). For normalized integer starting rows, every later position is integral. Thus all interpolations below produce identical sampled trajectories at this step size. On refinement q(0), v(0), ℓ, T, m and the force function remain fixed. No rounding is applied. The clock, links, saturation and initial state are all supplied.

For positive u take the following forces and extend oddly. Each equals 1 above u=1.

* **Elastic** uses (3u−u³)/2 up to 1.
* **Slack** uses zero through a=7/8 and 3z²−2z³ above a, with z=(u−a)/(1−a) up to 1.
* **Narrow** uses the same rule with a=15/16.
* **Weak** mixes 0.99999 narrow with 0.00001 elastic.

These examples are continuously differentiable. A two-site test with u=1/2 and zero velocities distinguishes elastic from slack. Its initial gap acceleration is −2f(1/2), equal to −11/8 for elastic and zero for slack. Unit-step trajectories with integer starting rows cannot distinguish them.

A fifth control retains the clipped cubic itself, removing only rounding. In normalized units it uses f(u)=u/6+(8080²/24³)u³ for |u|≤480/8080 and the sign outside. The law is continuous with a corner at the cap. W is the integral of the polynomial up to the cap and grows linearly thereafter. All five laws match the original rule on these unit-step trajectories.

## Exact obstruction for the original one-pulse reader

Use D=5, capacity one and H=9. At launch sites −5 and −4 have velocity −1/2, sites 5 and 6 have +1/2, all others zero. Both halves start with kinetic energy 1/4 each. No reflection symmetry of the endpoints is needed.

### First consider narrow

Its potential at 1 is 1/32, the area under the rising ramp. Until the center link transmits force each half keeps energy 9/32. No site can then move faster than 3/4. At any time the total energy is 9/16. Since W(u)=|u|−1+1/32 beyond unit magnitude, every gap satisfies |u|≤49/32.

For k=4,3,2,1,0 let tₖ be the first time any edge |i|≤k reaches |uᵢ|=15/16, or infinity if none does. The nested times increase as k decreases. Until t₄ every interior site from −3 to 4 is stationary. A front site must move at least 15/16, so t₄≥5/4.

At each next step through k=3,2,1 the outer site of a new edge starts from rest at tₖ₊₁. The inner site remains still until tₖ. Deeper edges cannot open first since both their endpoints remain still. The moving endpoint has acceleration magnitude at most 1 and speed at most 3/4. Integrating min(s,3/4) shows that traveling 15/16 takes at least 13/8. Consequently

    t₁ ≥ 5/4 + 3(13/8) = 49/8.

The two center sites stay at rest until then. While the center is slack their accelerations have magnitude at most 1 each. Its gap through tick 7 cannot exceed (7−49/8)²=49/64, too small to leave the slack range. Ticks 0 through 6 contribute zero. The global energy bound covers ticks 8 and 9. Thus

    L₀ ≤ 49/64 + 2(49/32) = 245/64 < 4.

Even if errors in the two outputs compensate, at least one of |S−2| and |P−1| must be at least 11/192.

### The same failure persists with positive stiffness near zero

Suppose f is odd, nondecreasing, continuously differentiable, saturated at ±1 for |u|≥1 and bounded in magnitude by η=0.00001 through |u|=15/16. Assume W(1)≤1/32+η. Weak satisfies all these conditions. Use the same first times tₖ, stopping each estimate at time 7 if necessary.

1. Total energy 1/2+2W(1) bounds all speeds by 1.1. Until the first center threshold, each half excluding the center spring exchanges power through that link of magnitude at most 1.1η. Its energy through time 7 stays below (0.751)²/2 because 1/4+W(1)+7(1.1η) is smaller. Hence speed is bounded by V=0.751.
2. Any initially resting site between two below-threshold links has acceleration at most 2η in magnitude while both remain there. Through time 7 this permits drift b=49η and speed c=14η. Since 1.24V+b<15/16, t₄>1.24. An interior edge with both endpoints subject to the drift bound cannot open.
3. For k=3,2,1 the outer endpoint until tₖ₊₁ satisfies the drift and speed bounds just given. From then until tₖ its acceleration is bounded by 1+η. The inner endpoint keeps its drift bound. In s=1.62 more units of time the entire gap is bounded by

       2b + integral from 0 to s of min(V, c+(1+η)x) dx
       = 2b + Vs − (V−c)²/(2(1+η)) < 15/16.

   Therefore t₁>1.24+3(1.62)=6.10.
4. At integer times 0 through 6 the center gap has magnitude at most 2b. Through time 7 the last two endpoints have at most 0.90 time after t₁. The gap is bounded by 2b+2c(0.90)+(1+η)(0.90)²<0.812. This bound precludes any earlier crossing of the center threshold. At all times the energy bound gives |u|≤1.5+W(1).

Combining these bounds yields L₀ ≤ 7(2b)+0.812+2(1.5+1/32+η) < **3.89**. The checker verifies the rational inequalities. The argument about motion is a hand proof.

The class includes infinitely differentiable examples. Set B(x)=exp(−1/x) for x>0 and zero otherwise, and J(x)=B(x)/(B(x)+B(1−x)). All derivatives of B tend to zero at the join because powers of 1/x times the exponential vanish. Replace the ramp by J(z). Its area remains 1/2 by J(z)+J(1−z)=1. Mix in a fraction η of the odd function 2J((u+1)/2)−1. This has positive slope throughout (−1,1), preserves saturation and meets the bounds. The numerical runs use the simpler cubic ramps.

## Two other exact checks

**Full trajectories.** For the single-pulse launch on each side, take any continuous force bounded by 1 in magnitude with f(0)=0. Define X(t)=Σ qᵢ(t) over sites i≤−4. Then X″=f(u₋₄). The second difference X(2)−2X(1)+X(0) is the integral of f(u₋₄(t)) against the triangular weight 1−|t−1| on [0,2], by integrating twice. The weight has area one. The discrete launch needs this difference to be 1 because edge −4 first carries a unit at tick 1. The continuous integral is strictly less than 1 since the gap starts at zero. This rules out matching the entire position record even if the initial velocity is freely chosen.

With the centered launch and elastic force, |u₋₄′(0)|=1/2 and |u₋₄″|≤4, hence |u₋₄|≤1/4 through time 1/4. Here |f|≤3/8. The loss in the weighted integral is at least (5/8)∫₀¹ᐟ⁴ t dt = 5/256. The literal clipped cubic also admits a quantitative bound. Through time 1/16 the gap magnitude is at most 5/128 and the force magnitude below 1/3, giving a deficit at least 1/768. A different trajectory could still give the same two output sums, which is why the reader bound above matters.

**Longer path.** At D=32 with one pulse each, H=36 and the 7/8 slack law, the reader stays exactly zero in continuous time and under Verlet refinement with h≤1/8. To reach the threshold on any edge |i|≤2 requires at least 29 advances after the first threshold in |i|≤31. Until each advance only one endpoint of the next edge can move. It starts from rest with acceleration bounded by 1. In elapsed time s it moves at most s²/2, or s(s+h)/2 for the discrete steps by summing the velocity increments. At s=36/29 even the latter bound is below 7/8. There is insufficient time for 29 advances. Edges −2 through 2 remain below threshold and the three observed sites stay at rest. At h=1 the discrete answer is (2,1).

## Numerical checks

Run `python3 -B mechanics.py` with assertions enabled and the standard library. The script first replays the original clipped and rounded integer law. In a separate comparison against revision 48b7793, both launch rows and the integer output matched the original scripts for all seven launches. It integrates the mechanical system with velocity Verlet on sites. A separate [classical Runge–Kutta implementation](https://www.phys.uconn.edu/~rozman/Courses/m3510_19f/downloads/runge-kutta.pdf#page=4) initializes gaps directly and uses uᵢ″=f(uᵢ₋₁)−2f(uᵢ)+f(uᵢ₊₁). The comparisons below are numerical evidence. The step comparisons give no certified error bars.

| 3 and 5, elastic | S | P | Maximum sampled energy error |
|---|---:|---:|---:|
| 1 step per tick | 8 | 15 | 0.5 |
| 2 | 11.37476 | 3.15749 | 0.268 |
| 16 | 12.32046 | 2.24664 | 0.00474 |
| 128 | 12.33343 | 2.23309 | 0.0000743 |
| 256 | 12.33359 | 2.23293 | 0.0000185 |

Here E(0)=8.5 and momentum is 2. At 256 steps per tick, doubling the radius from 40 to 80 changed neither reading at eight decimals. The last two resolutions differ by at most 0.000161. The gap solver at 128 steps per tick agreed with the finest site result within 0.000054. All observed momentum errors were below 10⁻¹⁰. The fixed thresholds in the predictions were met.

| Test | Unit-step target | Refined reading |
|---|---|---|
| Empty, elastic | 0, 0 | 0, 0 |
| One sided, elastic | 1, 0 | 0.709, 0.072 |
| One each, elastic | 2, 1 | 1.419, 0.374 |
| Packed 3 and 5, slack | 8, 15 | 13.889, 1.596 |
| (2+x)(1+2x), elastic | 6, 2, 5, 2 | 6.796, −1.035, 0.598, −1.035 |
| One each, narrow, H=9 | 2, 1 | 2.741, −0.167 |
| One each, weak, H=9 | 2, 1 | 2.741, −0.167 |

The first five rows use H=17 and 256 subdivisions. The last two use 512 subdivisions. They give center sums 2.40769 and 2.40775. Replacing the centered velocity with q(0)−q⁻ on the packed elastic case also changes the initialization at h=1. The refined result becomes (12.278, 1.699).

**Clipped cubic control.** Keeping the original force shape gives (8.46508, 3.89855) at 512 subdivisions and (8.46304, 3.90027) at 1024. At 1024 subdivisions doubling the radius changed neither reading at eight decimals. The separate gap solver at 512 gave (8.46228, 3.90092). All three comparisons meet the 0.01 criterion. The largest sampled energy error fell from 2.484 at one step per tick to 0.00003476 at 1024. This control tests the literal cap and cubic, independently of the chosen smooth ramps.

A stability check helps interpret the coarse step. Linearizing about rest, a path Laplacian mode of eigenvalue λ has step recurrence with characteristic equation r²−(2−h²f′(0)λ)r+1=0. At h=1 the elastic slope 3/2 makes at least one mode unstable on 81 sites. The alternating ±1 vector has Rayleigh quotient 4·80/81, giving a lower bound on the largest λ, and h²f′(0)λ>4 forces one root outside the unit circle. Exact integer inputs avoid fractional disturbances. Weak has slope 0.000015 and λ≤4 by summing (x−y)²≤2(x²+y²) over links. Its nonconstant linear modes have roots of modulus one at h=1, yet the reader bound still applies.

The full check uses 21,564,320 link evaluations for evolution, including integer replay, plus measurement and diagnostic work. A Verlet run needs 2R(1+H/h) link evaluations and storage proportional to R plus the accumulated outputs. Each run is serial. The original unary input and external accumulators remain.

## What to carry forward

The one-tick map can be a valid discrete model in its own right. Recovering its arithmetic from autonomous mechanics is a separate requirement. These examples exclude particular force classes with a fixed launch and sampling rule. They leave open other clocks, force scales, observer windows and launch preparations. They make no claim about empirical particles, fundamental constants or projective arithmetic.

For later tests, specify the sampled observable and the physical units before refinement. Compare at least two laws agreeing on every visited discrete input. Check a fractional displacement separately, use a second solver and seek a bound directly on the observer. A next test could ask whether an independently measured small-displacement response and a fixed energy budget suffice to predict a useful sampling window on a new launch.

## Prediction recorded before simulation

The following entries preserve the order of the predictions. The proofs and results now appear above them. Each entry was written before its corresponding simulations.

Use the same physical data and integer-time position measurements through tick 17. Test the packed 3 and 5 launch, the empty and one-sided (1,0) controls, the (1,1) collision and the (2+x)(1+2x) launch. Use a free path of radius 40. Check radius 80 on the main packed launch. Replace sign by the continuously differentiable odd spring f(u)=(3u−u³)/2 for |u|≤1, saturated at ±1 outside. Use the centered velocity at launch. I predict the exact integer results at a one-tick position Verlet step. On refinement at least one packed 3 and 5 output should differ from its target by over 0.1, with the error persisting across the last two refinements. Compare 1, 2, 4, 8, 16, 32, 64, 128 and 256 steps per tick. Require the last two readings to agree within 0.01 and the last radius check within 0.01 before interpreting this as numerical evidence. Check total momentum, energy drift and computational cost. A second continuously differentiable force and an alternative initial velocity are sensitivity controls. No fitting of gain, spacing, timing or window. Distinguish the full trajectory test from the two-output test.

**Additional prediction before simulation.** Choose the second spring to have zero force through |u|=7/8, a cubic smoothstep to one at |u|=1 and the same ±1 saturation. Use the uncentered backward difference for the alternative velocity. Also move both one-pulse fronts out to distance D=32, observe through D+4=36 (capacity one), radius 80. The second spring should give exactly (2,1) with one step per tick and (0,0) with at least eight steps per tick, as well as in continuous time. This last prediction comes from a propagation bound below.

**Follow-up after the initial runs.** The long-distance test led to a stronger bound below using conservation of energy. The launch stays at D=5 and the window is the original capacity-one window, ticks 0 through 9. For two single pulses, change the second spring's threshold from 7/8 to 15/16. I predict that the continuous sum of center gap samples at these ten integer times is at most 245/64, below the required 4. Check this separately at 128, 256 and 512 subdivisions. This deduction came after seeing results for a different spring. The new case has yet to be simulated.

**Robustness prediction before the follow-up run.** Mix the 15/16 spring with a fraction 0.00001 of the first spring. Now every nonzero gap transmits some force. The proposed bound on the same ten center samples weakens to less than 3.89. Check this mixture too.

**Literal force check after the other runs.** Drop only the rounding in the 8080-scale clipped cubic. This gives a continuous force with a corner at its cap. I predict a departure of more than 0.1 in at least one output of the packed 3 and 5 launch, H=17. Compare 128, 256, 512 and 1024 subdivisions at radius 40, then 1024 at radius 80 and the gap solver at 512. Use the same 0.01 agreement threshold for the finest two steps, radius change and gap comparison. In case of disagreement report this case as unresolved at the stated resolution.
