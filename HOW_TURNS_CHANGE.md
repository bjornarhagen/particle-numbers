# How a flat ring ends up with one turn

**Start with every point at 1. Give every point a purely vertical velocity. With the right two sine waves, the ring eventually wraps clockwise once and can never unwind.** [Study 156](experiments/156-persist/) establishes this for one continuum model. The reason it stays wound is better understood than the reason it first slips.

## What is turning?

Walk once around a ring of length 8π. At each position x an arrow points to a complex number u(t,x). Plot the tips of the arrows in the complex plane as you walk. The tips trace a closed curve. Its **winding** counts turns around zero, positive counterclockwise and negative clockwise. The curve can bend, stretch and cross itself without changing this integer. To change it, at least one arrow must shrink to zero.

The example uses

    u_tt + ½ u_t = u_xx + (1−|u|²)u,
    u(0,x) = 1,
    u_t(0,x) = i [2 sin(x/4) + sin(x/2)].

Neighboring arrows pull on one another. The last term pushes their lengths toward one. Damping removes energy.

## Why two waves?

Each sine alone has a mirror symmetry. The curve retraces itself in reverse, forcing winding zero whenever it avoids the origin. The combination breaks that symmetry. Flipping the sign of the second sine is equivalent to reversing the walk with a shift of its starting point. The velocity histogram and the power in each frequency stay the same, yet the final winding changes from −1 to +1.

We can see the two waves interact immediately. Write the initial velocity as i v. Differentiating the equation at launch gives

    Im u = v t + O(t²),
    Re u = 1 − v² t⁴/12 + O(t⁵).

The first three time derivatives of the real part vanish. The fourth equals −2v² from the cubic force. Squaring v produces a cross term whose sign reverses when the second sine flips. The arrows start moving vertically, then bend left by different amounts. This local expansion explains one source of asymmetry. It cannot locate the first zero or predict its direction.

## How we know the turn survives

The computation in 156 builds an approximate wave from integer coefficients. It measures how far this wave fails to satisfy the differential equation, including the higher frequencies created by the cubic term. An energy estimate bounds the error between that approximation and the exact solution.

* **At time 10**, the negative first harmonic exceeds the combined size of the other harmonics and the error allowance. We can continuously remove everything except this harmonic without hitting zero. The exact curve has winding −1.
* **At time 13**, the planned calculation also bounds the total energy by .89667. A tighter check made afterward already gives protection at time 12.

Why does energy protect an integer? A curve through zero must either stay short in radius, which costs potential energy everywhere, or travel out toward the unit circle and back, which costs energy along both paths. On this ring either choice costs more than .939. Damping can only lower the total.

[Study 173](experiments/173-arch/PLAN.md) finds the sharp cost of reaching zero. On the 8π ring it is less than 5 × 10⁻¹⁴ below 2√2/3. The cheapest radial path is one arch that rises from zero and returns to it. Its two slopes disagree where the ends join. A smooth periodic field cannot attain that cost at a zero. Even a tiny extra budget can allow a slip if we are free to choose the initial shape and velocity.

[Study 170](experiments/170-settle/) goes further. At low energy on this ring the only stationary shape with winding −1 is a circle of radius √(15/16) traced once at constant speed as x increases. Damping brings the wave to one such shape, up to a constant phase.

## Can two waves with the same energy finish with different turns?

Yes. Take two waves at energy 1.1, each making one positive turn. If the shortest arrow has length .4, the turn lasts forever. At length .02 the wave must lose it. [Study 355](experiments/355-dip/) proves both answers for the continuous 8π ring with any positive damping.

The dividing values come from a stationary wave whose arrows have a single dip in length. Its energy is about 1.1621 and its shortest arrow measures about .19963. **Below that energy**, a nonzero winding survives exactly when every arrow is longer than this critical minimum. In every other case the final winding is zero. This includes a snapshot in which an arrow has length zero.

Just above that energy, even knowing the speed everywhere can leave two answers. [Study 359](experiments/359-kicks/) starts two copies of the same stationary dip. Give the shortest arrows a tiny outward push in one and an equally fast inward push in the other. At any fixed positive damping, every sufficiently small kick gives a permanent +1 turn for the outward push and zero turns in the end for the inward push.

Both waves can still have one turn when the outcome is already certain. For example at damping 1/2 the [time 128 estimate](experiments/359-kicks/#knowing-the-answer-before-the-turn-disappears) puts the two shortest lengths on opposite sides of the dividing length, with both energies below the threshold. The first zero in the inward wave can come arbitrarily late as the kick shrinks.

[Study 366](experiments/366-escape/) gives the leading term of that wait. Write ε for the inward kick size and λ for the exponential growth rate of the one unstable motion at the dip. The first zero time differs from log(1/ε)/λ by a bounded amount as ε tends to zero. After many halvings the **average** extra wait per halving approaches log(2)/λ. The estimate leaves open how much the delay changes from one halving to the next.

At damping 1/2 that average tends to a value between **1.48597 and 1.48602** time units. [Study 369](experiments/369-mode/) also gives a way to predict the outcome near the dip. Take a signed, weighted reading of the changes in shape and velocity within three units of the shortest arrow on either side. For very small disturbances with a known bound around the whole ring, a sufficiently strong positive reading guarantees survival. A sufficiently strong negative one guarantees loss. A weak signal leaves the test undecided.

What if the initial motion in the growing direction is exactly zero? [Study 372](experiments/372-tangent/) combines two velocity changes. One turns every arrow in place and the other shifts the dip along the ring. For sufficiently small kicks at fixed positive damping, adding these directions with equal weights keeps the turn. Subtracting the shift loses it. Reversing either **whole** kick leaves its outcome unchanged. The growing motion starts at second order, doubling the leading delay coefficient in the case of loss.

[Study 373](experiments/373-span/) finds the exact growing direction on the ring. It settles the remaining slope −11.375 from 372, which loses the turn. For pure velocity kicks the same direction gives a sharp local test. Normalize its restriction to the window three units each side of the dip, and divide the reading by a known upper bound on the kick size. With error at most .01 a report of +.20 guarantees survival for sufficiently small kicks. At +.18 the same local velocity can go with either outcome.

What if the same dip repeats around the ring? [Study 376](experiments/376-periods/) finds 2m−1 growing motions for m cells in the linear equation. With two cells the fastest deepens one dip and fills the other. For two copies of the 8π dip at damping 1/2, it takes over 1.98 million time units to double its amplitude relative to the motion changing both dips equally. The linear rates alone leave the eventual turn count open.

For the [8π dip repeated m times](experiments/379-fastest/) the fastest motion alternates for every even m. Three copies cannot alternate, so a three-cell motion wins there. Double the ring to six copies and the same motion keeps its rate but drops to second place. For fixed damping the gap in growth rates between alternation and its closest competitor on even rings shrinks like 1/m².

What decides the change? [Study 382](experiments/382-transition/) computes a number R from two solutions of an equation on a single cell. On an even ring alternation loses exactly when R exceeds 4 sin²(π/m). At R=1 it wins for four dips, ties for six and loses for eight. At R=0 it wins on every even ring, but the gap shrinks like 1/m⁴. This comparison leaves the later nonlinear motion open.

At one turn per cell the [critical dip with R=0](experiments/386-crossing/) has length between 9.95 and 9.96. Its shortest arrow measures about .75 and its longest about .80. By comparison, the 8π dip runs from about .20 to .99. The critical shape is unique for each fixed phase advance greater than π.

As the dips deepen at fixed phase advance, [R decreases strictly](experiments/389-switches/). Once alternation overtakes a competitor, it stays ahead of it. For two cells it leads throughout. The same holds for four cells with three turns around the whole ring. For all other even rings with more than half a turn per cell, alternation takes first place at exactly one transition. These statements compare linear growth rates.

What happens in the [nonlinear equation with two copies of the 8π dip](experiments/392-crossover/)? At damping 1/2 start the shared motion inward with amplitude ε. Give the alternating motion amplitude ε^(1+j/2²⁴). Take ε positive and sufficiently small. At j=6 both dips deepen at first. One reverses, then returns to its original depth about 2.144 time units later. The final count is +1, as shown below. At j=7 the imbalance is smaller. Both turns eventually disappear. Reverse the shared push at j=7 and both turns survive forever.

Can the wave end up with just one turn? [Study 395](experiments/395-oneleft/) starts from a specific two-turn field with unequal dips. The shortest arrows measure .075 and .325 and initially move in opposite directions. The first arrow changes sign by time 6. At time 20 the wave has one positive turn and energy below .699. Another zero would cost more than .939, so that turn lasts forever.

[Study 399](experiments/399-singlezero/) counts **exactly one zero** in that finite launch, near time 1.25196921683222 at the first center. Even with asymmetric changes to the field, its slope and the velocity bounded everywhere by 2⁻⁶⁰, there is still just one zero. It lies within 1.392 · 10⁻¹⁶ of that center. The winding is +2 before the crossing and +1 afterward.

### What happens after one dip reverses?

Return to j=6 in 392. [Study 402](experiments/402-branch/) follows the limiting motion from the remote past to a point where the leading imbalance has size 1/16. Call this time zero. The arrows at the two centers now measure about .136 and .260. The winding is still +2.

[Study 405](experiments/405-slip/) finds **exactly one crossing** of this limiting motion, about 2.34350062472 time units after the cut. At time 20 the winding is +1 and the energy is below .71623. One turn survives forever. The same permanent count holds for sufficiently small launches in both j=6 examples, whether the shared push starts inward or outward.

As these launches shrink, halving the alternating amplitude adds about 1.486 time units to the wait for the crossing. The [more general result](experiments/405-slip/README.md#when-will-the-arrow-vanish) locates all crossings in a shrinking window. To count individual crossings it also limits the peak initial slope and velocity.

[Study 408](experiments/408-peaks/) shows where to look for an extra crossing. Two disturbances arriving from opposite directions can meet just as the short arrow vanishes. At launch, look near the two places these disturbances could start. Use velocity plus spatial slope at one place and velocity minus spatial slope at the other. Scale both peak magnitudes to account for damping.

If both scaled peaks stay below .176, sufficiently small launches have one crossing. When both approach the [boundary near .1767](experiments/408-peaks/README.md#where-is-the-boundary), the single loss can hide any odd number of crossings. Even **2 → 1 → 2 → 1 → 2 → 1** can fit in a shrinking time window, with all five changes at the same spot.

### What lies between one and two surviving turns?

Start with the shared outward motion from 392. Gradually replace it by the alternating motion, setting the two initial sizes so that the linear theory predicts the same total size at a fixed late time. [Study 410](experiments/410-boundaries/) narrowed the first change from the uniform two-turn outcome to six possible final shapes. [Study 414](experiments/414-delays/) rules out all four shapes with zeros. **Two possibilities remain.** Both keep two positive turns and have one dip. The shortest arrow is at 0 or 8π.

There must be a switch from keeping two turns to losing at least one. Measure the time until the energy falls to a fixed level just below the energy of the two-turn dip. Move the launch setting halfway toward the switch, staying on the same side. The extra wait per halving approaches an **odd multiple of about 1.60224 time units**. The clock here measures an energy drop. A zero can occur at another time.

[Study 417](experiments/417-inbound/) shows that moving inward from either dip leads to the same limiting motion after aligning the location, sign and clock. At the chosen time zero, the arrow at the dip has shortened from about .282 to .216. Both turns remain. The [saved wave and velocity](experiments/417-inbound/handoff.csv) let us follow what happens next.

[Study 419](experiments/419-oneturn/) continues this limiting motion. About **3.146114 time units** after the saved state, the short arrow passes through zero. The other turn survives forever. Just past a switch away from two turns the inward side therefore ends with exactly one turn. The extra wait per halving for this late zero has the same limit as the extra wait for the energy drop.

On each of the four launch curves of 410 the final shape changes at only finitely many settings. The exact number and locations remain open. Nearby waves can spend arbitrarily long near the boundary shape.

### Can two growing motions leave a standing wave together?

[Study 420](experiments/420-exits/) starts close to a standing wave with two zeros. Follow one growing motion alone in the limit and the final count is zero. Follow the other alone and one turn survives. Which one keeps the turn depends on the standing wave.

For both motions to matter on departure they must grow to comparable size. A real, even standing wave amplifies one motion so slowly that its partner can start with a tiny fraction of its size and still catch up. At an imaginary, odd standing wave the rates are almost equal. Halve both starting sizes together and it takes 4,898,346 halvings to more than double the [ratio that governs the exit](experiments/420-exits/README.md#what-the-ratio-means). Whether the launches of 410 reach any standing wave remains open.

### Can a longer preparation keep adding switches?

[Study 422](experiments/422-counting/) gives one finite bound on the number of changes of final shape for all sufficiently long preparations. This holds even if a limiting setting reaches a standing wave. We count a change even when the winding is the same on both sides and the final shape differs only at that setting.

If every limiting change crosses the boundary of a single dip with nonzero slope, the whole list persists in order. A tangency could give a different result. For example a local test like h² vanishes at just one setting. Adding a small positive constant removes that zero. Subtracting it gives two. We do not know which kinds of contact occur on these launch curves.

Suppose one such crossing has nonzero slope. [Study 427](experiments/427-drift/) predicts which way its setting moves as we lengthen the preparation. If the push shared by both dips is outward, the required weight of the alternating push eventually increases toward the limiting setting. An inward push gives a decrease. The two growth rates differ by only about .000000172, so the early balance can be misleading. The result leaves open how long we need to wait for this rule to apply.

### Can we put a switch inside a specific interval?

Yes. Use the curve on which both pushes lift the first short arrow. The shared push lifts the other arrow too. The alternating push lowers it. Let a be the weight of the alternating push, leaving 1−a for the shared push.

At a=.55 the shared push still wins in the remote past, since it grows a little more slowly and so shrinks more slowly if we run the clock backward. The second arrow first rises, then [reverses direction](experiments/429-weights/) over a million time units before our reading. The change at reversal is smaller than 2⁻⁷⁵⁰⁰⁰⁰. It takes another 2.14 to 2.15 time units to return to the old positive length. At a=.45 it keeps rising through the reading.

At [equal weights](experiments/440-midpoint/) both arrows still rise through the reading. The first has gained more than .03 in length. The second has gained only about .000000032. Why does it move at all? The two contributions there point in opposite directions, but their growth rates differ slightly. Replacing the two rates by one would erase the leading difference.

Now set the reading time to zero. At time 20 [both outcomes are permanent](experiments/430-bracket/). The wave at .45 keeps both turns. The one at .55 keeps only one. The second arrow must have passed through zero in between at .55. The test follows the whole ring and checks that the energy has fallen below the cost of changing the count again.

[Follow the equal weights longer](experiments/443-equal/). At time 28 the wave still has two turns. At 32 it has just one. From time 40 the energy is too low to lose the remaining turn.

The second arrow [reaches a maximum](experiments/446-maximum/) near time 3.80014. It returns to its original **positive** length near 5.94397. A bound on the acceleration shows that it reverses only once through time 7. Using just the two growing motions predicts each time to within .000014. The tighter .00001 target passed for the maximum alone.

Could the wave have lost a turn, regained it and then lost it again between the later observations? [Study 449](experiments/449-latezero/) finds **exactly one crossing** in the complete motion. It occurs at the second dip, x=8π, between 30.462377018 and 30.462377501. Near the crossing, changing time mainly changes the real part of the wave. Changing position mainly changes the imaginary part. The two effects are strong enough in their separate directions to rule out a second zero.

This puts at least one switch inside (.45,.50). There the outcome changes between a uniform two-turn twist and a uniform one-turn twist, with a two-turn dip at the boundary. There could be several such switches. We also leave open any changes inside (.50,.55). At every time from 20 onward some setting between .45 and .55 puts a zero at the second site. The setting may depend on the time.

How far back must we start? [Study 434](experiments/434-finite/) gives a sufficient preparation parameter T of 94. The observation comes T−log(16)/λ time units after launch. Both endpoint counts tolerate a weight error up to 2⁻⁵⁷ together with a field and velocity error up to 2⁻⁵⁰ exp(−ΛT) in the stated norm. The rates λ and Λ are both about .46645, with Λ slightly larger. To guarantee a switch in the perturbed family, preserve reflection symmetry and vary the error analytically with the setting. At T=93 the bound leaves the question open.

The [finite launch at .50](experiments/443-equal/README.md#finite-launches-and-scope) uses T≥120 and smaller errors. To transfer the narrower bracket, use the same T throughout and keep the reflected analytic launch error within 2⁻⁶⁴ exp(−ΛT) in that study's norm.

At this smaller error limit, every zero falls in the same short time interval and within .000000036 of the second site, even for launch errors that break reflection. To guarantee **only one**, [also limit the peaks](experiments/449-latezero/README.md#errors-at-a-finite-launch) of the incoming errors. A tiny integrated error still allows a very high peak over a short distance.

### How small an error can change the count?

Allow any launch error in the field and velocity that preserves the reflection. For sufficiently long preparations at either endpoint, [study 437](experiments/437-distance/) finds a smallest error that loses the prescribed profile. It takes the wave to a nonuniform profile which may keep the original winding. For arbitrarily little extra cost the wave can settle instead to a uniform twist with a different absolute count.

The minimum shrinks like exp(−ΛT) in the norm of that study. The leading factor depends on where the limiting waves settle to nonuniform profiles. The fastest push alone gives the leading direction of a cheapest error. The two costs of shifting the alternating push to reach a common setting balance near .499999999538. This comparison still leaves the actual switch locations open.

## The instant the turn appears

The endpoint calculation leaves the intervening crossings open. [Study 183](experiments/183-slips/) checked the whole evolution. It found **exactly one crossing**, at x=0 and between times 4.8707084490 and 4.8707084492. The curve points upward there as x increases. It moves left across the origin as time advances. This changes the integer from zero to −1.

Why there? Symmetry keeps two arrows on the real axis, at x=0 and x=4π. Both start at rest. Near the first, initial velocities vary linearly with distance. Near the second, they vary only cubically. The first arrow starts moving left at order t⁶, the second at order t¹⁰. At the crossing, the second still has length above .93. The first is accelerating left because the pull from neighboring arrows is stronger than the drag. Its own radial force vanishes at zero.

The early difference helps explain this particular motion. It is no general test for a turn. Scaling the velocities down preserves their orders of vanishing but can leave too little energy to reach zero. A tiny change that makes both zeros simple can still produce a permanent turn. The open question is how to tell which launches will slip without following their full evolution.

## Can a small change hide extra turns?

It depends on what “small” measures. With the initial field still 1, [study 189](experiments/189-perturb/) found that a smooth velocity change of size at most 2⁻²⁹ **at every point** preserves exactly one crossing. A small sine correction can move it earlier. A small cosine correction can move it sideways.

An average over the ring gives a different answer. [Study 192](experiments/192-ripples/) aimed two short pulses at the crossing from opposite directions. Narrowing them makes the root mean square (RMS) change as small as desired while leaving their peaks high. The field can stay close to the original and still zigzag across zero. Any odd number of crossings is possible.

Symmetry can make two zeros occur at the same time. [Study 194](experiments/194-order/) separated them with a small real velocity, and [study 199](experiments/199-imaginary/) did so using vertical motion alone. In either construction **any finite sequence of unit steps from 0 to −1** is possible, for example 0 → −1 → −2 → −1. The final turn is protected. Intermediate turns can last too briefly for a given clock to see them.

Three bounds explain the limits of this effect.

* **Peak size.** At the crossing the spatial slope is about .12019. The damping leaves about .29592 of a velocity signal arriving from either direction. Their ratio, about .406175, is the [critical peak change](experiments/196-cap/). For any smaller fixed cap, sufficiently small RMS preserves one crossing. At equality there can be extra zeros.
* **Frequency.** A limited set of waves restricts how high a peak a given RMS can create. At the tiny RMS of 2⁻³², [study 195](experiments/195-bands/) guarantees one crossing even with up to 3 × 10¹⁸ cycles around the ring. This is a sufficient range. Where the first extra crossing becomes possible remains open.
* **Smoothness.** [Study 198](experiments/198-regular/) gave higher frequencies more weight in the error measure. Above half a derivative, a sufficiently small error guarantees one crossing. At exactly half a derivative, carefully tapered pulses can still produce any finite sequence ending at −1 if both velocity components may change.

## Does one direction cost more?

Yes, if we change only the **vertical** velocity and let the RMS change shrink. [Study 209](experiments/209-curvature/) found a striking asymmetry. Fix any cap on the peak change. For sufficiently small RMS, the winding never falls below −2. Yet above a critical cap we can reach arbitrarily high **positive** winding before returning to −1. [Study 212](experiments/212-equality/) put that cap between 2.181741 and 2.196895 and showed that equality suffices.

The reason involves timing. Near the original crossing, each arrow passes the imaginary axis at one time. A turn changes only when that passage also hits zero. The spatial curvature of the wave restricts which passages can come first. A fixed peak change can put many positive crossings first, but it cannot put enough negative crossings first to reach −3 at arbitrarily small RMS.

How high must the peaks grow? With an RMS budget ρ, [study 214](experiments/214-peak/) showed that the required height grows in proportion to 1/ρ. [Study 217](experiments/217-variational/) found the same limiting cost for reaching −3 as for prescribing any longer sequence that reaches −3 and ends at −1. The key is how efficiently a weak change alters the way incoming vertical motion bends the wave horizontally. This result allows extremely narrow pulses and very short intervals between turns.

[Study 221](experiments/221-adjoint/) bounded that limiting cost between **1.0865 and 1.0887**. The cost is the peak velocity change times the allowed RMS change ρ, in the units of the original equation. For sufficiently small ρ, a peak limit of 1.08/ρ rules out −3, while 1.09/ρ permits it. We do not know how small ρ must be for that comparison. The earlier values near .406 and 2.19 are fixed peak limits for two other questions, creating extra crossings and reaching positive winding.

## Which frequencies matter?

Reaching −3 at small cost takes two ingredients. A smooth change adjusts how vertical motion affects the real part of the field. Two high peaks send signals to the crossing from opposite sides. They must arrive at the right places, which move when the smooth part changes.

Suppose almost all of the RMS budget ρ can go into just two frequencies. Give every other frequency together a much smaller positive allowance τ. [Study 226](experiments/226-restricted/) found that the original pair, 1 and 2, needs a peak of about **.75/τ**. A particular combination of the two cosine changes simply slides the whole pattern around the ring to first order. This leaves only one independent adjustment. Once we use it to cancel the unwanted tilt at the crossing, we must pay for the rest with the small allowance. Frequencies 6 and 11 give two independent adjustments. With this pair the required peak is about **2.64/ρ**. Both estimates assume τ/ρ tends to zero and allow extremely narrow pulses.

What if we charge more for short wavelengths? A **half-order** allowance gives a wave of n cycles around the ring a weight of √(1+(n/4)²) in the *squared* error. [Study 225](experiments/225-halforder/) puts the limiting peak times this allowance between 1.67868 and 1.69579. Writing ρ for the weighted allowance, two further results explain how demanding this is.

* [Study 227](experiments/227-transition/) increases the order slightly above one half. An increase of .18 ρ⁴ already rules out −3 for sufficiently small ρ. An increase of .17 ρ⁴ still permits it. The exact boundary case remains open.
* [Study 229](experiments/229-cutoff/) limits the launch to at most M cycles around the ring at order one half. The least possible **natural logarithm of M** grows like a constant between 2.81797 and 2.87568 divided by ρ⁴. Halving the allowance multiplies the leading term in the logarithm by 16. This explains why an existence proof can coexist with a search that never resolves the pulses.

## What happens at prime frequencies?

[Study 230](experiments/230-resonance/) found that the cost of reaching −3 when the larger allowance goes to one frequency depends on the phase at the original crossing. At high frequencies the phase usually cancels from the cost formula. Near a zero of the phase's sine, smaller terms can take over. Even for the original wave, the costs cannot settle to just one limit.

[Study 232](experiments/232-subsequences/) varies the original sine amplitude 2 slightly. For almost every nearby amplitude, along the primes we can find costs approaching **every value from zero to the unrestricted RMS cost**, even though nearly all the entries are close to one ordinary value. Twice the odd primes give the same range. Both lists have few shared divisors and a divergent sum of reciprocals. Powers of two have a finite reciprocal sum and usually settle to one value. Exceptional amplitudes occur arbitrarily close by. We do not know which prime behavior holds at exactly 2.

## Can the costs tell us when the wave crossed zero?

Yes, in the mathematical model. Take the costs at consecutive high frequencies. [Study 236](experiments/236-ordinal/) found that the fraction of times the cost rises approaches the original crossing time divided by 4π. Usually the cost falls until the phase completes another cycle. A rise can come one step early, which still contributes one to the count.

The sizes of the differences tell us more. [Study 239](experiments/239-unwrap/) used two groups of twelve readings to identify the time for the family of slightly changed launches in 232. We expected dropping the second group to cause trouble, but it worked in all 38 regular synthetic tests. [Study 242](experiments/242-trace/) showed why. A correction to the costs cancels when we combine ratios of differences. One group of twelve suffices at sufficiently high frequencies. These are ideal limiting costs. We have no way to measure them exactly with a finite set of launches.

What if the readings all have an unknown zero point and scale? With the model family known, [study 245](experiments/245-five/) shows that **five consecutive exact costs** still identify the time at sufficiently high frequencies. Four can agree at two different crossing times after adjusting that calibration. Both sets of four can consist entirely of genuine costs.

With both the zero point and scale known, [study 249](experiments/249-calibrated/) still found pairs of distinct crossing times that give exactly the same two costs. Three sufficiently high consecutive costs would determine the time if the ordinary cost decreases fast enough as the crossing time increases. Study 249 leaves this rate to be checked. If just one of the two calibration values is missing, even three readings can match.

[Study 250](experiments/250-rayrates/) bounded part of that rate. Increasing the first sine amplitude moves the crossing earlier by about 2.21145 time units per unit of amplitude, to first order at the original launch. The paths carrying the wave into the crossing move with it. Holding those paths fixed gave the wrong sign for two of the rates used in the calculation.

[Study 251](experiments/251-gramrate/) completed the test by including the change in the wave's response to all allowed velocity variations. The ratio of the slope to the oscillation amplitude is between −3.03672 and −3.03572, safely below the required −2.6. Thus **three calibrated costs** at sufficiently high consecutive frequencies suffice. With both calibration values unknown, the minimum remains **five**. These results concern the known launch family in a sufficiently small interval. We have no explicit starting frequency.

What if we know just one calibration value? [Study 258](experiments/258-amplitude/) found opposite trends. As the crossing moves later, the size of the oscillation decreases. Its size relative to the ordinary cost increases, because that cost falls faster. This distinction matters when comparing ratios to remove an unknown scale or differences to remove an unknown zero point.

For exact readings where every cost is defined, [study 259](experiments/259-single/) completes the count.

| Known calibration | Minimum consecutive costs |
| --- | ---: |
| Scale and zero point | 3 |
| Either one | 4 |
| Neither | 5 |

The same counts hold if an undefined cost can be replaced by any number. One comparison nearly upset that result. With the scale known, one explanation could supply a number at the second position and the other at the third. To match all four readings exactly, a certain expression would have to be an integer. The interval in 259 straddled 2. [Study 266](experiments/266-correlation/) found that two terms used the same uncertain function. Collecting those terms before bounding the error narrowed the interval to **2.0016469 through 2.0039843**. That excludes 2. The earlier prediction of a gap above .01 still failed.

### How much error can hide a different time?

Take consecutive frequencies starting at N. Compare two crossing times differing by at least 4π/(100N). At sufficiently high frequencies the error needed for both to explain the same readings scales as a coefficient divided by N². The bounds below are for that coefficient near the original launch, as the neighborhood shrinks. Each reading has its own error, measured before applying any common gain.

| Unknown calibration | Readings | All costs defined | Substitutions allowed |
| --- | ---: | ---: | ---: |
| [Scale](experiments/262-threshold/) | 4 | 1.936–1.952 | .673–.679 |
| [Zero point](experiments/266-correlation/) | 4 | .556–.628 | .0107–.0261 |
| [Both](experiments/263-fivecost/) | 5 | 3.5037–3.5039 | 3.5037–3.5039 |

For the zero point, the smallest coefficient requires **two substitutions**, one in each explanation at a different position. That reduces the required error by more than a factor of 21. A blank cannot imitate a genuine number. With five readings the two explanations can only approach an exceptional value at the same position. Two genuine costs can already match there.

## Can we see the extra turns without tiny pulses?

Yes, if we allow a larger change to the launch. [Study 203](experiments/203-packet/) uses just the original two frequencies, with θ=x/4 and velocity

    i [2 sin θ + (5/4) sin(2θ) + (1/4) cos θ].

The RMS of the velocity change is 1/4. The winding goes **0 → −1 → −2 → −1**. Each step has exactly one crossing. At times 4, 4.125 and 4.5, the three successive windings are already visible. The ring spends more than .046875 time units at −2, and the energy check at time 13 protects the final −1.

[Study 213](experiments/213-symmetry/) removed the cosine. Reflection now forces two crossings to happen together near time 3.9401. The winding jumps directly from 0 to −2, then rises to −1 near time 4.2203. Restoring the cosine with a tiny coefficient c separates the first two crossings. For 0<|c|≤2⁻⁴⁴, the interval of winding −1 between them lasts between .818|c| and .837|c| time units. Changing the sign of c reverses which position crosses first. The two studies leave the amplitudes between this tiny range and 1/4 open.

## Where do the two extra crossings come from?

Keep the cosine at zero and raise the amplitude b of sin(2θ) from 1 toward 5/4. [Study 241](experiments/241-branch/) found a numerical transition near **b=1.1722992**. The central arrow still goes through zero. Its neighbors now cross on either side of it, slightly earlier. The first two crossings each lower the winding by one. The central crossing then raises it by one.

To see why, record each arrow's height when it reaches the imaginary axis. At the transition the slope of this height at the center changes sign. Two positions with height zero appear on opposite sides of the center. Their distance from it grows roughly as the square root of the excess amplitude. The time between their crossing and the central one grows roughly in proportion to that excess.

Two numerical methods agreed on the counts and order in 39 launches. Four predictions of the sizes of the changes missed their accuracy targets. This gives a possible explanation for the change between the proven examples. The calculation cannot exclude hidden crossings between samples or establish an exact threshold.

Adding a cosine first separates the two early crossings in time. Increasing it further can make one of them meet the central crossing and disappear with it. [Study 244](experiments/244-cusp/) predicted a small shift in the cosine amplitude needed for this merger. At two new values of b, the numerical search found a narrow range where the first calculation predicted three nearby crossings and the corrected one predicted the single crossing observed.

[Study 246](experiments/246-critical/) bounds the transition for the continuous wave. The critical amplitude lies between **1.17229920116 and 1.17229920118**, at a time between 4.39213548169 and 4.39213548174. The proof follows the moving crossing. Comparing all the arrows at a single fixed time would overestimate the distance scale by more than 30%.

For small positive excess amplitude μ, the cosine strength at which two crossings merge is approximately C μ³ᐟ², with 23.76<C<24.38. This describes the leading term close to the transition. The local proof leaves open whether any other crossing happens farther away in space or time.

[Study 248](experiments/248-global/) ruled out those other crossings. At the critical launch the central arrow reaches zero once. By time 13 the energy is below .914, too low for any later zero. With the cosine absent, the two ends of the tiny amplitude interval in 246 give different histories. The lower one goes from 0 to −1. The upper one goes from 0 to −2 and then to −1.

The same analysis covers sufficiently small changes of both amplitudes, with no explicit size for that neighborhood. At the exact cosine strength where two crossings merge, an earlier crossing takes the winding to −1. The winding is undefined at the merger itself and stays at −1 on both sides of it.

[Study 253](experiments/253-span/) covered a wider range with the cosine absent. For **1.17218≤b≤1.17242**, the wave has exactly one crossing up to and including the critical amplitude. Above it, two simultaneous crossings take the winding to −2 before the central one brings it to −1. The proof bounds the error of interpolating three whole trajectories across the amplitude interval.

[Study 257](experiments/257-correction/) proved the correction suggested by 244. The pair disappears sooner than the leading formula predicts. For every sufficiently small positive μ, take the cosine strength to be 1−28μ times the leading prediction, using the exact C. The leading formula predicts three crossings and the wave has **one**. Change the factor to 1−30μ and the wave has three. A fixed rounding error in C can hide this difference.

How accurate is the correction at one of the original numerical launches? [Study 269](experiments/269-asymmetric/) fixed b at exactly 1.1724212688859552 and varied the cosine strength through .0000325. The continuous wave loses the pair at a strength between **.0000323518 and .0000323522**. The correction puts it near .0000323508. Even that small difference changes a prediction. At .0000323510 the corrected estimate gives one crossing and the wave has three. At .000032354 the leading estimate gives three and the wave has one.

## Can a single early picture predict the turn?

For the damped ring here, start with all arrows pointing the same way. Let their initial sideways speeds be a bounded sum of sines and cosines through frequency d, plus a constant. [One sufficiently early picture](experiments/289-shutter/) of the squared arrow lengths at any 4d+1 distinct labelled positions determines the launch up to an overall sign. That sign reverses every turn. The magnitude is fixed whenever the winding is defined.

At d=2, nine samples therefore suffice. Eight carefully placed samples can still fit one launch that settles to a single turn and another that keeps zero turns. The guarantee uses exact readings.

## Can we predict a turn without resolving every frequency?

[Study 293](experiments/293-forecast/) gives a rule for a small family. At launch keep the mean velocity and the first two frequencies. Slide the origin to put the first sine in phase with the example above. If this part is within 2⁻³² in root mean square of one of the following rows, there is one more check to make.

| Vertical velocity, with θ=x/4 | Eventual winding |
| --- | ---: |
| 2 sin θ + sin(2θ) | −1 |
| 2 sin θ − sin(2θ) | +1 |
| 2 sin θ + cos(2θ) or 2 sin θ − cos(2θ) | 0 |

Integrate the omitted velocity in x to get P. We need the cube root of the average of |P|³ to be at most 2⁻⁴² for some choice of integration constant. Very short waves can pass even with arbitrarily high energy. A speed of 2³⁶ times sin(2⁸⁰ θ) is one example. The rule uses two earlier trajectory proofs and requires no simulation of the new launch.

The table also gives the winding at **every positive multiple of 4π**. Two signals travel in opposite directions. At each tick they have come from the same point and cancel. Bounding what remains takes a separate estimate of the cubic force.

For either single turn, choose any other time from 12 onward. A narrow pulse can force a zero at that exact time while preserving any fixed number of the lowest frequencies. The pulse can depend on the chosen time. Each launch eventually keeps its turn continuously, but the ticks cannot tell us when its last zero occurred.

Can the count actually be different between those ticks? [Study 299](experiments/299-transient/) gives a stronger example. Pick a sufficiently large integer k. The clock reads −1 at times 8πk−4π and 8πk. At the intermediate time **8πk−2π+1** the winding can be **any integer**. Four extra counterclockwise loops give +3. Four clockwise loops give −5. Two waves arriving from opposite directions can push the arrow tips horizontally in opposite ways. In 137 of 402 tests of the timing rule, the two horizontal effects instead had the same sign. The construction leaves those times open.

[Study 306](experiments/306-pair/) resolves those 137 pairs of times. Take **8πk−2π+8** for example. The arrow tips can cross the vertical axis only twice. The possible windings are −1, 0 and +1. Wait 4π longer. Now extra loops can go clockwise only, so every integer ≤−1 is possible. Choose a sufficiently late time first, then keep the integrated launch error sufficiently small for that time. Each possible answer can use a different launch. A zero still leaves the winding undefined.

At the [exact midpoint](experiments/309-clock/) between any two sufficiently late ticks **every integer** is possible. The two pulses have copies that meet half a ring away. Study 309 showed how a tiny extra ripple could help if the two crossings were exactly opposite. [Study 316](experiments/316-boundary/) later proved that they are slightly off that spacing at sufficiently late times. Narrow enough pulses then miss the other crossing.

The [timing map](experiments/312-regions/) covers fixed offsets throughout the 8π cycle apart from four boundary times. Around one tick the defined count must be −1, 0 or +1. Around the next it must be negative. At each tick itself only −1 works. Between those regions every integer is possible. The positions of the four boundaries are known within small intervals. At least 139 pairs on the earlier grid have opposite signs. The old proof allowance had left some of them unresolved.

[Study 316](experiments/316-boundary/) decides the four boundaries as well. The interval with three possible counts includes its start. The interval with negative counts includes its end. At the other two boundaries every integer is possible. This map uses a **fixed time offset** in a sufficiently late cycle. The late cycle can depend on the offset.

[Study 320](experiments/320-moving/) lets that offset **change from one cycle to the next**. In every sufficiently late cycle two short intervals allow −1, 0, +1, +2 and every larger integer. No count below −1 is possible there. The intervals move toward the boundaries and shrink even faster. Different answers can still use different launches. The tighter bounds also settle all 402 pairs on the old grid. Exactly 145 pairs have opposite signs of the incoming integrals, one fewer than predicted.

[Study 323](experiments/323-transition/) follows **six changes near the four boundaries**. At the instant of each change, the larger set of counts is possible. For example, one short interval begins after the last time every integer is possible. Its other end still allows every integer from −1 up. Immediately afterward only −1, 0 and +1 remain. A tiny extra sine in the launch can decide which way an arrow tip moves at the instant a slope reaches zero.

[Study 326](experiments/326-uniform/) puts the pieces together for **every time in every sufficiently late cycle**. Four times per cycle a pulse aimed at one crossing sends a copy exactly to the other. Adding a weak pulse to the same launch can move the crossings apart enough to recover the full range of counts. We still choose the error ceiling after choosing the time. At 8πk+π the three counts already apply for every integer k≥3. At 8πk+5π the same k bound gives every negative integer and no other defined answer.

How much energy would we need to see a different answer? With the original launch and the 2⁻⁴² allowance on its extra primitive, [study 330](experiments/330-energy/) shows that **even 10²⁸ extra units leave only −1 from time 12 onward**. The original launch costs about 31 in the same abstract units. Two narrow pulses of opposite signs approach the least cost as the error allowance shrinks at a fixed late time between ticks. Halving that allowance roughly multiplies the cost by eight. At certain times a fixed number of extra loops costs the same to leading order as one.

Near a tick the two arrivals sample almost the same part of the pulse. [Study 339](experiments/339-neartick/) finds the least energy to leading order as the allowance shrinks. Making two tall peaks costs energy. Connecting them over a short distance does too. When these estimates agree, the true leading cost is **39.36% higher** than either. Near a late multiple of 8π the cheapest change is from −1 to zero turns. Near the intervening tick it is from −1 to −2.

A reading of −5 requires four extra clockwise loops. Near an odd multiple of 4π, [study 343](experiments/343-loops/) finds that at a spacing of 1/16 of a pulse width these loops cost about **4.13 times** as much as one. At eight widths they cost **15.95 times** as much. The loops must share the same allowance. If a reflected copy would land on another crossing, uneven spacing between the crossings can help. Choose the tick late enough for the desired accuracy, then shrink both the allowance and the distance to that tick.

## Can all the starting turns come back at once?

In [study 315](experiments/315-tipping/) the arrows start with a small fixed offset plus a ripple that turns n times around the ring. At a critical push the ripple can lose and regain all n turns repeatedly before it finally leaves zero turns. The average arrow is growing while the ripple around it alternately widens and narrows.

At 2,048 starting turns, [two simulations](experiments/319-switches/) detected 13 changes. Looking only when the ripples lined up caught just one. Both calculations agreed on the sampled changes. They could have missed others. At 509 turns with a slightly weaker push, the last accepted full count came about 0.052 earlier than predicted, outside the allowance of 0.045.

The [average arrow itself ran ahead of the forecast](experiments/322-drift/). At 641 turns the central push brought it level with the widest leading ripple at time 9.27738. The original estimate was 9.29869. Including the remaining ripples and the average arrow's own force gave 9.27762. Across nine fresh launches the correction improved the midpoint estimate for both sampling schedules and both safety margins.

The two opposite adjustments to the central push [leave a small delay](experiments/325-asymmetry/). At 719 turns the stronger push reached the same relative length 0.00575 later. At 1,438 turns the delay fell to 0.00287. A small rightward bias favors the weaker push. The response to the push also changes, and some of the initial rightward arrow remains. Adding all three effects predicted the scaled gap within 1% in this comparison.

## What transfers to binary marks?

[Study 160](experiments/160-binary/) approximates the integrated sine velocity by arranging pulses in N blocks, each M slots wide. Three arrangements have exactly the same counts of every word through width M+1. For sufficiently large N their continuum windings eventually settle at −1, 0 and +1. A longer register can see differences that all those short words miss.

The order of the limits matters. Making each block longer in slots does not by itself approximate the sine wave. With 72 blocks, a grid calculation at time 24 gave zero turns for one pulse per marked block and −1 for two. [Study 171](experiments/171-split/) found that this difference survived grid refinement and a change of solver. [Study 187](experiments/187-transfer/) exchanged selected parts of the two velocity spectra. Swapping frequencies 3 through 36 changed the first answer to −1. Swapping the two strongest peaks at 72 and 144 left both answers unchanged. The effects of those swaps remain grid results.

The [continuum proof for the original pair](experiments/351-pulses/) gives **zero turns for one pulse and −1 for two, forever from time 7π**. It follows both edges of each pulse along their [traveling paths](experiments/349-diamonds/) and checks a polynomial inside every cell they form. At 7π, before time 24, both energy bounds have fallen below .939. That excludes any more zeros. Both waves settle to fixed shapes.

Both starts have the same energy and the same distribution of velocities. Splitting a pulse in half quadruples the mean squared slope of the push. As a result the two-pulse wave [loses less energy at first](experiments/351-pulses/#what-starts-to-change-first). Even larger slopes can still give the zero-turn outcome if we split very close to one end. That first difference alone cannot predict which wave keeps a turn.

Can two cameras detect which pattern will keep a turn? [Study 358](experiments/358-pairs/) constructs a different pair that agrees in every count of two marks at a given spacing. Start from one hidden uniform position on the ring. Each camera can watch an interval a quarter of a block wide for an eighth of a block's travel time. Even letting the second camera pick its offset after the first movie gives no advantage over guessing.

Three short velocity readings at launch beat chance. For sufficiently many blocks the two patterns give permanent counts 0 and −1 from time 24. The proof allows 3N blocks for any multiple N of eight from 2¹²⁰ up. The seven much smaller pairs tested the camera predictions only.

[Study 378](experiments/378-screenwaves/) brings the same two-camera limit down to 72 blocks. Four pairs of launches gave different counts at 7π across two methods and both finer grids. The first pair selected gave 0 and +1.

The [continuum check for that pair](experiments/381-twomovies/) protects **0 and +1 forever from 7π**. Both launches use 36 identical pulses. At 7π the energy is at most .050977 for the first and .786733 for the second. Each is below the .939 needed to reach zero. The other three pairs still have simulation results only.

Take three half-block launch intervals at offsets 0, 2 and 25 blocks from the hidden origin. An odd number of intervals with a pulse favors +1. This scores 7/12, the best possible even with feedback. One interval needs more than 3½ blocks to beat chance. The [first unequal word](experiments/381-twomovies/#why-the-first-unequal-word-has-five-bits) has five bits.

[Six half-block views](experiments/388-cameras/) settle the count for this pair with probability one. First look at offsets 0 and 3 blocks from the same hidden origin. A blank followed by a pulse sends the third view to offset 16. If that view shows a pulse too, look next at offset 2. One path reads `011011` at offsets 0, 3, 16, 2, 23 and 28. Three starting blocks still fit, but every one gives zero permanent turns. Five views cannot guarantee the count. Choosing all positions in advance takes twelve.

## Is there a physical analogue?

There is a precise connection at the level of equations. [Altman and colleagues](https://arxiv.org/pdf/cond-mat/0411047#page=2) used the undamped form after rescaling in an effective model of lattice bosons near an insulating transition. [Study 175](experiments/175-modes/PLAN.md) compares the small oscillations. At commensurate filling the same long-wave speed formula appears. The two senses of winding give identical mode frequencies. Distinguishing them calls for extra information, such as the response to a phase shift in a known direction.

Our equation adds damping. It also leaves out [quantum tunneling](https://arxiv.org/pdf/cond-mat/0411047#page=3), which can allow currents to decay even below a predicted stability threshold. The permanence proof applies to our classical wave.

What could an observer actually see? [Study 201](experiments/201-movies/) asks this in a different model, a free quantum wave on a ring. A density image shows the squared lengths of the arrows. One example with three clockwise turns and another with one counterclockwise turn produce identical images at every tick of a clock spaced by π/8 in that model's time units. A second image at π/7 separates them. The difference comes from how the phases of the four angular waves advance between images.

If we can compare directions instead, [study 336](experiments/336-current/) gives a way to order two uneven windings. Use unit arrows and a bound on the mean squared rate of the relative angle around the circle. One short separation suffices if we can average over all starting positions. The test needs a defined direction everywhere, so it cannot read through a zero.

## What if we start our wave from those same shapes?

[Study 206](experiments/206-clockwave/) uses the two initial shapes from 201 in our damped equation. We have to supply one more piece of information, the initial velocity at every point. From rest, the two shapes settle with opposite turns. Give each the velocity it would have in the free model and both settle with one counterclockwise turn.

The shape that starts at −3 makes the difference especially clear. From rest its winding goes −3 → +1 → −1. Four arrows reach zero at the same time in the first change. With the free-wave velocity its winding goes −3 → −1 → +1, in two pairs of simultaneous crossings. The other shape stays at +1 throughout either preparation.
