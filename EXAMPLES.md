# Guided examples

[Overview](README.md) · [All study numbers](EXPERIMENTS.md) · [Run the examples](REPRODUCIBILITY.md)

These are short accounts of selected models. Follow a study link for the measurement rule, assumptions, competing explanations and limits. The results have different scopes. A detector might exploit an exact symmetry, an answer stored during preparation or a choice of observation time.

* [Arithmetic in a detector](#arithmetic-in-a-detector)
* [Fibonacci counts and observation times](#fibonacci-counts-and-observation-times)
* [Peak heights and precision](#peak-heights-and-precision)
* [What changes a winding](#what-changes-a-winding)
* [What sign readings can tell us](#what-sign-readings-can-tell-us)
* [How launches and grids affect the answer](#how-launches-and-grids-affect-the-answer)
* [Tests that could fail](#what-held-up-when-we-tried-to-break-it)
* [Open questions](#open-questions)

## Arithmetic in a detector

**Why does a lamp go dark at 19 turns and light up at 49?** A [pattern made from four squares](experiments/406-shells/) gives 160 contributions at 19 and subtracts exactly 160. At 49 it gives 456 and subtracts 400. The remaining 56 light the lamp. The same pattern goes dark exactly on the primes from 1 through 100, without a list of primes. It costs a scan of the steadily turning arrows at 400 equally spaced positions and a precise brightness comparison. Use 398 positions and even prime 2 lights up.

Can the wave supply the squares? [One returning pulse](experiments/450-evolution/) does in the quadratic model. We still choose the fourth power of its signal and scan a separate frozen ring. If both waves evolve on that same clock and we watch their origins instead, three turns select the shell for nine.

Try [two powers of the same pulse](experiments/453-twoorders/). For odd counts above one, the readings give the sum of the divisors and the sum of their cubes. Subtract one from each. Does cubing the first result give the second? If so, the count is prime. This uses 800 ticks through 100 turns.

Even at 400 positions, [a slight variation in turning speed](experiments/409-steady/) can spoil every exact cancellation at once. Count very faint light as dark and the same test tolerates an error of up to 1/1,024 turn per lap in the local speed, with the scan itself exact.

A [lamp with 100 separate channels](experiments/411-filter/) tolerates a whole turn per lap of speed error. One version stores all 100 answers. Another takes over a billion convolutions, each a sweep averaging products of two waves at every shift. A [new filter](experiments/418-polynomial/) brings that down to **21** with a brighter reference.

[One more convolution](experiments/421-power/) lets one light replace all 100 separate channels. Now 19 lights the lamp and 49 stays below threshold. This takes 3,520,800 complex products in the direct design. Reading the raw channels costs only 40,000 and already tells us the count.

We can [prepare the filter once](experiments/425-doubling/) and keep it. The cost falls to 960,800 products on the first wave and 320,000 on each later wave. The peak amplitude during preparation reaches about 384 times that of the incoming wave.

How much can the speed vary? The [two designs have the same limit](experiments/424-threshold/) at about 1.15382 turns per lap of speed error. The separate channels still work at the limit with exact measurements. The single light needs a strictly smaller error allowance.

There is a shorter route if we can read a precise direction. With 400 unit arrows, [average the steps between neighbors](experiments/428-neighbors/). This costs **400 complex products** and gives the count through 100. Even with a perfect average there is a limit. At a speed error of about 35.754 turns per lap, 97 and 98 can give the same result.

Take a [second average after doubling each step angle](experiments/432-harmonics/). For 800 products the same sites now give the whole count at speed error **66**. The unit lengths matter. With [one dim half](experiments/433-amplitudes/), three and four turns can give the same exact first average even at speed error one. Restoring each arrow to unit length before multiplication fixes this example.

Which reading matters most? As speed varies more, the [best leading weight](experiments/435-staircase/) can move from the doubled angles to the original angles and then to a combination of both. If the errors occur before restoring the lengths, [two missing arrows](experiments/436-noisy/) still leave the count certain at speed error one with the other sites exact. Tiny changes to three dim neighbors can hide a turn.

With 400 unit arrows and speed error 100, [four averages suffice](experiments/438-bandwidth/). Can we do it with three? [Exactly three are needed](experiments/444-sines/), even if we only want the prime label. Taking the first three powers of each step before averaging costs 1,200 complex products. Each average can be off by up to 1/1,600.

What if the [sites move](experiments/447-sites/)? The same three averages still give the count if each position moves by at most 3% of the usual spacing and we change the weights. At 5.5%, 97 and 98 turns can give the same readings on the same displaced sites.

With uneven lengths and noisy readings, keeping the first average both before and after normalization can still leave three turns tied with four. On the same samples we can recover the count by [following a bright stretch](experiments/439-together/) of at least 363 steps.

What if a single step can make a full turn? With 400 unit arrows and speed error 300, [the count needs 200 exact averages](experiments/441-seam/). The prime question needs 199. At the other extreme, with uneven lengths and speed error .49, the fastest step at three turns is 3.141° and the slowest at four is 3.159°. [At speed error .50](experiments/442-halfstep/) they can be equal.

On uneven waves, [read the 400 lengths first](experiments/445-sparse/). Where the error guarantee applies, at most **14 directions** then give the count. A bright part can hide in a gap between 50 positions fixed before seeing any lengths.

For steady turning with a length variation budget of 50π, we can use [just three directions after the 400 lengths](experiments/448-fourpoints/). Each measured arrow tip can be off by .0046875. Compare a bright site with a close neighbor and reuse the first site if we need a second comparison.

We can also [read directions on one frozen wave](experiments/415-lifts/). Let the speed vary, always turning forward. In one example through 98 turns, each reading can miss the direction by nearly a quarter turn. To guarantee the count takes 274,027,862 places if we choose them in advance. Choosing where to look next from the earlier answers brings that down to at most 15,680.

For [odd or even](experiments/423-diameters/), compare opposite arrows on three equally spaced diameters. No starting direction or upper limit on the count is needed. With speed error up to one turn per lap, each of the three relative angles can be off by almost 30°.

Use the same six sites and compare each arrow to the one two sites ahead. The six angles now give the [remainder on division by three](experiments/426-residues/) with the same error allowances.

What if the error belongs to each arrow? At half a turn per lap of speed error, [30° per arrow](experiments/431-oddcycles/) still works for six sites with continuous turning speed. Three sites can fail at exactly 30°.

## Fibonacci counts and observation times

Can movement reveal Fibonacci numbers? On a rotating wave [two readings at one point](experiments/451-fibclock/) suffice with a reference clock. On a damped ring, [one brightness anywhere](experiments/452-native/) works after a chosen inward push. We set the time using the golden angle. Rounding it from about 2.999954 to 3 rejects 377 and accepts 466.

For that push, [only this time works](experiments/455-onlytime/) with a single fixed brightness threshold for all sufficiently large counts. No choice of time and threshold makes the same bright-above-threshold rule recognize all sufficiently large primes while rejecting the composites.

The initial spacing matters. Add [a small ripple to the starting directions](experiments/456-ripple/) while keeping the same winding, lengths and inward push. Even an arbitrarily small fixed ripple can hide every sufficiently large Fibonacci count from the mean brightness test.

The [flash survives at two special sites](experiments/457-nodes/) from a million turns onward. The two incoming waves have picked up the same extra angle there. [Compare opposite sites](experiments/458-compass/) to locate them. Simply taking the brightest spot can mistake 18,454,930 for a Fibonacci number.

For a sine ripple with one cycle around the ring, [six fixed brightness readings](experiments/461-sixsites/) suffice from a million turns onward. We can bring that down to [five evenly spaced cameras](experiments/468-grid/). Four evenly spaced cameras can give identical readings for a Fibonacci count and its double. [Adding a second ripple](experiments/460-opposites/) can fool a test based on the brightest pair average.

The ripple's frequency matters. Allow six cycles around the ring and [63,245,986 turns can look exactly like 126,491,972](experiments/463-masking/) at all six equally spaced cameras. Only the first is Fibonacci. Somewhere between cameras the two brightnesses must differ.

What if we could see the entire picture? At 63,245,986 and 64,078,026 turns the [smaller count must be brighter somewhere](experiments/464-heights/). We can bring the pictures [within 6 × 10⁻¹⁷ everywhere](experiments/465-twins/) by choosing a different smooth ripple for each launch. A [fixed limit on ripple frequencies](experiments/466-bands/) makes Fibonacci membership recoverable at sufficiently large counts with enough precision.

When the [larger count is Fibonacci](experiments/467-third/), we can make the gap shrink faster than any fixed inverse power of the count along a sequence of pairs. Exact agreement everywhere remains open.

At the Fibonacci observation time, [433,494,437 turns and 434,840,706 turns](experiments/470-turns/) can give almost identical pictures. One count is prime and the other even. With a different ripple tuned to each launch, an error of 1.5 × 10⁻¹⁹ per normalized brightness reading can hide the difference everywhere.

Try [three frames a short time apart](experiments/469-movie/). Suppose we know the upper limit N is at least two million and the count is between N/2 and N. Four cameras can read the whole count from brightness. Changing the middle time lets us use two opposite cameras. Both methods require precise timing.

In the same count range, [one early frame at three sites](experiments/471-early/) also gives the whole count. We choose the time using N so every possible wave is still on its first drop in brightness. Two opposite sites can give identical readings at adjacent counts.

How much of that range do we need to know? [Three equally spaced sites](experiments/472-ceiling/) still work from **one** turn to a known ceiling N of at least a million, with finer brightness precision. Include zero and the [minimum rises to four](experiments/475-zero/) for a uniform grid at that time.

With **no upper limit**, [no fixed number of noisy brightness snapshots](experiments/474-aliases/) can always decide whether the count is Fibonacci or whether it is prime. From a million turns upward, three cameras can recover the whole count by [timing the first drop to half brightness](experiments/473-trigger/). They watch continuously from launch. Doubling the count calls for about four times finer timing.

[Three probes at one fixed instant](experiments/499-array/) recover **every positive count** if each measures how fast the field changes along a path moving at wave speed. Use four if zero is possible. In one five-turn example the local estimates are about 5.52, 4.74 and 4.74. Their average gives five. This requires derivative measurements with fixed absolute accuracy over an unlimited range. [No placement of two probes](experiments/502-pairs/) can always recover the count from those measurements.

We can also take [one average over at least 70% of the ring](experiments/503-aperture/). Square each local derivative length before averaging. With a known ceiling N, [two field readings per site](experiments/504-frames/) can replace the derivatives. The gap between frames shrinks as 1/N, and the allowed timing error shrinks as 1/N².

Can we let the light accumulate? [One weighted exposure](experiments/479-exposure/) gives a range for setting up three later frames. From a trillion turns upward, [three simultaneous exposures](experiments/480-shutter/) can give the count directly. Both need continuous integration and enough stored precision or identical replays to read finer digits. Even [one part per million of light with the wrong weighting](experiments/479-exposure/README.md#one-part-per-million-can-change-the-sign) can spoil the first test.

## Peak heights and precision

**One brightness mark can replace the clock.** On an evenly wound ring with at least five turns, [count the returning peaks above exp(−5π/2)](experiments/489-order/README.md#one-fixed-brightness-level). Skip the launch. Stop at the first peak at or below the mark. Halve the tally and round up. This proof assumes exact continuous readings. The clock can speed up or slow down, and the brightness scale only has to preserve order, its endpoints and the mark.

**A ripple of just three millionths of a radian can make [five turns read as four](experiments/493-witness/).** Part of the field grows while the main wave fades. It cancels enough of the ninth return to put that peak below the mark. We [found the case numerically](experiments/492-break/) and then checked the full equation between samples. From [a million turns upward](experiments/490-ripples/) the same rule works for every starting ripple within our smoothness bounds.

In that five-turn example, [two synchronized probes recover five](experiments/497-repair/). Take half the difference of the arrows on opposite sides. Square the length of the result. That removes the part common to the whole ring. It costs a second site and access to both arrows' directions. [Reading earlier](experiments/496-subtract/) also works on this example with one camera and more brightness calibration.

Change the ripple from five cycles to four. [The opposite pair now gives four](experiments/498-sidebands/). The growing part has one cycle and reverses direction halfway around the ring, just like the main wave. Moving the second probe to 45° and turning its arrow back by 45° [restores five in this case](experiments/501-slow/).

Can we recognize Fibonacci without keeping a tally? On an evenly wound ring of at least 100,000 turns, [two successive peak heights](experiments/488-marker/) suffice as the wave fades past a chosen level. We supply the golden angle through that level. At a million turns the allowed brightness error is 10⁻¹³.

[Two cameras on opposite sides](experiments/495-opposite/) can do this with a ripple that reverses sign halfway around the ring, from ten million turns upward. The cameras can run on different clocks. Each keeps two peak heights. If the angle error contains frequencies up to L cycles per lap, [L+1 evenly spaced cameras suffice](experiments/495-opposite/README.md#a-frequency-limit-on-the-starting-ripple) under the same smoothness and precision limits.

The same four heights can reveal [the entire starting count](experiments/500-placement/) for every allowed smooth ripple. The height difference at one camera leaves at most two neighbors. It also limits how far the ripple can [shift the peaks](experiments/507-spacing/). With the golden mark, [57.9° apart suffices](experiments/511-margin/). At [56.7° or less](experiments/505-overlap/) the two cameras can give identical reports on neighboring counts.

**[One camera can read the count from just two peak heights.](experiments/510-quarter/)** Move the brightness mark to the quarter lap. Keep the last peak at or above it and the first one below. An extra turn moves the expected position by half a swing. Checking this shift together with the height difference distinguishes the neighbors. This still takes about half as many returns as the starting count, an exact mark and brightness accuracy of .1/n² from ten million turns upward. The proof concerns the [starting count](READING_NUMBERS.md#what-if-we-move-the-mark-itself). Deciding Fibonacci membership from it takes a separate step.

**[Two extra turns set the precision limit.](experiments/514-tolerance/)** At the quarter lap an extra turn shifts the predicted position by half a swing. Two extra turns bring it back to the same position. With accuracy e/n² the limiting value of e for the consecutive pair is about .10335367808. For each fixed e below that value, recovery works for all sufficiently large counts. Above it an odd count and the count two higher can share both readings. Equality is open.

[Moving the mark a little earlier](experiments/517-detune/) improves this limit. A larger gain comes from [counting a short stretch](experiments/515-stride/) between the two readings. At ten million turns, one version tolerates about 31,600 times the original brightness error. The camera needs a temporary counter and an unchanged copy of the first reading to choose the later peak.

**[A third peak can correct a missed or doubled count.](experiments/519-split/)** Save it one third of the way through the local countdown. Its height tells us how much of the total fading occurred in the first stretch. That reveals which stretch went wrong. Splitting [exactly in half](experiments/521-alias/) can fail. Even with a perfect brightness sensor, [the two outer heights alone](experiments/520-slip/) can agree at 10,000,000 and 10,000,176 turns.

At that split [two extra bits](experiments/524-label/) from the middle peak suffice for the original count. To handle many errors, save the full height [much earlier](experiments/522-many/). That choice corrects 72 net counting errors in each stretch for every starting count from ten million upward. [A 73rd can break the guarantee](experiments/526-boundary/). With [the golden angle fraction](experiments/525-golden/), ratios of Fibonacci numbers explain when different counts can look alike.

**[Which peak did the camera keep?](experiments/527-anchor/)** Aim for the third peak below the mark. Even if the camera saves one peak early or late, two heights reveal both the starting count and the saved peak’s position from launch. The reader can still be unsure whether the camera made a mistake. A single comparison with the first low peak settles that question. This assumes an accurate countdown after the first save.

If the camera starts [anywhere near the mark](experiments/531-pilot/), it can use the next peak to choose a longer wait, then discard that peak. Two heights and one bit identifying which group of waits it chose suffice. [Following the wave from launch](experiments/533-swings/) also shows what goes wrong at small counts. At 10,000 turns one trial needed 2,708 more peaks and had only 862 left.

**Can we leave out the extra bit?** When the first height is fixed, [even a camera that knows the count](experiments/535-limits/) can fail to communicate it by picking the last height. Give it [three neighboring choices for the first peak](experiments/537-choice/). Now it can send just two unaltered heights. The pair itself tells the reader which wait to use. The camera needs six measurements and a local counter for this rule. [Two starting choices](experiments/539-adjacent/) also work if we allow a longer wait. The camera now needs four candidate heights. [Avoiding a rounding boundary](experiments/542-rounding/) protects the three-start version when measurement and delivery share the original error budget.

**Can the camera choose before it sees the last peak?** [One pilot reading halfway through a revised wait](experiments/562-early/) suffices. The reader still gets only two heights. [The 99% version](experiments/543-causal/) also has a [finite precision guarantee](experiments/554-precision/). [A lower bound](experiments/548-pilot/) lets us change both the choice and the reader. For these two timers even unlimited storage cannot guarantee success if the camera commits too early. A [second oscillator](experiments/550-latch/) can make one of the comparisons under additional physical timing assumptions.

What if one of the heights is false? [Four saved heights](experiments/529-false/) can correct any one replacement after recording from a hundred million turns upward. The waits between them grow by 3,000 returns each time. The changing gaps let the reader work out the wait even if the first height is lost. [Checking three nearby peaks first](experiments/532-trigger/) also protects against one false value before the countdown. Both versions assume the camera detects every swing.

What if we keep the arrows' directions too? With a one-cycle sine ripple and 98,209 turns the strongest signal can be one turn off. A [second peak two places away](experiments/459-spectrum/) reveals the count halfway between them. Take [five arrows at a time](experiments/462-sparse/) with precise shifts between groups. Just 35 sites can distinguish over a million possible counts in one example.

## What changes a winding

**One turn persists under the assumptions of this model.** In [a continuous ring](experiments/156-persist/), the two sine waves in the launch make the field pass through zero [exactly once](experiments/183-slips/). That crossing changes the winding from zero to −1. By time 13, damping has left too little energy for another crossing. A [small enough maximum change](experiments/189-perturb/) in launch velocity preserves the single crossing. A [small root mean square change](experiments/192-ripples/) can preserve the final turn while allowing any odd number of crossings.

The starting pattern can even have the same distribution of push speeds in every block. On [one 72-block ring](experiments/351-pulses/), a single pulse per mark leaves zero turns and two half-width pulses leave −1. Both counts hold forever from time 7π.

What if the wave already has two turns? On a ring with two dips, [one push](experiments/429-weights/) lifts both and a second push lowers just one while lifting the other. Give the second push weight .45 and both turns survive. Raise its weight to .55 and one survives. The [interval between those settings](experiments/430-bracket/) contains at least one switch. Its exact location and whether it is unique remain open.

Give the pushes [equal weight](experiments/440-midpoint/). By the first observation the two short arrows have both grown and are still rising. One gained more than .03 in length. The other gained only about .000000032. Take this observation as time zero. The second arrow reaches [one early maximum](experiments/446-maximum/) near time 3.80014. It [passes through zero exactly once](experiments/449-latezero/), near time 30.462377. One turn remains forever. This puts [at least one switch between .45 and .50](experiments/443-equal/).

The [finite preparation](experiments/434-finite/) works from a preparation parameter of 94 onward. The guaranteed error allowance in the launched wave and its velocity is already smaller than 2⁻¹¹³ at 94 and shrinks with longer preparations.

For sufficiently long preparations a [smallest error preserving reflection](experiments/437-distance/) can change the final profile. The turn count might still agree there. For arbitrarily little extra cost we can change the permanent count too.

On [another 72-block ring](experiments/381-twomovies/), moving the same 36 pulses changes the permanent count from zero to +1. Hide the starting position and two short movies at any spacing give only a 50% chance of telling which wave keeps the turn. For this pair, [six half-block views](experiments/388-cameras/) identify the count with probability one if earlier answers guide the next view. Fix all offsets beforehand and the minimum is twelve.

## What sign readings can tell us

**How many signs can reveal a prime?** Give primes and screened composites equal weight in [N,2N). Choose where to look at a wave of n turns and compare the arrow with a reference. With [three random signs at chosen positions](experiments/387-arrows/), feedback scored 86.71% at N=128 and 58.57% at N=8,192 in a small menu. As N grows, even √(log N) signs at [arbitrary positions](experiments/390-projections/) give a best limiting score of 50% under a [real-zero gap stated in two recent preprints](experiments/390-projections/PLAN.md#what-assumptions-concern-zeros). Older estimates alone give a 75% ceiling at that budget.

A [sorter wired with both lists](experiments/393-gaps/) can route all the power to the correct output on a single pure wave. For the screened counts from 256 through 511 it needs exactly 76 input sites. An instrument that reports [one noisy average](experiments/380-grids/) can classify those same counts from 57 sites.

Give every count equal weight and [require a perfect prime decision](experiments/416-timing/). From 64 through 127 no prime can be confirmed in fewer than five signs. After screening, only one composite remains. Now each prime has a way to get a certain answer in just one sign, while the lone composite needs at least four.

Ask the binary detector a different question. [Is the number of turns a sum of three squares?](experiments/413-shellgame/) On a steady wave with a known start, each sign can reveal the next binary digit. Through 262,144 the worst case takes 17 signs. With all counts equally likely, the best average tends to **three** as the range grows through powers of two.

## How launches and grids affect the answer

**The shape of a push can decide whether a rotating cloud holds together.** Start two copies with the same power at every point, the same total charge and the same energy. Change how the internal direction varies across the cloud. In one [3D comparison](experiments/34-open/), 99.94% of the starting charge remained inside radius 30 in one copy and 8.17% in the other at time 6,000. A [calculation on the steady shape](experiments/28-shaping/) explains why a phase proportional to distance squared is so effective.

**A grid can give a different answer.** In [one test](experiments/115-protect/) four of 28 inputs gave different permanent windings on two grids. A proof for all future steps on one grid leaves the continuous equation open. The [experiment index](EXPERIMENTS.md#findings-by-question) gives the assumptions and links to the checks.

Winding is a familiar consequence of continuous directions on a closed path. These experiments ask when dynamics selects and preserves it. They provide no evidence that arithmetic originates in physical vibrations.

## What held up when we tried to break it?

We [wrote down failure criteria](FALSIFICATION.md) before the next tests. The strongest result came from tracking the charge in a single outgoing wave. At two new frequencies its current matched the total loss within 0.08% across 24 launches in the later measurement interval. At the fourth harmonic the same test failed for half the launches. Two other claims needed narrower wording. The clock ratio depends on which clouds we pair, and the collision windows depend on how long we wait.

For each promising result, **try to disprove it before relying on it**. Write down a competing explanation and a result that would change the conclusion before running the follow-up. Choose a test that separates the explanations, such as changing the detector, measuring the same quantity another way or predicting a new case. Record failures and unresolved cases alongside successes. Label tests chosen after seeing the data.

Revisit familiar constants, Fibonacci patterns and fractal scaling when a measurement gives a reason to look. State the units or use a dimensionless ratio. Check whether we supplied the number, derived it or noticed it afterward. Compare against nearby alternatives and predict what should happen at a new size or resolution. Keep the search range and the misses visible.

## Open questions

Can we predict where a ring will shed turns away from the sharp edge? The [first model](experiments/83-thresholds/) got the remote net change right in 36 of 85 settings where it was nonzero.

When a spontaneous turn leaves the central region, does its zero move outside, meet another zero or disappear as a loop shrinks? Follow the zero through time in the original field and in the isolated copy. A final count cannot distinguish those histories.

Does the order in which three vortices meet affect the outcome? Compare launches with the same total winding and nearly the same energy and momentum. Change which pair meets first, then measure the outgoing cores and radiation.

Does a weak three-dimensional distortion change which harmonic carries the most radiation? The loss measurements impose spherical symmetry. A useful next test would add one angular pattern at fixed charge, compute which combinations of the two frequencies can travel and compare their power at several distances from the core.
