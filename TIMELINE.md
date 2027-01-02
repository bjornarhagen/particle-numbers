# Research timeline

[Project overview](README.md) · [Study index](EXPERIMENTS.md) · [Guided examples](EXAMPLES.md)

**December 2026 – January 2027 · Selected milestones through study 677 and follow-ups**

I started with a question about numbers. A week later I was asking whether a broken simulation could still give the right answers.

I’m the programmer who started Particle Numbers. I brought the initial idea, chose directions to pursue and asked where the results might be misleading. ChatGPT and Codex proposed many follow-ups, wrote and ran simulations, worked through mathematical arguments, checked results and drafted this account. The questions are paraphrased. Study dates mark when the notes first entered the working project. Follow-up dates use the project reports. The first public release was on 27 December.

## 20 December · Could a number be a moving pattern?

**I asked** whether a whole number could be the shadow of something that moves in more dimensions. I’d come across the idea in short videos and imagined a vibrating ring. Could a wave pick a whole number on its own? What if we took away the ring?

**The AI started with a ring of arrows.** It gave them random pushes and counted how many full turns their directions made over one lap. That count is called *winding*. With an ordinary closed ring, [study 01](experiments/01-ring/) found zero, one, two or three turns in magnitude. Changing the way the ends joined changed what counts were possible.

In [02](experiments/02-box/), loops formed in a simulated box without anyone drawing them first. [03](experiments/03-twist/) carried over only their lengths. It put a new wave on each of 432 loops. On the finest grid, 79 settled and all 79 recovered after a stretch.

**I picked up on an AI suggestion.** Could [rotation over time](experiments/06-rotation/) keep a ring open? In that model the free ring still shrank.

## 21 December · What does zero mean after a collision?

**I asked** about primes and the number 137. [A wave made 137 copies](experiments/27-revivals/) when the AI chose a particular time. Changing the time produced 135 copies just as readily. The clock supplied the distinction.

Reading about [colliding waves](experiments/29-windows/) led me to another question. **Could a +1 wave and a −1 wave do arithmetic by cancelling out?**

**The AI tracked both the total and the individual turns.** In [55](experiments/55-collisions/), two vortices with opposite turns vanished from the observed region. An opposite pair appeared again. The total around both stayed zero throughout. [A second simulation](experiments/59-recheck/) reproduced the return. We still can’t say whether these were the same two objects.

**An AI follow-up** brought the investigation back to shadows. At one instant, [three views of one ring](experiments/93-shadows/) gave **5, 4 and 3 turns**. By the last measurement all three gave 2. In a separate comparison of [pairs of waves](experiments/89-homometry/), the AI caught a distance error. [Correcting it](experiments/95-chords/) raised the number of clear differences from 52 to 53 out of 384.

## 22 December · Can you see a prime?

**The AI turned my question about primes into a test.** Take one ring with 19 turns and one with 49. The first count is prime and the second is 7 × 7. At half, a third and a fifth of a lap, the arrows point in exactly the same directions on both rings.

Moving one sensor to a quarter lap separates this pair. [Study 291](experiments/291-eyes/) explains why a fixed finite set of sensors with measurement error cannot decide primality for every positive count in this model.

## 23 December · What if the measurements are exact?

**The AI challenged the measurement itself.** It compared neighboring arrows at 400 sites and averaged the results. When the arrows could vary in length, [a three-turn wave and a four-turn wave](experiments/433-amplitudes/) gave exactly the same average. The averaging step could lose a whole turn even with perfect readings.

## 26 December · The camera gets a choice

**The AI gave the camera a choice** between two consecutive peaks as the start of a measurement. In [539](experiments/539-adjacent/), a reader could recover counts of ten million or more from two unaltered peak heights under tight limits on measurement error. The camera watched continuously and counted peaks. Its choice of which pair to send carried information.

## 27 December · Could the camera decide in advance?

**I asked** whether the camera could commit before seeing either distant peak. I also wanted to know how a classical wave detector compares with a simulated quantum detector.

**The AI changed the timing rule.** With a revised timer and precise counting, the camera could commit [99% of the way through the wait](experiments/543-causal/). A [later design](experiments/562-early/) moved that decision to halfway. In separate tests, [quantum rules](experiments/544-eraser/) and [classical waves](experiments/545-detector/) could both produce interference patterns that became visible after sorting the readings. In the classical example, varying the initial detector strengths had hidden the pattern.

## 27 December · Could a bug give us the right answer?

**I asked** how we could catch a bug if its side effects looked like an interesting mathematical pattern.

**The AI deliberately broke an equation.** In [637](experiments/637-audit/) the faulty simulator conserved energy and still got the tested decisions right. A small change in the wave leaving the detector exposed the fault. In [638](experiments/638-oscillator/) a simpler oscillator agreed with the nonlinear model on 1,414 of 1,440 decisions in the final energy test.

A detector can give the right answer for the wrong reason. Measuring what left the encounter helped tell those explanations apart.

## 27 December · First public edition

I wanted other people to be able to inspect the work while it was still in progress. The AI prepared an edition through [study 648](experiments/648-loss/) with 640 studies in full, two in part and six as source notes. [Sources and omissions](ATTRIBUTION.md) explains what readers can reproduce from this edition.

## 27 December · Does remembering more help?

**An AI follow-up** found that [one fixed rule](experiments/649-universal/) handled both of the earlier noise laws at the specified timing. In [a different task](experiments/650-evidence/), the best action depended on the hidden law. Earlier examples could help.

That made the comparison important. In [672](experiments/672-replication/), the changing memory led by 0.454 percentage points on the main comparison. Giving both designs two calibrated thresholds reduced the gap to 0.038 points, with a paired standard error of 0.031. A linear receiver performed similarly.

## 27 December · What can follow zero?

**Back to my original question.** How much can I predict if I keep only the number?

**The AI kept the view fixed.** After the same addition and wait, [two apparently identical readings](experiments/675-masks/) led to opposite turns. [Study 677](experiments/677-reach/) asked how far apart the answers could get if we fixed the waiting time and the highest frequency first. A [shorter argument](experiments/677-reach/proof/NOTE.md) separated that question from how precisely we could prepare the waves.

**I also asked** whether the same object could show 1 and 3, reverse their order and show 4. How much of that work would the observer have to do? In a separate follow-up the AI tried a [receiver that counts signed returns](followups/loops/). Two fields with the same nine visible loops left different answers, 3 and 9. The choice of detector mattered.

**I asked for another look at the earlier work.** An AI review flagged a detail in [03](experiments/03-twist/). The simulated kick depends on the loop ID. Changing which loops qualify can also change their order and the kick each receives. A fair comparison needs to keep the launch and its kick together.

## 27–28 December · Which details can stay hidden?

**An AI follow-up** required the starting waves to agree at every brightness measurement and in the power at every signed frequency. [Small examples](followups/waves/) still gave several later answers. A [second argument](followups/clock/) explored a whole interval of answers when the band can grow. The written estimates depend on how we construct the waves.

## 28 December · What did we actually check?

**The AI formalized the free range result** from 677 in [Lean](experiments/677-reach/proof/). The proof allows a different launch for each answer. A [second Lean proof](followups/shared/) showed that we can keep the whole brightness curve and the power at every signed frequency identical across launches and still cover any requested interval around zero. The wait must be outside the multiples of π, and the proof allows a larger band. It leaves open how practical the preparation would be.

**Two other AI follow-ups** changed the receiver. One passed [sampled outputs between logic gates](followups/logic/) using a clock and fresh memory. The other [held the input still](followups/spatial/) and let a smaller output ring settle. It traded the clock for spatial alignment and calibration. These are different designs.

## 28 December · Can a gate pass its answer along?

**My question about the observer** was how much of the calculation we give it in advance. A proposal to use three arrows per wire made that question concrete.

**The AI tested two places to put a fixed rotation.** Applying it to the input could change the bit. Putting it in the receiver let [36 NAND gates add two four-bit numbers and a carry](followups/triangles/README.md#reuse-and-arithmetic). All 512 combinations passed with held inputs.

**A timing test exposed a limit.** A rotating triangle still read 1 at every instant. With the other input fixed at 1, [the delayed receiver](followups/triangles/README.md#what-time-does-the-answer-describe) returned 1 when simultaneous NAND required 0.

**I asked whether that answer could be right from another perspective.** The AI traced a camera moving one site per tick. On this particular wave, the camera keeps seeing the same direction. That gives zero turns on the moving input, so NAND with the stationary 1 gives 1. The delayed receiver reaches the same answer here, but it skips part of the camera’s path.

**A separate AI test** used [continuous local interactions](followups/continuous/). Changing the angle of a reference changed NAND to NOR. The output triangle supplied the decision rule. Reading before the waves settled could still give a bad answer.

## 28 December · Could I choose the calculation later?

**I asked** if one preparation could give me several arithmetic operations. Could I get rid of a second lane that supplied a reference count?

**An AI suggestion combined two earlier ideas.** Keep the shapes and guides from the two-lane model. Let one side stand still and give each point two faces. The direction of approach chooses which sign to record. This became the [one-lane model](followups/six-views/).

**AI follow-ups tested what the observer had to keep.** The [formal proof](followups/six-views/Encounters.lean) places four labelled points on each branch before the query. A complete recording gives six answers. Pooling all the signs and counting the hits loses information. A [different reader](followups/six-views/FineReadout.lean) recovers the numbers with finer measurements and an integer grid.

**A test changed the question.** A simpler detector got all six readings right. At [one more setting](followups/six-views/MATH.md#a-seventh-question), it gave 2 where the full rule gave 1. The original recording with just four labels cannot answer that extra question. The test used the whole shape. I can choose among the recorded views after a lap. Using an answer in another calculation takes a fresh launch.

## 29 December · Can waiting change what a number tells us?

**The question I asked.** Could an intermediate view explain something the ordinary number misses, even if the full object is more complicated? I wanted to try both building in familiar rules and looking for relationships we hadn’t supplied.

**The AI-assisted investigation.** Keep the ring equation and turn counter fixed. At [four waits](followups/wave-clock/) a pattern of initial directions can store four chosen integers. This is deliberate encoding. At two other waits the changes from the starting integer have to cancel whenever the readings exist. That restriction follows from the equation and equal starting lengths.

**A correction during review.** In two cases we mistook the shortest sampled arrow for a bound along the whole curve. For example, the sampled minimum exceeded 0.13607 while the curve dipped below 0.13604. The [new construction](followups/wave-clock/MATH.md#what-protects-the-sampled-count) gives a bound along every segment.

## 31 December · Can one result drive the next?

**The question I asked.** Could we give particle numbers their own simple world and watch what happens? I wanted to keep one ordinary reading throughout a calculation and see what other readings of the same objects might reveal.

**Ongoing experiment.** The AI first tried a clocked spring model in which one multiplication fed another. One exact reading depended on the chosen tick. Refining the clock changed the answer. We now study [the discrete rule on its own terms](followups/moving-numbers/).

Three pairs representing one passed through a multiplication, an addition and another multiplication. The resulting pairs were (6, 4), (4, 6) and (8, 2). A fixed sum gives ten every time. Their differences retain information about the initial choice. The wiring and two reference signals supply essential parts of the arithmetic.

**What the final answer hid.** The output looked right even with extreme motion elsewhere. We limited the force on every link and checked all sites through six ticks. Longer sequences, reuse of the same physical sites and input errors remain open in this version.

## 1 January 2027 · Which part of the motion remembers?

**The question.** Could a fixed observer recover the original pair after multiplying by zero? The earlier example used two positions chosen after looking at the results. It held the other inputs fixed.

**A failed generalization.** Vary the other inputs and every one of the old pair’s 377 possible readings becomes ambiguous. A symmetry explains the problem. Interchanging the first two inputs changes nothing from the third layer onward.

**Ongoing experiment.** The AI found [three sites in the second layer](followups/moving-numbers/OBSERVERS.md) that recover the first input for all 15,625 combinations in the chosen box. A new table works at several times and force limits, then rejects most readings at other limits. The same study tests drawing a unit pulse from an ordered input and clearing the work sites for a second job. Each requires additional structure.

## 1 January 2027 · What can a perfect prediction miss?

**The first multiplication has pairs of sites with the same inputs and different numbers of outgoing links.** Subtracting their positions removes the common input. The difference retains a pulse from an earlier time. [Paired measurements](followups/moving-numbers/TWINS.md) recover both factors on the test box even when the observer has to infer the force limit from 16 possibilities. This takes 32 sites and two exact observation times.

**A separate [modular circle experiment](followups/moving-numbers/CIRCLES.md) starts with an image and adds a motion.** At width 2026 two possible starts always have the same sum. At 2028 identical readings can hide different sums forever. At either width we can predict all future readings from three colors. The choice of motion determines which combination of coordinates the observer sees.

## 1 January 2027 · How does the observer know when to read?

**A valid pulse can look like silence.** One selection of four positions identified both factors when sampled at the right time, yet gave four zeroes on a valid launch. A [different choice](followups/moving-numbers/ARRIVAL.md) puts the silent case just outside our input range. Allow one extra unit per cell and a fifth sensor becomes necessary among the signed rows we tested.

**On the grid, an unknown start can change the answer.** A [second moving point](followups/moving-numbers/PHASE.md) supplies a rotating reference. It lets one alternating sensor recover the phase and two arithmetic readings. The shift is deliberate and the observer must know which point comes first.

## 1 January 2027 · Can the next answer move another site?

**A second zero can disappear for a while.** Send another zero into the multiplier without clearing the first motion. In 59,682 of 187,500 tests, every position outside the launch layer agreed with silence for at least 12 ticks. [Seven positions](followups/moving-numbers/REPEAT.md) later recover the second factors under a particular preparation.

**A different [15-site adder](followups/moving-numbers/STREAM.md) gives a sum every tick.** Each sender shapes its own signal over five ticks. The passive positions stay so close to zero that even connecting them all to another resting site has no effect. Offsetting a probe lets it notice an arrival but changes later answers. A rounded linear force reproduces the adder's behavior.

## 1 January 2027 · Where did the product come from?

**One [new listener](followups/moving-numbers/TAP.md) learns which input came first by connecting to the senders.** The original eleven passive readings survive. The senders take the reaction.

**A separate [bit product](followups/moving-numbers/PRODUCT.md) appears on one undriven site.** Its companion carries the part of the first bit that the second blocked. This pair keeps the reactions predictable for each sender. A [table and transport test](followups/moving-numbers/ROUTING.md) separates the cost of specifying answers from the cost of moving them.

## 1 January 2027 · Which pulses have to wait?

**Two [freely moving pulses](followups/moving-numbers/COLLISION.md) can do a bit calculation.** A meeting on a site delays both pulses. A crossing between sites leaves both on schedule. The same reading point gives addition or multiplication when we change the launch.

**There is another way to follow [a whole train](followups/moving-numbers/TRAINS.md).** Shift the starting points, move them freely, sort and undo the shifts by rank. A close pair can break the rule. Measuring [gaps between neighbors](followups/moving-numbers/GAPS.md) instead of displacements makes the description work for denser inputs under specified settings.

## 1 January 2027 · Can the same motion give two kinds of arithmetic?

**The first test used [three pulses and five pulses](followups/moving-numbers/METER.md).** Two neighboring gaps register totals of 8 and 38 in prepared units. The first total gives the sum. Half the difference gives the product. Both come from the same run with no commands after launch.

**The [location of each meeting](followups/moving-numbers/POLYNOMIAL.md) can stand for a different power of x.** We used this to build inputs with two spellings of zero. Under [one fixed reading](followups/moving-numbers/READERS.md), both zeros keep giving the same ordinary sums and products. The same records give different answers when we change the evaluation point.

**The limits matter.** The inputs use a particular order and timing. A [delivery marker](followups/moving-numbers/TIMING.md) can appear before the calculation finishes. The proof concerns prepared integers. A new full calculation needs a way to launch the recorded coefficients again.

## 1 January 2027 · How far apart should two sensors be?

**For a particular [linear measurement](followups/moving-numbers/APERTURE.md), a third nearby site can replace an arbitrarily long spatial separation.** The two central histories for the launches (2,0) and (0,2) add up to those for (1,1). That prevents a linear reader at those two sites from giving the correct product. We derived a bound on how large the inputs can be for any chosen pair and checked it by constructing the measuring schedules.

## 1 January 2027 · A detector that pushes back

A passive [record of the encounter](followups/moving-numbers/PROBES.md) works on a finite schedule with an explicit precision cost. A [motion balance](followups/moving-numbers/MOTION.md) recovers a product even in a linear control. The location of the signal distinguishes the two paths.

## 1 January 2027 · A moving answer and a mechanical limit

[Linear paths](followups/moving-numbers/STRING.md) carry a record into a [second operation](followups/moving-numbers/HANDOFF.md) without an external restart. A [time refinement test](followups/moving-numbers/MECHANICS.md) shows why the tick size matters. The same experiment can give 15 for a product at one step and about 3.90 on refinement.

## 1 January 2027 · Using one record format

[Two independent results](followups/moving-numbers/RECORDS.md) can serve as operands. A [six-factor run](followups/moving-numbers/REUSE.md) checks two evaluations after repeated use. The network is designed for a bounded computation. The coefficient positions used in the demonstration have a 225-bit grid denominator.

## 1 January 2027 · What makes a reading ordinary?

A [grouping test](followups/moving-numbers/GROUPING.md) singles out total signed area for a family of ideal wave interactions. Changing the output scale can remove the restriction. A [string experiment](followups/moving-numbers/SAMPLING.md) shows how identical position samples conceal different transfers of momentum. The [reciprocal model](followups/moving-numbers/RECORDER.md) pays for the energy of a recorded result.

## 1 January 2027 · Does an answer have to stop?

I asked that each round consider the mathematics, possible physical models, how they connect, and what could improve the next test.

In one [continuous construction](followups/moving-numbers/TRAVELLING.md) a wave carries a result directly into the next interaction. A [sharper error estimate](followups/moving-numbers/CALIBRATION.md) reduced the sufficient gain by a factor of 654,350 for one three-input task. It also explained a small false signal when we reversed two waves. The [initial accuracy guarantee](followups/moving-numbers/RESOLUTION.md) depends on a small signal. In another [the moving direction](followups/moving-numbers/POLARIZATION.md) can supply exact products by using extra axes. We also checked whether the answer could be sitting in the starting orientation.

A question about constants returned. [Adding one](followups/moving-numbers/SHEAR.md) gives an inverse golden ratio limit on the amplitude under a particular convention. [Changing units](followups/moving-numbers/UNITS.md) changes the limit, and [errors at every step](followups/moving-numbers/NOISE.md) are more restrictive than a noisy last measurement. This gives us a way of testing what a constant means before trying to interpret it physically.

## 1 January 2027 · What kind of zero can another wave detect?

**Two [balanced zeros](followups/moving-numbers/BALANCED.md) moved the receiver.** The leading result cancels as expected. A cubic correction survives in both the displacement and integrated velocity of a coupled string.

**A [change of equation](followups/moving-numbers/CURRENTS.md) made cancellation exact.** In a known three-component field model, a pulse that travels along one internal axis and returns can leave an arbitrary opposing stream unchanged. The [discrete version](followups/moving-numbers/SPINS.md) matches an established spin interaction on unit inputs. We checked 961 pairs of signed sequences. Returning along a [different path](followups/moving-numbers/LOOPS.md) can turn the next wave.

## 1 January 2027 · Looking inside a small error

**A second product appeared in a correction to the first.** In a model of reciprocal strings, two pulses with zero signed area can leave a [signal proportional to the product of their first moments](followups/moving-numbers/MOMENTS.md) at leading nonzero order. The second interaction uses the moving result directly.

**The shape suggested a [three-coefficient experiment](followups/moving-numbers/TRIPLES.md).** Both senders represent three integers independently. We recover the low three coefficients of their polynomial product by weighting five samples and rounding. We [proved a sufficient error margin](followups/moving-numbers/SIXTH.md) under the specified preparation. Making the interaction extremely weak [broke the floating-point reading](followups/moving-numbers/INTEGRAL.md). The next question is how much work it takes to use these answers again.

## 1 January 2027 · How small can the receiver be?

[One misplaced sensor](followups/moving-numbers/POSITION.md) gave a wrong coefficient even without velocity noise. Making the carrier level near the sensors [protects one part of the answer](followups/moving-numbers/PLATEAU.md). Widening every sensor [introduced a different error](followups/moving-numbers/APERTURE_BIAS.md).

**Four equal pulses with uneven spacing let us use four sensors.** The [successive gaps](followups/moving-numbers/FOUR.md) have ratios 1, 1/2 and 1/3. They make the second integral of the carrier advance equally from center to center. A [rank calculation](followups/moving-numbers/SENSOR_RANK.md) explains why three points fail under this calibration rule.

There is only one [ordinary real reading](followups/moving-numbers/FORGET.md) on these three labels. A later observer may need all three. Simply [copying the measured wave](followups/moving-numbers/COPY.md) fails to prepare another such input.

## 1 January 2027 · Agreement with silence has limits

A [pulse invisible to all three arithmetic readings](followups/moving-numbers/DEFORMATION.md) leaves a small, provably nonzero signal. A [common origin](followups/moving-numbers/ORIGIN.md) explains why three bilinear moment readings fit together. [Changing the distance](followups/moving-numbers/SENDER_GAP.md) between the launch pulses can change a hidden answer. So can [moving the sensors](followups/moving-numbers/ALIGNMENT.md), by a different rule.

The [cost of reading a hidden product](followups/moving-numbers/COMPARISON.md) is high. In a second model a [probe restores both senders](followups/moving-numbers/RESTORATION.md) after measuring a product. [Nested windows](followups/moving-numbers/NESTED.md) let the same probe serve larger inputs. The price includes turning both input numbers into angles.

## 1 January 2027 · Can the same wave show one answer and keep the others?

The [response linear in each sender](followups/moving-numbers/RELATIVE_SERIES.md) contains the entire distribution of relative positions. A [finite design](followups/moving-numbers/FIVE_WORDS.md) can extract five product coefficients with an impractically strict measurement budget.

**A single point can isolate ordinary multiplication** when the [accumulated carrier crosses zero with nonzero slope](followups/moving-numbers/SIMPLE_ZERO.md). If every zero has zero slope, even the full mixed profile has [no exact reader of uniformly bounded gain](followups/moving-numbers/ORDINARY_GAIN.md) over all smooth signed pulses. Keeping all moments also changes [what selects the ordinary scalar reading](followups/moving-numbers/FULL_READING.md).

## 1 January 2027 · Which answer can a noisy instrument trust?

In one two-stage wave model, [requiring bounded measurement gain](followups/moving-numbers/STABLE_CHOICE.md) selects total signed area among real arithmetic readings visible to smooth pulses. This statement uses the part proportional to both input strengths. [Another view](followups/moving-numbers/QUIET_VIEWS.md) remains possible but loses precision.

A [median of three observations](followups/moving-numbers/MEDIAN.md) handles a carrier family that defeats any common linear reading in the ideal setting. It also gives a [finite integer guarantee](followups/moving-numbers/MEDIAN_WINDOW.md). For arbitrary real inputs a finite set of spatial averages can give [exactly the same measurements as silence](followups/moving-numbers/APERTURE_COLLISION.md) even without noise. The receiver assumptions decide which claims survive.

## 1 January 2027 · Can the product remember both inputs?

**I wanted one ordinary view through a whole calculation, then a chance to look at that same object from another direction.** The [moving packet](followups/moving-numbers/PACKET_SHEAR.md) uses its vertical center as the number. Sliding the cloud horizontally and then shearing it multiplies. For 2 × 3 the vertical center is six, the horizontal center two and the tilt three.

**What did we supply?** The shear already contains a product. Each result needs a fresh cloud and fixed connections to the right senders. [Eight tracks](followups/moving-numbers/PACKET_CHAIN.md) carry a calculation without stopping to measure the intermediate values. On the [last cloud](followups/moving-numbers/PACKET_VIEWS.md) you can still tell 0 × 7 from 7 × 0. Their effects on the next blank are identical.

## 1 January 2027 · What does the second reading do next?

A [second vertical coordinate](followups/moving-numbers/TWIN_VIEWS.md) can influence later encounters. Depending on the chosen shear, the same operations can have no ordinary real reading, one or two. With the rule that preserves independent changes of scale in the second coordinate, a [zero can carry a slope of ten](followups/moving-numbers/TWIN_SLOPE.md) through a calculation. This implements the familiar dual-number rule for forward automatic differentiation. The rule and the initial change were supplied.

## 1 January 2027 · When does an extra sensor change the answer?

One [smooth wave sample](followups/moving-numbers/POINT_PAIR.md) can hide two different positive products. An ideal [arriving wavefront](followups/moving-numbers/EDGE_PAIR.md) carries two independent readings that determine the exact product. A longer chain needs [as many linear measurements as inputs](followups/moving-numbers/EDGE_MINIMUM.md). At a quarter turn one extra measurement makes the result stable, with [a sharp gain](followups/moving-numbers/QUARTER_GAIN.md) that grows like the square root of the number of inputs.

Real measurements have width. A [common finite window](followups/moving-numbers/FRONT_STRIP.md) works for bounded integer products in the complete equations. [Different windows](followups/moving-numbers/STRIP_FIELD.md) can turn one into zero. The noise tolerance for smooth signals is very demanding.

## 1 January 2027 · What if we leave the motions unspecified?

**I wanted to try both routes.** Build the arithmetic into a model, then take some rules away and see what survives. Two [unspecified motions](followups/moving-numbers/MOTION_LAWS.md) allow just γab or a+b+γab when exchange and one grouping law hold for every centered starting cloud. The clock of each motion already adds signed strengths. We still need a calibration. On a [previously untested shape](followups/moving-numbers/BLANK_TEST.md) an apparently perfect multiplier can change its gain by over 30%.

A [reciprocal internal interaction](followups/moving-numbers/DRIVER_RECOIL.md) preserves the arithmetic even while a zero pushes back. The [fresh receiver](followups/moving-numbers/REUSE_LIMIT.md) does real work. A smooth reversible device cannot overwrite an unrestricted linear register with a product near two simultaneous zeros.

## 1 January 2027 · Can we keep the answer and restore the working clouds?

The [internal contact maps](followups/moving-numbers/CLEAN_COPY.md) can copy a result onto a centered packet, then restore every other packet by reversing the contacts. This uses Bennett's established reversible computation method. A physical return route and sign controller are still missing.

## 1 January 2027 · Can the motion itself put the work packets back?

The [return path](followups/moving-numbers/RETURN_ORBIT.md) makes the same packets meet twice. A fixed [energy law](followups/moving-numbers/RETURN_ENERGY.md) gives the interactions opposite signs. A separate copy leaves between the two passes. In an eight-packet calculation, all 343 answers remained correct even when we deliberately kept the wrong sign. The wrong sign failed to restore even one of the 343 working states.

The [overlapping contact test](followups/moving-numbers/RETURN_DYNAMICS.md) showed that a model can conserve energy and give a wrong answer. We also found a way to [keep both operands](followups/moving-numbers/COPY_VIEWS.md) after restoration. It costs additional measurements and timing.

## 1 January 2027 · Can one moving multiplier handle a stream of inputs?

One oscillator accepts different synchronized [incoming pairs](followups/moving-numbers/RETURN_STREAM.md) on successive passes and gives the inputs back intact. A small [frequency error](followups/moving-numbers/RETURN_CLOCK.md) can turn 2 × 3 into a false zero. A [second physical pair](followups/moving-numbers/STREAM_MARK.md) records whether both inputs arrived, with a [sharp error bound](followups/moving-numbers/PARTIAL_MARK.md) for partial forward passes. Stale outputs and reversals defeat that interpretation.

## 1 January 2027 · Can a zero product pass seven to a later operation?

Recovering the two ordered inputs continuously near zero needs [three scalar outputs](followups/moving-numbers/ROLE_LIMIT.md) if one must equal their product. For one direct average of the second input there is an [exact frequency criterion](followups/moving-numbers/SHEAR_READERS.md). Unequal weights incur a [sharp response cost](followups/moving-numbers/LOBE_IMBALANCE.md). A [reciprocal copy](followups/moving-numbers/TILT_DRIVER.md) passes the hidden seven from 0 × 7 into a later shear. This is an engineered interaction.

## 1 January 2027 · When does a second view stop revealing the input?

One [three-position stock](followups/moving-numbers/ONE_STOCK.md) tests the [ordinary motion law](followups/moving-numbers/BOUNDED_MOTION.md) with a [finite noise budget](followups/moving-numbers/FINITE_STOCK.md). A hidden speed change leaves every product right but defeats a direct reading. In a larger family of disturbances, [two averages work beyond the reach of one](followups/moving-numbers/CENTERED_RANGE.md) until even the entire final cloud can coincide for two different inputs.

## 1 January 2027 · What has to travel between two operations?

A [nearest-neighbor line](followups/moving-numbers/LOCAL_SIGNAL.md) gives a sharp timing baseline. A [finite vibrating string](followups/moving-numbers/STRING_RETURN.md) can mediate reciprocal contacts and [carry two readings](followups/moving-numbers/LOCAL_READING.md) in separate uses. In a different model, [straight moving links](followups/moving-numbers/LINKED_STREAM.md) carry a [difference of oscillator energies](followups/moving-numbers/ENERGY_SIGNAL.md). A [writer test](followups/moving-numbers/PHASE_WRITER.md) separates phase-independent transmission from preparation. These are ideal classical models.

## 1 January 2027 · What can a finite observer still recover?

For [grid stocks](followups/moving-numbers/GRID_RANGE.md) the direct range depends on distinct roots. [Repeating a cancellation](followups/moving-numbers/BINOMIAL_RANGE.md) can increase the gap between a single average and the full cloud. A [finite array of measurements](followups/moving-numbers/BIN_READER.md) recovers the second input below half the stock width. For two fair steps, [noise](followups/moving-numbers/BIN_NOISE.md) changes the [sample rate](followups/moving-numbers/CLOUD_SAMPLES.md) before information disappears.

## 1 January 2027 · Can a smooth cloud pass a hidden number to another gate?

A [single calibrated cancellation](followups/moving-numbers/SMOOTH_PHASE.md) works on a continuous stock with arbitrary correlated offsets inside a known shift margin. [Two contacts](followups/moving-numbers/PAIR_CONTACT.md) can use it directly for comparison. [Equal width tests](followups/moving-numbers/FIXED_WIDTH.md) expose the noise cost. [Homogeneous arithmetic](followups/moving-numbers/SCALE_PAIR.md) then reveals a scale that can collapse despite perfect answers.

## 1 January 2027 · How much does one local reading cost?

A [shared interval](followups/moving-numbers/UNIFORM_WINDOW.md) gives an exact single reading for every shift smaller than the half-width. A [smooth version](followups/moving-numbers/FLAT_STOCK.md) also works. Halving the available interval multiplies the best reference [sampling variance](followups/moving-numbers/WINDOW_NOISE.md) by eight. A centered [preparation error](followups/moving-numbers/GAIN_ERRORS.md) can survive averaging.

## 1 January 2027 · Why does a golden ratio appear?

A [two-input update](followups/moving-numbers/SCALE_GOLD.md) has a sharp golden threshold. A [different update](followups/moving-numbers/BEST_CORRECTION.md) lowers it. [Finite errors](followups/moving-numbers/NOISY_SCALE.md) distinguish the scale from the value. Requiring [reversible reset](followups/moving-numbers/REVERSIBLE_SCALE.md) restores a strict threshold for quadratics.

## 1 January 2027 · How slowly can more data help?

A [Gaussian cloud](followups/moving-numbers/GAUSSIAN_STOCK.md) retains the hidden multiplier in its full distribution. The [hard pair](followups/moving-numbers/GAUSSIAN_COST.md) and [convex score](followups/moving-numbers/TAIL_READING.md) put its worst estimation error at logarithmic order under bounded disturbance. A [small Gaussian blur](followups/moving-numbers/BLUR_STOCK.md) can also eliminate a direct reader.

## 1 January 2027 · Can the Gaussian factor of two be closed?

A [finite moment test](followups/moving-numbers/MOMENT_MATRIX.md) gives a [proposed limiting constant](followups/moving-numbers/GAUSSIAN_CONSTANT.md) for the Gaussian experiment. The earlier order estimate stands independently. The proof remains open for outside review.

## 1 January 2027 · How far can a hidden number drift?

For [any known compact horizontal stock](followups/moving-numbers/WIDTH_TEST.md), drift of smaller span leaves the multiplier identifiable. With arbitrary height bias the boundary is exact. For repeated steps the [sampling cost](followups/moving-numbers/CLOUD_RATES.md) changes in stages. In a tilted cloud even [adaptive frequency choices](followups/moving-numbers/ANY_PROBES.md) can lose to one calibrated shape.

## 1 January 2027 · Can a fixed detector use a hidden number?

One [calibrated shape](followups/moving-numbers/FIXED_DETECTOR.md) launches a [mechanical divider](followups/moving-numbers/LOCAL_DIVIDER.md) across many disturbances. [Misalignment](followups/moving-numbers/PROBE_RECOIL.md) leaves a trace. A [clocked correction](followups/moving-numbers/RATIONAL_SCALE.md) removes the golden boundary at a [quantifiable cost](followups/moving-numbers/MINIMAL_RECOIL.md).

## 1 January 2027 · Which arithmetic view survives a change inside?

The [ordinary ratio](followups/moving-numbers/ONE_RATIO.md) is forced under a common scale update. Another model admits a [false second view](followups/moving-numbers/NEAR_READERS.md) to within one millionth. [A second law](followups/moving-numbers/COMMON_READER.md) restores a stable common reading. [Product differences](followups/moving-numbers/HIDDEN_PLANE.md) can reveal its direction without labeling it.

## 1 January 2027 · What if the two devices disagree about the coordinates?

A [relative frame shift](followups/moving-numbers/FRAME_SHIFT.md) preserves the shared unit but defeats the approximate two-rule test. A useful intervention needs an independently checked reference for the other coordinates.

## 1 January 2027 · Can the collision rules tell us how to count?

A [complete finite search](followups/moving-numbers/BLIND_TABLES.md) filters particle laws before choosing any scalar weights. An [established result](followups/moving-numbers/POSITIVE_VIEW.md) gives each survivor a positive arithmetic reading. [Different tables](followups/moving-numbers/TABLE_CHANGES.md) rarely share one. A [repeated bath](followups/moving-numbers/MIXING_READER.md) can expose the weights through population counts.

## 1 January 2027 · Can a packet keep a history while its value forgets it?

When we [remove associativity](followups/moving-numbers/DROP_ASSOCIATIVITY.md), two of 700 small mixing tables preserve ordinary arithmetic while the packets depend on both order and grouping. In [one of them](followups/moving-numbers/HIDDEN_ORDER.md) a single scalar has [145 possible packets](followups/moving-numbers/FIBONACCI_MEMORY.md) after twelve inputs. The new controls test [imperfect mixing](followups/moving-numbers/READER_GAP.md), [changing laws](followups/moving-numbers/SINGLE_CHANGE.md) and [loss](followups/moving-numbers/GROWTH_NOISE.md).

## 1 January 2027 · How much does grouping alone remember?

With identical inputs, [parentheses](followups/moving-numbers/GROUPING_MEMORY.md) select one of 56 states at length twelve. Another grouping can [erase the split](followups/moving-numbers/MODEL_FORGETTING.md). We checked [which constants the rule forces](followups/moving-numbers/CONSTANT_FAMILY.md) and reproduced the distinction with [whole numbers](followups/moving-numbers/INTEGER_MEMORY.md).

## 1 January 2027 · How can we tell if the observer is right?

[Two different tables](followups/moving-numbers/FINDING_WEIGHTS.md) defeat an entire family of calibration trials. A [square-only fit](followups/moving-numbers/SQUARE_TEST.md) reproduces the census and leaves mixed products for [fresh tests](followups/moving-numbers/FRESH_TEST.md). A [four-species example](followups/moving-numbers/ORDER_OBSTRUCTION.md) remembers order while restoring associativity.

## 1 January 2027 · Can the packet remember every letter?

An [associative product](followups/moving-numbers/WHOLE_WORD.md) retains an entire binary word even though its [three real arithmetic readings](followups/moving-numbers/THREE_READINGS.md) all forget the order. In a separate [moving model](followups/moving-numbers/PAIR_COVERAGE.md) we checked whether a single correct gate keeps working when reused. [Correlated launches](followups/moving-numbers/REUSED_PHASE.md) can give the wrong answer on every run.

## 1 January 2027 · What does retaining every letter cost?

With four species and single-particle letters, [six is the least possible weight](followups/moving-numbers/WEIGHT_COST.md) under the stated assumptions. An [exact count](followups/moving-numbers/EXACT_COST.md) prices the population for each word length from three. [An extra pairing reaction](followups/moving-numbers/MATCHED_PAIRS.md) tests equality. [Signed pairs](followups/moving-numbers/SUBTRACTION_VIEW.md) carry rational operations. Both additions cost resources.

## 1 January 2027 · How much did the preparation contribute?

[Adding two identity particles](followups/moving-numbers/COMPOSITE_INPUTS.md) turns a one-bit memory into a complete history under the same binary rule. [Reversing the order](followups/moving-numbers/ORDER_TEST.md) tests a familiar relation between words. The [cost comparison](followups/moving-numbers/BUDGETED_WORDS.md) prices both preparations. [A single run](followups/moving-numbers/ONE_SHOT_MOTION.md) of the moving model can miss the whole payload even when the average is correct.

## 1 January 2027 · When does a letter pair retain every word?

The [two signed readings](followups/moving-numbers/WORD_CRITERION.md) predict whether a full record is possible for any two packet letters with equal arithmetic readings in this four-species setting. [Varying the preparation](followups/moving-numbers/IDENTITY_SWEEP.md) selects the first letter, the last letter or every letter without changing the collision rule.

## 2 January 2027 · Can the packet tell us when it is complete?

An [old criterion for unordered arrival](followups/moving-numbers/COMPLETION_ORDER.md) reveals a failure in the [six-weight writer](followups/moving-numbers/LENGTH_OVERLAP.md). Reassigning only the [hidden count](followups/moving-numbers/ORDER_CAPACITY.md) can protect a bounded range without changing any of the three arithmetic readings. We [price the relabeling](followups/moving-numbers/PREPARE_LENGTH.md) and [compare a separate tag](followups/moving-numbers/RECEIPT_PRICE.md).

## 2 January 2027 · What can a receiver certify from arrivals and flashes?

A [known size](followups/moving-numbers/COUNTED_COMPARE.md) lets a receiver wait for every signal particle. We counted the [minimum states](followups/moving-numbers/COMPARE_MEMORY.md) and [included explicit zero](followups/moving-numbers/MARKED_DELIVERY.md). Even [perfect binding times](followups/moving-numbers/FLASH_LIMIT.md) leave substantial uncertainty between a missing particle and a different word.

## 2 January 2027 · Can the collision table itself reveal a word comparison?

A [fixed preparation](followups/moving-numbers/BLIND_COMPARISON.md) compares arbitrary lengths at a shared unknown integer setting. [Choosing and consuming the contacts](followups/moving-numbers/CONTACT_REDUCTION.md) turns the difference into a visible packet. A small rate of [reverse encounters](followups/moving-numbers/CONTACT_ERRORS.md) can spoil it.

## 2 January 2027 · What is lost without a stop signal or contact orientation?

A [full numerical history](followups/moving-numbers/OBSERVATION_STOP.md) can be misleading. [Two reversed preparations](followups/moving-numbers/TWO_DIRECTIONS.md) fix that problem. The [unordered contacts](followups/moving-numbers/NO_ORIENTATION.md) explain the cost. Separately, [message spacing](followups/moving-numbers/NOISY_RECEIPT.md) distinguishes loss, damage and correction.

## 2 January 2027 · Can a single arithmetic reading recover the entire packet?

In the binary model, [four controlled experiments](followups/moving-numbers/ONE_VIEW.md) on copies recover every hidden count using only changes in the positive weight. A [matching lower bound](followups/moving-numbers/ONE_VIEW_BOUNDS.md) explains four. The same static reading still hides distinctions. This is an experimental result about a constructed observer.

## 2 January 2027 · Which reading works and why do two tables differ?

The [positive reading](followups/moving-numbers/SCALAR_IDENTIFICATION.md) is the only arithmetic character in either example that supports guaranteed full recovery with these controls. [Three measurements](followups/moving-numbers/HISTORY_READBACK.md) also recover an unknown word and its setting. The second table needs [direction](followups/moving-numbers/UNORDERED_SIX.md). Sampling [random orientations](followups/moving-numbers/RANDOM_ORIENTATION.md) connects the failure to a [known walk method](followups/moving-numbers/QUADRANT_CHECK.md).

## 2 January 2027 · When does the observer start watching?

A review exposed an important assumption. [Counting preparation contacts](followups/moving-numbers/PREPARATION_PULSES.md) supplies population information before the observation even starts. A [lower-weight design](followups/moving-numbers/SAMPLE_COST.md) keeps the positive sensor and changes two chamber rules.

## 2 January 2027 · Can a particle announce that the reading is complete?

[Two inputs](followups/moving-numbers/FINISH_CONTRACT.md) already show why a maximum size is insufficient. [Saving empty slots](followups/moving-numbers/BLANK_STOCK.md) gives a replacement for the launch measurement. [Pairwise merges](followups/moving-numbers/MERGE_DETECTOR.md) convert credits into a positive flag.

## 2 January 2027 · How much does freedom to choose the next collision cost?

The [exact type count](followups/moving-numbers/EVEN_TARGETS.md) for two-to-one mergers depends on the binary digits of the target. A [spatial reader](followups/moving-numbers/STOP_INSIDE.md) uses the original collision table to announce completion and leave four measurable weights.

## 2 January 2027 · How much of a reader can the collision table supply?

A [two-copy design](followups/moving-numbers/TWO_COPIES.md) leaves four ordinary weights and a finish signal. It needs prepared samples and distinct outlets. A [single well-mixed vessel](followups/moving-numbers/SAME_WEIGHT_FLAG.md) loses the ability to delay a first flag until three identical deliveries.

## 2 January 2027 · Can numbers share a reference without anybody naming the two hidden types?

A [shared reference](followups/moving-numbers/COMMON_REFERENCE.md) leaves all inputs known up to one simultaneous exchange. [Relative arithmetic](followups/moving-numbers/RELATIVE_ARITHMETIC.md) explains why separate exchanges lose information. [Rare mistakes](followups/moving-numbers/PIVOT_TIME.md) can dominate mean completion times even as their probability goes to zero.

## 2 January 2027 · Can equal answers take measurably different times?

A [tree arrangement theorem](followups/moving-numbers/ORDER_TIME.md) orders the finish-time distributions for the same collection of particles. Exact [series coefficients](followups/moving-numbers/TIME_SIGNATURE.md) distinguish layouts up to sibling exchanges through 32 slots.

## 2 January 2027 · Can one ordinary reading over time recover a whole packet?

[One vessel](followups/moving-numbers/UNFORCED_WEIGHT.md), all contacts active and one ordinary weight suffice under calibrated, unequal rates. The [second drop](followups/moving-numbers/SECOND_DROP.md) separates the light particles, a [balanced pair](followups/moving-numbers/WELL_MIXED_VIEW.md) handles small inputs and a [finite trial](followups/moving-numbers/FINITELY_TIMED.md) tests a limited comparison.

## 2 January 2027 · What if we only weigh a specimen once?

The [mean over time](followups/moving-numbers/MEAN_WEIGHT.md) and even [one exact expectation](followups/moving-numbers/ONE_EXPOSURE.md) retain the information under calibrated dynamics. A [sample bound](followups/moving-numbers/EXPOSURE_RESOLUTION.md) and a [stock intervention](followups/moving-numbers/CHANGE_STOCK.md) show how different statistical recovery can be.

## 2 January 2027 · Does adding particles help on fresh inputs?

The [held-out test](followups/moving-numbers/FRESH_SPLITS.md) contradicts one prediction about when to add stock. We also compare [an ordinary product](followups/moving-numbers/PROBE_COST.md) and [an optional earlier look](followups/moving-numbers/PROBE_TIMING.md).

## 2 January 2027 · Can the table suggest its own clock?

A [distinct-product rule](followups/moving-numbers/OUTCOME_CLOCK.md) makes the first weight loss informative. Two early derivatives [fail at weight 50](followups/moving-numbers/COARSE_READER.md) with both heavy types present. [Three derivatives suffice](followups/moving-numbers/THIRD_READING.md), and a [random shared probe](followups/moving-numbers/SHARED_RANDOMNESS.md) preserves arithmetic relations.

## 2 January 2027 · Can we tell the particles from the clock?

[Location and motion](followups/moving-numbers/ROOMS_AND_SPEEDS.md) can give opposite rate differences. A [variable clock](followups/moving-numbers/CLOCK_MIMIC.md) can imitate a different reaction law. A [random switch](followups/moving-numbers/REFERENCE_SWITCH.md) protects a narrower comparison.

## 2 January 2027 · Can motion make a hidden difference visible?

With [one reaction rate on a ring](followups/moving-numbers/RING_WALK.md), opposite directions lead at [every deadline](followups/moving-numbers/RING_ORDER.md) for independent uniform starts. [Starting together](followups/moving-numbers/RING_START.md) reverses the early result.

## 2 January 2027 · What can a scale learn from a moving packet?

[Two fifth derivatives](followups/moving-numbers/RING_PACKET.md) separate the hidden counts away from two cancellations. [One common heavy](followups/moving-numbers/RING_PREPARE.md) after doubling permits common arithmetic. A [sixth-order calculation](followups/moving-numbers/RING_SIX.md) resolves the cancellations without doubling.

## 2 January 2027 · One clock setting or a self-calibrating preparation?

A [finite clock setting](followups/moving-numbers/RING_FIXED.md) works with random sampling, with [substantial costs](followups/moving-numbers/RING_STOP.md). A [different preparation](followups/moving-numbers/RING_BIAS_SCALE.md) uses time-dependent data to infer both motion and counts.

## 2 January 2027 · Can changing the launch reduce the number of trials?

A [mirrored launch](followups/moving-numbers/RING_GAIN.md) gives a certified sample saving in one binary test without measuring either direction. A different [symmetric placement](followups/moving-numbers/RING_PLACE.md) can nearly erase the effect.

## 2 January 2027 · What if the starting sites are a little off?

With [independent one-site errors](followups/moving-numbers/RING_JITTER.md), a selected mirrored placement still certifies a sample saving at the five error levels tested.

## 2 January 2027 · Can an error imitate a particle?

The [unchanged weight](followups/moving-numbers/RING_CUBIC.md) calibrates a fixed error rate. A [changing launch](followups/moving-numbers/RING_MIXTURE.md) can exactly imitate the other light type. Slowing the observation clock moves the [first ambiguity](followups/moving-numbers/RING_THRESHOLD.md) from about 48% to 61% in this experiment.

## 2 January 2027 · Can the particles use the answer themselves?

A [parity bit](followups/moving-numbers/RING_XOR.md) weighs one either way. It can [steer a later reaction](followups/moving-numbers/RING_TRIGGER.md) without being measured first. [Six copies](followups/moving-numbers/RING_SIX_COPIES.md) suffice in a high-rate example. [Unit rates](followups/moving-numbers/RING_UNIT.md) can trade a high reaction rate for space and time, even [with six copies](followups/moving-numbers/RING_COMPRESS.md).

## 2 January 2027 · Can every type start with the same motion law?

Fair persistent motion still carries information if a matching product retains a heading. BB and BC have the same weight law. IBB and IBC differ at [order five](followups/moving-numbers/RING_MEMORY.md). Using [two copies and a light](followups/moving-numbers/RING_LIGHT_ONLY.md), joint comparisons recover the arithmetic up to one common renaming. With [two identical heavy references](followups/moving-numbers/RING_TRIPLE_STOCK.md), three copies recover the labelled counts. These are distribution results. A [specific finite test](followups/moving-numbers/RING_FINITE_MEMORY.md) needs billions of samples.

## 2 January 2027 · Can launch randomness protect a measurement?

A [random launch](followups/moving-numbers/RING_BLEND.md) tolerates unknown and varying placement errors under a specified independent one-step model. At clock rate one the sufficient count drops below the uniform-start lower bound. [Arbitrary independent displacement](followups/moving-numbers/RING_FOURIER.md) can erase any launch advantage.

## 2 January 2027 · What does a parity result cost to use?

A [delayed second input](followups/moving-numbers/RING_DELAYED.md) can still influence a later reaction. [Relative steering](followups/moving-numbers/RING_STEERING.md) replaces a fixed direction assignment but still requires an explicit rule. A [direct count](followups/moving-numbers/RING_COUNTS.md) improves a 128-site one-light guarantee to 38 copies.

## 2 January 2027 · How far can three copies go without any added particles?

The [three-copy construction](followups/moving-numbers/RING_NO_STOCK.md) needs no reference stock for recovery up to exchange. For one unknown light on [32 sites](followups/moving-numbers/RING_SMALL_LIGHT.md) a weight of one favors I at time eight and A at time 32. The comparison survives finite contact rates. Keeping a matching heading is essential to this example.

## 2 January 2027 · Does the clock effect require fast reactions?

The [32-site comparison](followups/moving-numbers/RING_WAITS.md) still reverses at equal hop and contact rates. The sign survives a common observation-time error of one unit. The effect is smaller, and the fast-contact trial guarantee does not carry over.

## 2 January 2027 · What can a hidden clock imitate?

[Different clocks](followups/moving-numbers/RING_CLOCK_LAWS.md) can make two inputs indistinguishable in an earlier binary experiment. [All three weights](followups/moving-numbers/RING_HISTOGRAM_CLOCK.md) help, unless the [observer can choose when to stop](followups/moving-numbers/RING_STOPPING.md). A [later test on 48 sites](followups/moving-numbers/RING_INDEPENDENT_CLOCK.md) tolerates even path-dependent error of one unit.

## 2 January 2027 · Can the motion tell us whether regrouping is safe?

Eight tables give [the same visible histories](followups/moving-numbers/RING_HIDDEN_ORDER.md) under hidden fair contact order. Only two are associative. A [controlled product](followups/moving-numbers/RING_ORDER_PROBE.md) exposes the difference.

## 2 January 2027 · How much can a whole weight history tell us?

For three widely separated identical lights with independent fair headings, the [largest limiting difference](followups/moving-numbers/RING_TRIANGLE.md) in the tested separation regime is one eighth, even for a reader of the full weight history. A [one-bit test](followups/moving-numbers/RING_CORRELATION_TEST.md) also works for a range of unknown direction correlations.

## 2 January 2027 · Can the shadow tell us the rule?

With known particles and unknown contact rules, [five randomly placed lights](followups/moving-numbers/RING_FIVE_RULES.md) in one composition distinguish every deterministic two-light table up to fair order. [Three at chosen sites](followups/moving-numbers/RING_PLACED_RULES.md) suffice with several preparations, even with stochastic outputs and unknown positive retention. These results use exact probability laws.

## 2 January 2027 · What does it cost to learn a contact rule?

Two chosen triples on six sites separate twelve rules at [one exact deadline](followups/moving-numbers/RING_FINITE_RULES.md). When recording a single bit per launch and keeping matching headings, [a different schedule](followups/moving-numbers/RING_RULE_PRICE.md) uses 44,000 launches for at most 1% error where the smaller design needs over six million.

## 2 January 2027 · Can different products cast exactly the same shadow forever?

[Five light types](followups/moving-numbers/RING_HIDDEN_FAMILY.md) suffice for distinct commutative associative stochastic tables with the same identity and identical weight histories at every packet size. Four types cannot do that under these controls. Conversely, [two unit spectators](followups/moving-numbers/RING_UNIT_RETURN.md) can reveal the table when its unit-return matrix is invertible.

## 2 January 2027 · What if every real arithmetic view misses the same difference?

A [change of coordinates](followups/moving-numbers/RING_SPLIT_PARAMETERS.md) isolates two hidden directions. [All three real arithmetic readings](followups/moving-numbers/RING_SCALAR_VIEWS.md) lose them. [Comparing unnamed outputs](followups/moving-numbers/RING_EQUALITY.md) distinguishes a pair of tables even when the entire weight history cannot.

## 2 January 2027 · Can changing one step reveal a hidden rule?

A [controlled replacement](followups/moving-numbers/RING_REPLACEMENT.md) before choosing a heading turns a hidden split into a weight difference. [Four lights per launch](followups/moving-numbers/RING_UNIFORM_PROBE.md) and two settings identify any finite unordered single-light table given exact weight probabilities, chosen inputs, common positive retention and known rates. Always giving replacements fresh directions loses this effect.

## 2 January 2027 · How expensive is the new observation?

For one [four-particle test](followups/moving-numbers/RING_DONATION_COST.md) of the five-type family even the full weight history needs at least 388,341 launches for both errors below 1%. A [comparison of saved outputs](followups/moving-numbers/RING_EQUALITY.md) changes the resource being measured.

## 2 January 2027 · Does a visible match survive an infrared measurement?

Three visible positions predicted [two infrared positions](followups/spectra/OPTICAL_INFRARED.md) on each of two stars. A [constructed rival](followups/spectra/OPTICAL_CLOSURE.md) fits the first view and fails the second. The successful prediction comes from established spectroscopy. The example shows how to design a test that can distinguish proposed explanations.

## 2 January 2027 · Can a hidden rule survive when every outcome is possible?

For [ten named types](followups/moving-numbers/RING_POSITIVE.md), every nonunit pair gives positive probability to every result, yet two genuinely different algebras can have identical weight histories. With the same controls, the [five-name](followups/moving-numbers/RING_POSITIVE_FIVE.md) and [six-name](followups/moving-numbers/RING_POSITIVE_SIX.md) proofs rule out that behavior.

## 2 January 2027 · How much is a known reference worth?

A [known output and two references](followups/moving-numbers/RING_NAMED_PROBE.md) let a weight test separate the two five-type rules in exactly 2,386 launches under a specified protocol. [Uniform replacement](followups/moving-numbers/RING_ALL_PREPARATIONS.md) has much higher necessary counts. These controls cost different resources.

## 2 January 2027 · Do all the measurements use the same explanation?

When each spectral test can choose a different calibration, a combined test matters. [One map for six features](followups/spectra/OPTICAL_JOINT.md) still admits the two comparison exponents. [Overlapping transitions](followups/spectra/OPTICAL_RECTANGLE.md) reveal a different failure if a shared reading gets adjusted twice.

## 2 January 2027 · Can we calculate with exactly what a weight sees?

In the ten-name family, [eight placements](followups/moving-numbers/RING_EIGHT_READINGS.md) plus ordinary count retain precisely the information available to [one fixed arithmetic](followups/moving-numbers/RING_FIXED_VIEW.md) shared across the different tables. Only count stays nonnegative on every name among real linear unital multiplicative readings.

## 2 January 2027 · Is there a finite way to check every observation?

For the specified finite associative tables, [two finite checks](followups/moving-numbers/RING_TABLE_EQUIVALENCE.md) decide equality of weight histories at all sizes. A [family with growing thresholds](followups/moving-numbers/RING_LATE_MOMENTS.md) shows why no fixed launch size works for every table. Separately, [a return to the identity](followups/moving-numbers/RING_UNIQUE_COUNT.md) characterizes when count is the only nonnegative real arithmetic reading.

## 2 January 2027 · Does an approximate count have to be close to one?

A [return probability bound](followups/moving-numbers/RING_COUNT_STABILITY.md) makes the exact uniqueness result stable in two main examples. When return events are rare, a value can be wrong by one while its multiplication error is only one in a million.

## 2 January · How small could the hidden rule be?

I wanted to know which numbers in a model are forced and which come from our choices. The earlier bound allowed seven through ten names. The AI-assisted search found a nine-name example and then an [eight-name example](followups/moving-numbers/RING_POSITIVE_EIGHT.md). A [separate argument](followups/moving-numbers/RING_POSITIVE_SEVEN.md) excludes seven under the same strict positivity and exact observation assumptions. This gives a minimum for this model. The lower bound is a written proof, checked internally.

A tuned parameter of 1,000 turned out to be [replaceable](followups/moving-numbers/RING_POSITIVE_RANGE.md). Reversing a sign in one multiplication rule kept every required probability positive but allowed a four-particle test to distinguish the two tables. In the original example the [arithmetic recovered from weight](followups/moving-numbers/RING_SIX_READINGS.md) contains a complex component. It was supplied in the construction. The question was whether the scale could detect it.

## 2 January · Can waiting longer erase an answer?

The question moved from whether a distinction exists to what a scale would actually need to record. The AI-assisted calculation found a [deadline near 3.331545](followups/moving-numbers/RING_BLIND_DEADLINE.md) when two rules give exactly the same chance of one survivor on a five-site ring. Before and after that deadline, a single bit can favor opposite answers. [Changing the ring size](followups/moving-numbers/RING_DEADLINE_DESIGN.md) also reversed which placement had the better tested bound.

The [launch-cost lower bound](followups/moving-numbers/RING_DIRECTION_WORD.md) gives the observer extra information. Even then the minimum packet can require many repetitions. A [timing design](followups/moving-numbers/RING_TURN_WINDOWS.md) with 140,000 sites trades space and long waits for fewer launches. The costs are bounds, not observed trial counts.

## 2 January · Which names count, and how much?

The original question asked for one fixed way to read ordinary arithmetic from a richer object. The AI-assisted review separated two parts. [Which names count at all?](followups/moving-numbers/RING_SUPPORT_TEST.md) Exactly four particles per launch in the worst case settle that question from exact laws. [How much do they count?](followups/moving-numbers/RING_FIVE_NEEDED.md) Five are sometimes needed and always suffice for the nonnegative real readings in this model. This includes recovering every alternative when ordinary count is not unique.

An attempted improvement to four left a gap when two donor directions were missing. A constructed example used exactly that gap. The readings can differ by [an arbitrarily large ratio](followups/moving-numbers/RING_COUNT_TUNING.md) even though their absolute difference shrinks to zero. The underlying group argument has close precedents in the theory of positively based algebras.

## 2 January · What must a picture keep to predict the next frame?

An online proposal about waves from head-on collisions prompted a [square-lattice control](followups/moving-numbers/RING_LATTICE_STATE.md). The density and its recent change could agree everywhere while the next fluctuations differed. At a turn probability of one half, density and local momentum suffice. On [three axes](followups/moving-numbers/RING_LATTICE_AXES.md) the answer depends on the rule for extra arrivals.

A separate test used the complex component of the eight-name arithmetic. [Two contacts](followups/moving-numbers/RING_INPUT_CLOCK.md) carry a memory of input correlations. A random choice of one or three contacts erases that difference at the same mean count. We checked the [cost of a single late weight bit](followups/moving-numbers/RING_INPUT_DEADLINE.md). These are constructed classical models. We have no evidence here for a microscopic theory of light.

## 2 January · Can we actually extract the arithmetic?

The five-particle bound originally compared possible tables. The next step was to [recover the readings directly](followups/moving-numbers/RING_COUNT_DECODER.md) from the measured coefficients. The ten-name example used three five-particle settings with randomized inputs after the smaller tests. A [separate check](followups/moving-numbers/RING_COUNT_BLIND.md) enumerated the shortest weight histories and recovered the fractional values. The final eigenvector calculation is numerical and the input coefficients were exact. The next question is how to handle noisy estimates.

## The question I came back to

Could ordinary arithmetic be one consistent view of something richer? I’d like to find out how many relationships one simple model can reveal, and how much of each calculation we’ve already done when we build the model or choose how to look at it.
