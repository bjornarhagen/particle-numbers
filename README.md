<p align="center">
  <img src="images/particle-numbers.png" width="112" height="112" alt="">
</p>

<h1 align="center">Particle Numbers</h1>

I’m not a mathematician. My background is in programming, and this notebook grew out of two things I came across online.

The first was a metaphor [Héctor Pasten](https://x.com/hpasten/status/2133414590184599844) used while discussing [Levent Alpöge’s work in number theory](https://www.quantamagazine.org/the-ai-avalanche-continues-to-sweep-over-math-20261211/). He wondered whether seemingly unrelated facts about whole numbers might be shadows cast by the same deeper mathematical structure.

**If a number is a shadow, what could be casting it?**

We usually picture whole numbers as points on a line. I wanted to give those points room to move in more dimensions. Could working directly with the objects casting the shadows reveal relationships that are hard to see on the line? **Particle number** is my working name for one of those objects.

The second was watching xQc try his hand at game development. Seeing how far he got made me want to try something outside my own field, too. I’d been wondering how good AI had become at research. This seemed like a good way to find out for myself.

**How far could I get doing math research with AI? How much math would I need to learn to tell a good answer from a convincing mistake?**

I’ve used AI extensively to develop questions, write code, work through arguments, design checks and draft these notes. Mistakes can survive all of those steps. This is a personal project in progress, with no peer review or independent validation. I make no claim of new physics or mathematical priority.

[Where the project stands](#where-the-project-stands) · [Research timeline](TIMELINE.md) · [Experiment index](EXPERIMENTS.md) · [Guided examples](EXAMPLES.md) · [Reproduction guide](REPRODUCIBILITY.md) · [Sources and omissions](ATTRIBUTION.md)

[Current example · Three particles and a clock](#where-the-project-stands) · [Run the calculation](#run-on-macos-or-linux)

## What gets lost in a shadow?

Take two points, **A = (2, 1)** and **B = (2, 3)**. Read only their horizontal position. Both give you **2**. In this example, that reading is the **projection**, or shadow.

![Two points project to 2 on the horizontal axis. A clockwise quarter turn moves them to (1, −2) and (3, −2), so their shadows become 1 and 3.](images/shadow.svg)

For **addition**, the shadow is enough. Add the points and you get (4, 4), whose shadow is 4. Add their shadows and you get the same answer, 2 + 2 = 4. This works for any two points because each coordinate adds separately.

For **rotation**, the missing coordinate matters. Turn both points 90° clockwise around the origin. A now reads 1 and B reads 3. If all you saved was the number 2, how could you tell which answer to expect?

That's a question I keep coming back to. **When can I replace a whole object with one number and still predict what happens next?**

## How much math can one shape hold?

Draw a rectangle on graph paper, two squares wide and three high. Follow the bottom edge and then the right edge. You travel **2 + 3 = 5** units. Turn the page a quarter turn and repeat. Now it’s **3 + 2 = 5**. Count the squares inside the very same rectangle and you get **2 × 3 = 6**.

**Could ordinary arithmetic be what we see from one consistent perspective on richer objects?** What excites me most is the possibility that the same model could reveal relationships I never thought to build into it.

But **where did the calculation happen?** I still had to draw the rectangle and count the squares. In a simulation, how much work goes into preparing the inputs, [combining them](experiments/58-multiplication/) or [reading the answer](OBSERVER_AUDIT.md)? If I have to teach the observer how to multiply before it can see a product, what has the model explained?

I’d like to see how far one simple set of rules can go. Could the way a pattern splits into loops tell us about [factors and primes](READING_NUMBERS.md)? Could repeating a transformation or undoing it help us see powers and roots? Even if the usual calculation is faster, a picture that helps explain *why* two ideas are connected would be worth finding.

## How I got from numbers to waves

I wondered whether whole numbers could arise from the stable ways an object vibrates. That led me to waves, where a whole number can describe a pattern.

Imagine a ring of little arrows. Freeze the motion and walk once around the ring, following the direction of each arrow. The number of full turns the direction makes, counting opposite turns with opposite signs, is its **winding**. It works as long as the direction stays defined all the way around.

In [experiment 93](experiments/93-shadows/), the arrows could also tilt out of the plane. I looked at the same simulated ring from three angles. At one instant I counted **5, 4 and 3 turns**. Only the view changed.

![At left, 100 sampled arrow tips in three dimensions. At right, the accumulated turns along one lap end at 5 in the original plane, 4 at +60° and 3 at −60°.](images/three-views.svg)

The dots trace 100 arrow tips sampled from [run 152 at time 448](experiments/93-shadows/README.md#one-trajectory-three-views). The gold line shows one arrow. Each curve adds up the changes in direction seen from one angle, in units of full turns. A downward stretch means the projected direction briefly turns back.

The choice of what to measure is part of the experiment. Here the **observer** just chooses a view. In [other experiments](OBSERVER_AUDIT.md), the observer is a second system that interacts with the wave and can retain a trace of an earlier encounter.

There's also a difference between walking around the ring and standing still while time passes. Some models track [**charge**](experiments/06-rotation/), a measure of internal rotation over time that can vary continuously.

## Where the project stands

**2 January 2027 · Ongoing experiments**

I now have a small example where **the same reading points to different inputs depending on when I take it**.

In one constructed table, a packet holds four kinds of particles. I and A weigh one each. B and C weigh two each. Adding packets adds their weights. The [multiplication table](followups/moving-numbers/THREE_READINGS.md) also makes the weights multiply. That gives one ordinary view of a richer object for nonnegative integer arithmetic. What else survives inside it?

Take three copies of a single unknown light particle, either I or A. Start them at sites 0, 4 and 16 on a 32-site ring. Each picks its own direction by a fair coin toss and keeps moving. When two meet, II and AA both produce I. In the II case the survivor keeps one parent's direction. In the AA case it picks a fresh direction. A third particle can turn that hidden difference into another collision.

| When I check | Chance of one particle left from III | From AAA |
| ---: | ---: | ---: |
| 8 time units | **11.36%** | 9.94% |
| 32 time units | 49.68% | **54.39%** |
| Eventually | 100% | 100% |

These are calculated probabilities with immediate contact. The [32-site check](followups/moving-numbers/RING_SMALL_LIGHT.md) also bounds the change with fast, finite reactions. At time 32, 2,600 independent launches suffice to classify the unknown light with each error below 1%. That costs **7,800 input copies**. A single launch can easily give the wrong impression.

**Which assumptions do the work?**

| Model | What the scale can tell us |
| --- | --- |
| [One well-mixed vessel](followups/moving-numbers/UNFORCED_WEIGHT.md) | Equal contact rates hide the split between the two heavy types. |
| [Independent fair headings](followups/moving-numbers/RING_NO_STOCK.md) | With independent uniform start sites, keeping a matching particle’s direction makes three copies per preparation enough to recover all four counts up to swapping B and C, given exact time distributions and known rates. [Fresh directions](followups/moving-numbers/RING_HEADINGS.md) erase that information. |
| [Directed heavy particles](followups/moving-numbers/RING_TRIGGER.md) | A group of lights can compute whether the number of A particles is odd and use that answer in the next reaction. [Six launches](followups/moving-numbers/RING_SIX_COPIES.md) suffice at 1% errors with fast contacts, two identical heavies per launch and one shared random toggle. Five fail under those access rules. |

These models supply the multiplication and motion rules. I still want to know how much arithmetic can emerge with less put in by hand, and whether any other view saves work once I count preparation, time and measurement. The [joint measurement](followups/moving-numbers/RING_POOLED.md) gives a useful warning. Combining many comparisons into one setup can cost exponentially many copies.

### Earlier questions and experiments

<details>
<summary>Hidden counts, motion and arithmetic</summary>

**Can identical contact rates reveal different numbers?** In an experimental [ring model](followups/moving-numbers/RING_WALK.md), assigning opposite directions to two heavy types leaves a measurable trace in ordinary weight. One [preparation](followups/moving-numbers/RING_BIAS_SCALE.md) uses four copies, two I particles and a heavy reference. Exact time distributions recover the rates, the magnitude of a nonzero bias and the hidden counts relative to that reference. An alternative uses [one fixed clock](followups/moving-numbers/RING_FIXED.md) with random subsampling. [Sampling costs](followups/moving-numbers/RING_STOP.md) can still be prohibitive.

**Could one average be enough?** The [mean weight](followups/moving-numbers/MEAN_WEIGHT.md) of repeated preparations retains the distinction in the well-mixed model with unequal heavy-pair rates and an added B and C. With [one random exposure](followups/moving-numbers/ONE_EXPOSURE.md) an exact expectation can separate all finite packets up to an exchange. The [precision test](followups/moving-numbers/EXPOSURE_RESOLUTION.md) puts a high price on using it. A [targeted change of preparation](followups/moving-numbers/CHANGE_STOCK.md) helps one difficult pair.

**Can a single ordinary weight reveal hidden counts?** In a constructed [one-vessel model](followups/moving-numbers/UNFORCED_WEIGHT.md) every pair can meet. With distinct rates for matching and mixed heavy pairs, the [joint waiting law](followups/moving-numbers/SECOND_DROP.md) of two decreases recovers the four counts up to exchanging two labels after adding [one balanced pair](followups/moving-numbers/WELL_MIXED_VIEW.md). Equal rates erase that distinction in this well-mixed model. The experiment requires calibrated repetition. A [finite test](followups/moving-numbers/FINITELY_TIMED.md) answers a narrower question. The [joint arithmetic](followups/moving-numbers/RELATIVE_ARITHMETIC.md) explains why relative labels matter.

**Can the ordinary reading reveal what it hides?** In a constructed four-species model, [one positive weight](followups/moving-numbers/ONE_VIEW.md) supports addition and multiplication. Tracking changes in that same weight across four prepared chambers, each with two copies of its transformed input, recovers all four hidden counts. [Why four?](followups/moving-numbers/ONE_VIEW_BOUNDS.md) The answer depends on what the sensor can see. The [word experiment](followups/moving-numbers/HISTORY_READBACK.md) uses fewer samples. The [comparison with direct counting](followups/moving-numbers/OBSERVER_SCOPE.md) sets out the costs and limits.

**Can one ordinary answer hide an entire calculation?** In a [four-species example](followups/moving-numbers/WEIGHT_COST.md), the two letters A and B both read as six. Multiplying A by B or B by A gives 36 in the ordinary view and different final packets. The packet remembers every letter of an arbitrarily long word. [All three arithmetic readings](followups/moving-numbers/THREE_READINGS.md) forget the order. The [least final population](followups/moving-numbers/EXACT_COST.md) under the single-species assumptions is already 310,970,271 particles for twelve letters. [Changing the inputs](followups/moving-numbers/COMPOSITE_INPUTS.md) changes that price. The familiar mechanism is positional encoding in a triangular matrix. This is a constructed example without a claimed speedup.

We also [searched small tables before fitting any weights](followups/moving-numbers/BLIND_TABLES.md) and checked [what a moving detector can miss](followups/moving-numbers/ONE_SHOT_MOTION.md). The [experimental checklist](followups/moving-numbers/RESEARCH_CHECKS.md) explains why passing every visible arithmetic test can still leave a damaged packet rule.

**Can a second arithmetic view pass every local test and still be wrong?** A [twelve-coordinate example](followups/moving-numbers/NEAR_READERS.md) passes to within one millionth, yet a [bounded program](followups/moving-numbers/CHAIN_TEST.md) exposes the difference. Keeping one reader fixed across [two internal rules](followups/moving-numbers/COMMON_READER.md) can isolate the ordinary view. A [blind test](followups/moving-numbers/HIDDEN_PLANE.md) recovers that direction without labeling it. These are experimental results for constructed laws.

**When does a hidden input disappear?** In one [two-step model](followups/moving-numbers/BINOMIAL_RANGE.md), a single reading fails first. [Four complex bin averages](followups/moving-numbers/BIN_READER.md) still recover the input. The [number of samples required](followups/moving-numbers/CLOUD_SAMPLES.md) can rise steeply before even the full distribution loses the distinction. These are experimental results for specified preparations.

**Can zero send seven onward?** In the experimental moving model, one reading of 0 × 7 gives zero. A [separate calibrated contact](followups/moving-numbers/TILT_DRIVER.md) can pass seven to a later operation. [Why the shape matters](followups/moving-numbers/SHEAR_READERS.md) and [what a 51/49 split changes](followups/moving-numbers/LOBE_IMBALANCE.md) explain which part depends on preparation.

</details>

<details>
<summary>How much of the calculation comes from the rules?</summary>

**How much arithmetic did we put in?** If we [leave both motions unspecified](followups/moving-numbers/MOTION_LAWS.md), exchanging the inputs and regrouping a repeated input allow just two forms of arithmetic under strong assumptions. The [starting shape test](followups/moving-numbers/BLANK_TEST.md) shows why it matters which shapes we try.

**What does one extra sensor buy?** For eight inputs in a [string model](followups/moving-numbers/EDGE_PAIR.md), keeping [all nine signals](followups/moving-numbers/FULL_FRONT.md) at the first wavefront lets one fixed setting handle measurement errors. [Finite averages](followups/moving-numbers/FRONT_STRIP.md) expose the cost in timing and precision.

**What can a zero keep?** In an experimental [moving cloud](followups/moving-numbers/PACKET_SHEAR.md), 0 × 7 has average height zero and [tilt seven](followups/moving-numbers/PACKET_VIEWS.md). The cloud itself can [drive the next calculation](followups/moving-numbers/PACKET_CHAIN.md). The connection rules supply the operations. The model has no demonstrated physical implementation.

**What else is in a wave that reads zero?** Two [balanced pulses](followups/moving-numbers/MOMENTS.md) can multiply their first moments. In the same model, [five readings of one outgoing wave](followups/moving-numbers/TRIPLES.md) recover three coefficients of a polynomial product. The [precision requirement](followups/moving-numbers/SIXTH.md) grows rapidly.

**Can a moving zero affect the next wave?** Two [balanced inputs](followups/moving-numbers/BALANCED.md) leave a small signal in a string model. In a [different wave equation](followups/moving-numbers/CURRENTS.md), retracing a path undoes its effect exactly. A [square loop](followups/moving-numbers/LOOPS.md) can turn the next wave even though it ends where it started.

**What if multiplication has to work whichever pair meets first?** In a [model of two passing waves](followups/moving-numbers/OVERLAP.md), the same three inputs can leave the entire answer on opposite sides of a line. Both patterns have total area 6. The [grouping test](followups/moving-numbers/GROUPING.md) explains why that total survives, and what changes if the next interaction uses a different scale.

**Can the answer move straight into the next calculation?** The [three-against-five encounter](followups/moving-numbers/METER.md) gives 8 and 15. The original readout requires a running record. [Extra masses](followups/moving-numbers/PROBES.md) keep one, and [additional links](followups/moving-numbers/REUSE.md) let results interact more than once. The precision cost grows quickly.

**What would a physical detector see?** [Refining the clock](followups/moving-numbers/MECHANICS.md) can spoil the discrete arithmetic. A different [continuous wave model](followups/moving-numbers/TRAVELLING.md) gives a controlled approximation under explicit assumptions. These are theoretical models.

**Why does the golden ratio turn up?** In a [rotating signal](followups/moving-numbers/RATIO.md) it sets an [amplitude limit](followups/moving-numbers/SHEAR.md) for one operation. [Changing the relative units](followups/moving-numbers/UNITS.md) changes that limit.

**What if we stop driving the chain?** [Two launched pulses](followups/moving-numbers/COLLISION.md) can give a sum or a product at the very same point and tick. A [second description](followups/moving-numbers/TRAINS.md) predicts the motion from freely moving coordinates.

**Can a passive site multiply?** A [driven network](followups/moving-numbers/PRODUCT.md) shows the product of two bits three ticks after each submission. A [control](followups/moving-numbers/ROUTING.md) shows how readily the wiring can supply a whole answer table.

**Can a moving system add again without stopping?** In a [small driven network](followups/moving-numbers/STREAM.md), one position gives a fresh sum every tick. Other positions distinguish silence from zero. A resting site connected to the outputs feels nothing. In the [earlier multiplier](followups/moving-numbers/REPEAT.md), a second launch can stay hidden for many ticks.

**How does an observer know when to read?** Four [initially resting sites](followups/moving-numbers/ARRIVAL.md) distinguish a genuine zero from silence on the original input range. On a grid, a [shifted copy](followups/moving-numbers/PHASE.md) lets four color readings recover the launch phase. Both experiments use a prepared reference.

</details>

<details>
<summary>Zero, memory and the choice of observer</summary>

**What can two sensors recover?** [Paired sensors](followups/moving-numbers/TWINS.md) recover both inputs without a fitted table. A [moving dot on a grid](followups/moving-numbers/CIRCLES.md) shows how a perfect forecast can still leave the ordinary sum unknown.

**Where does the input go when we multiply by zero?** Three [positions inside the first multiplication](followups/moving-numbers/OBSERVERS.md) reveal which pair entered first in 15,625 test launches. Watching every later layer cannot settle that question. Swapping the factors leaves those layers unchanged.

**Can one result drive the next?** In [Moving numbers](followups/moving-numbers/), three versions of one travel through (1 × 3 + 2) × 2. Add the two final cells and each gives ten. Subtract them and the answers differ. The first design also sent a distant site past 10¹³³ units. Try the bounded version and see what changing the force limit breaks.

**What can I predict from one number?** Imagine a wave on a ring. Its arrows all start with length one. Count their net turns as you walk around. If the count starts at 2 and reaches 5 after one eighth of a revival under the free ring equation, it must be **−1 at three eighths**. At exactly a quarter an arrow somewhere must have length zero, so the count is undefined. At 1/16, 3/16, 5/16 and 7/16 of a revival, we can [choose all four turn counts in advance](followups/wave-clock/). Even a wave that starts at zero turns can carry any four integers. How much of the starting wave do we need to keep to predict them?

**Can I choose the calculation after the experiment?** I wanted to see whether the same recording could give me a sum or a product. In a [model with one moving lane](followups/six-views/), it can. I put marks worth +1 or −1 on two sets of strips. One set travels past the other. I label four points on each branch before anything moves. If I record every qualifying meeting with both labels and its sign, I can read either input, their sum, both differences and their product from one lap.

**What did we build into it?** Each stationary point has two faces. The direction of approach picks a sign, so the device already knows how to multiply two signs. The [Lean proof](followups/six-views/MATH.md#why-the-six-views-work) assumes every qualifying meeting counts. Give the inputs +1 and −1 the same center. Their only product hit comes at time 15¾. A detector that checks only at whole ticks reports zero instead of −1.

**How much can zero hide?** In one ring model, three waves can start with zero turns, the same brightness at every point and the same power at every signed frequency. After π/2 units of model time, one can wind backwards once, one can still have zero net turns and one can wind forwards once. Each wave has a definite future. Those measurements leave out information needed to predict it. [See what the Lean proof covers](followups/shared/).

**Can a wave carry an answer into the next calculation?** In one simulation, three arrows represent each bit. A [four-bit adder](followups/triangles/README.md#reuse-and-arithmetic) passed all **512 combinations** of two inputs and a carry when the inputs held still. In a [separate test of a single gate](followups/triangles/README.md#what-time-does-the-answer-describe), one input rotated. Both inputs still read 1 in every snapshot. The gate mixed readings from different moments and returned **1 instead of 0** on all 74 readings after startup.

**How could an observer find a useful view without being shown the answers?** [One simpler design](followups/six-views/MATH.md#a-seventh-question) matched all six readings. An extra test at a label outside the recording exposed the difference. How would I know which test to try next, or when I’d seen enough to read an answer?

</details>

[Follow the experiments](FOLLOWUPS.md) · [See how the questions changed](TIMELINE.md)

## Try it on paper

Start with an arrow pointing up. As you walk around a ring, let the arrows turn clockwise at a steady rate. One ring makes 19 full turns and another makes 49. Can you tell them apart by looking halfway around, a third of the way around and a fifth of the way around?

![Clockwise from up, both rings read 180°, 120° and 288° at the first three positions. At a quarter lap the 19-turn ring points left at 270° and the 49-turn ring points right at 90°.](images/sampling.svg)

The difference is 30 turns. At those positions it adds 15, 10 and 6 complete turns. All three readings agree, even though 19 is prime and 49 is composite. **Move one sensor to a quarter lap** and the readings become 270° and 90°. That separates this pair. [Experiment 291](experiments/291-eyes/) asks what happens when you allow more counts and small errors.

## Watch a loop recover

Download and unpack the repository. Open [the offline replay](experiments/03-twist/index.html) locally with `traces.js` beside it. Choose loop 19, switch between **Allow free tilt** and **Resist tilt**, and drag the time slider. Both trials start with the same small nudge.

![After a 20% stretch or squeeze, loop 19 returns to a length near 20.61. With the same small nudge, resisting tilt keeps it near 20.61 while free tilt brings it to the stopping length of 2 at model time 178.71.](images/loop-recovery.svg)

[Experiment 03](experiments/03-twist/) uses 432 loop lengths measured in [02](experiments/02-box/). It gives each loop a new internal wave. On the finest mesh at tension 0.04, 79 settled. All 79 recovered after stretching. All 79 hit the stopping length when the wave could tilt freely. The simulation stops there. It cannot tell us whether a real loop disappears.

## Run on macOS or Linux

With Python 3.12, the quick check uses only the standard library.

```sh
python3 -B verify.py --quick
```

It checks saved loop counts, merger records and replay endpoints in 02 and 03. To generate the arrow example in a new directory under `build/`, run `python3 -B run.py 291`.

For the [three-light example](followups/moving-numbers/RING_SMALL_LIGHT.md), run these two checks from the repository root. They use the standard library.

```sh
python3 -B followups/moving-numbers/ring_small_light.py
python3 -B followups/moving-numbers/ring_small_tails.py
```

The first prints the time, the two probabilities and their difference. The second checks the finite reaction rate and both classification errors.

The [full instructions](REPRODUCIBILITY.md) cover NumPy, compiled simulations, longer checks and 18 optional Lean files. The [index](EXPERIMENTS.md) keeps all 677 study numbers. **669 studies are included in full, two in part and six as source notes only.** See [data omissions](ATTRIBUTION.md#data-omissions).

## Where the checks changed my mind

* [A distance calculation failed](experiments/95-chords/). Correcting it changed the count of robust differences from 52 to 53 out of 384 comparisons.
* [A deliberately wrong simulator](experiments/637-audit/) conserved energy and got the decisions right. A small change in the departing wave exposed the bug.
* [A memory with friction](experiments/648-loss/) can look reliable for several echoes. An argument for the stated model shows why the decision eventually stops depending on the input.

A simulation describes a chosen setup and time window. A numerical bound depends on its inputs and rounding assumptions. A written argument can cover more cases, but needs scrutiny. Lean checks only the statements formalized in each file. A second implementation here is still a check by the same project. The plans preserve local choices and exploratory observations. They provide no independent timestamp or preregistration.

## Follow a question

| Start here | Question |
| --- | --- |
| [Reading numbers from waves](READING_NUMBERS.md) | Can you tell whether a number is odd or prime just by looking at a wave? What does the instrument have to do first? |
| [How a flat ring ends up with one turn](HOW_TURNS_CHANGE.md) | Why can two sine waves together create a permanent turn in a continuous field when each on its own forces zero turns? |
| [Why did seven steps matter?](WHY_SEVEN.md) | Why did seven slots distinguish two rings, yet predict the right number of turns by accident? |
| [What can a number tell us about its source?](PRIME_SHADOWS.md) | When can one number identify every marked slot on a ring up to rotation, and what can it miss? |
| [What can a ring tell us about atoms?](ATOMIC_VIEWS.md) | Which angular states can a measurement distinguish? What does the atomic model have to supply? |
| [What does a detector learn?](MEASUREMENT.md) | When do classical waves give the same interference patterns as a quantum pair? Can a detector pass a record to another wave? |
| [When do two waves count as the same particle?](IDENTITY.md) | Which differences can another wave detect? Can waves remember, count and combine two signs? |
| [Can a wave learn to read another?](CALIBRATION.md) | What remains after an earlier encounter? When does even a perfect reader lose count? |
| [What does the observer actually compute?](OBSERVER_AUDIT.md) | Can a simple oscillator or even a broken equation give the same answers? Can a reflection replace a scheduled pulse? |
| [When does experience help?](ADAPTATION.md) | When does a reader need yesterday’s measurements to decide what to do today? |
| [What can replace memory?](FORGETTING.md) | Can one bit and a coin do better than one bit alone? What changes when we tune the comparison fairly? |
| [When is a number enough?](SHADOWS.md) | How many different answers can follow zero? [Study 677](experiments/677-reach/proof/) includes a Lean proof. |
| [What two measurements miss](FOLLOWUPS.md#one-observation-many-futures) | Can waves with identical brightness and mode powers still give different answers? [Lean proof](followups/shared/) |
| [When can one gate feed another?](FOLLOWUPS.md#when-can-one-gate-feed-another) | Can three arrows carry a bit through an adder? What happens if the receiver mixes readings from different times? |
| [Can I choose the calculation later?](followups/six-views/) | Which hits do I need to keep to read a sum or product from the same motion? |
| [What fits in a wave?](REPRESENTATIONS.md) | How much storage, computation and precision does a wave representation really take? |

[Failure criteria and outcomes](FALSIFICATION.md) · [Open questions](EXAMPLES.md#open-questions)

## Credit and reuse

Please cite **Particle Numbers (2026), *Particle Numbers*, public edition through study 677**, with the study number or follow-up title and the public commit you used. See [CITATION.cff](CITATION.cff).

This edition is source-available under [MIT + NO CLAUDE (MITNC-1.0)](LICENSE) for eligible original material, including notes and datasets. It excludes Anthropic and the other parties defined in Section 2. Keep the notices and exclusion with copies or substantial portions. [Attribution and scope](ATTRIBUTION.md) explains prior grants, third-party rights and the limits of the exclusion.
