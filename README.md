<p align="center">
  <a href="images/particle-numbers.png"><img src="images/mark.png" width="88" height="88" alt="Particle Numbers logo"></a>
</p>

<h1 align="center">Particle Numbers</h1>

**If a number is a shadow, what could be casting it?**

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="images/shadow-still.png">
  <img src="images/shadow.gif" width="784" alt="In parallel sunlight a ball and a can viewed end-on cast identical circles. As the can tips, its shadow becomes a rectangle. The ball’s shadow stays round.">
</picture>

Imagine you can see only the wall. Could you tell which circle came from a ball and which came from a can? The two objects have the same diameter. Picture the light rays as parallel, as they nearly are in sunshine. Turn the can sideways and its shadow becomes a rectangle. The ball’s shadow stays round. [Both views in one still](images/shadow-still.png)

What if two things that both look like **2** are different in a way we can’t see yet? I call those imagined objects **particle numbers**. I want to find one way of looking at them that gives ordinary arithmetic, then see what the other views reveal.

[Current experiments](#where-the-project-stands) · [Try it on paper](#try-it-on-paper) · [Run the checks](#run-on-macos-or-linux) · [Timeline](TIMELINE.md) · [All 677 studies](EXPERIMENTS.md)

*An experimental notebook by a programmer, built with AI. [How this started](#how-this-started)*

## What gets lost in a shadow?

Take two points, **A = (2, 1)** and **B = (2, 3)**. Keep only the horizontal coordinate. Both read **2**.

![Two points project to 2 on the horizontal axis. A clockwise quarter turn moves them to (1, −2) and (3, −2), so their shadows become 1 and 3.](images/shadow.svg)

For **addition**, that’s enough. The points add to (4, 4), whose shadow is 4. Adding the shadows gives the same answer, 2 + 2 = 4. This works for any two points.

For **rotation**, we need the part we threw away. Turn both points 90° clockwise around the origin. A now reads 1 and B reads 3. If all I saved was 2, how could I tell which answer to expect?

## How much math can one shape hold?

Draw a rectangle on graph paper, two squares wide and three high. Follow the bottom edge and then the right edge. You travel **2 + 3 = 5** units. Turn the page a quarter turn and repeat. Now it’s **3 + 2 = 5**. Count the squares inside the very same rectangle and you get **2 × 3 = 6**.

The rectangle contains several relationships. But I had to draw it and count. [Where did the calculation happen?](OBSERVER_AUDIT.md) I ask that about every apparent shortcut, including the cost of setting it up and reading the answer.

## How I got from numbers to waves

I wondered whether a moving pattern could carry an integer. Imagine a ring of little arrows. Freeze the motion and walk once around the ring, following the direction of each arrow. The number of full turns the direction makes, counting opposite turns with opposite signs, is its **winding**. It works as long as the direction stays defined all the way around.

In [experiment 93](experiments/93-shadows/), the arrows could also tilt out of the plane. I looked at the same simulated ring from three angles. At one instant I counted **5, 4 and 3 turns**. Only the view changed.

![At left, 100 sampled arrow tips in three dimensions. At right, the accumulated turns along one lap end at 5 in the original plane, 4 at +60° and 3 at −60°.](images/three-views.svg)

The dots trace 100 arrow tips from [a single instant](experiments/93-shadows/README.md#one-trajectory-three-views). Each curve adds up the turns seen from one angle. A downward stretch means the projected direction briefly turns back.

## Where the project stands

**2 January 2027 · Ongoing experiments**

### What if the two shadows never change?

Two rules can give **one particle every time** and still disagree about which kind it will be. Consider five kinds, each weighing one. Multiply Y₊ by Y₋ repeatedly. Here are the expected counts in 240 draws.

| Rule | E | X₊ | X₋ | Y₊ | Y₋ |
| --- | ---: | ---: | ---: | ---: | ---: |
| First | 34 | **42** | **42** | 61 | 61 |
| Second | 34 | **30** | **54** | 61 | 61 |

In [this model of moving particles](followups/moving-numbers/RING_HIDDEN_FAMILY.md), the entire weight history has identical probabilities under both rules, at every launch size. [All real linear readings that preserve multiplication and the unit](followups/moving-numbers/RING_SCALAR_VIEWS.md) miss the difference too. Yet [sorting equal outputs into piles](followups/moving-numbers/RING_EQUALITY.md) works even without naming them. [Why these numbers?](followups/moving-numbers/RING_SPLIT_PARAMETERS.md)

[Changing the interaction](followups/moving-numbers/RING_REPLACEMENT.md) can make the difference visible on the scale. [Four particles per launch](followups/moving-numbers/RING_UNIFORM_PROBE.md) can suffice, although [one test](followups/moving-numbers/RING_DONATION_COST.md) needs at least 388,341 launches for both errors below 1%. [Giving the experiment more control](followups/moving-numbers/RING_NAMED_PROBE.md) changes the cost.

### Which view gives ordinary numbers?

Now require every pair of nonunit inputs to have a chance of producing every kind. **Eight kinds are enough to hide a change in the rule.** Under the specified motion and observation rules [seven or fewer cannot](followups/moving-numbers/RING_POSITIVE_SEVEN.md). In the [eight-kind example](followups/moving-numbers/RING_POSITIVE_EIGHT.md), one probability changes by 1 in 2,000. Even watching every weight change cannot reveal which rule was used.

[Six settings](followups/moving-numbers/RING_SIX_READINGS.md) with exact probabilities recover everything the scale can learn about a mixture in this example. The same arithmetic works under both rules. One part behaves like a complex number. We built that part into the model and checked that the scale can see it.

**Counting works by design. Is it the only choice?** In a finite associative model like this, count is the only nonnegative real reading preserving addition, multiplication and the unit exactly when [every kind can produce the unit with some partner](followups/moving-numbers/RING_UNIQUE_COUNT.md). Even a tiny chance suffices. [Measurement errors change the answer](followups/moving-numbers/RING_COUNT_STABILITY.md).

**How much can a scale tell us without knowing the rule?** Allow zero probabilities again. With exact weight histories across controlled experiments, [four particles per launch](followups/moving-numbers/RING_SUPPORT_TEST.md) reveal which kinds each nonnegative reading counts. [Five](followups/moving-numbers/RING_FIVE_NEEDED.md) always determine their values. In one example four cannot tell whether X counts as 1/192 or 1/96. [The calculation](followups/moving-numbers/RING_COUNT_BLIND.md) uses three five-particle settings after the smaller tests. Each setting can take many launches.

[How to test two rules at every size](followups/moving-numbers/RING_TABLE_EQUIVALENCE.md) · [Why larger launches sometimes matter](followups/moving-numbers/RING_LATE_MOMENTS.md) · [A deadline that hides the difference](followups/moving-numbers/RING_DEADLINE_PLOT.md)

### When motion reveals the difference

I’ve been trying to build a system where the same scale works for a whole calculation. In one [constructed table](followups/moving-numbers/THREE_READINGS.md), I and A weigh one each. B and C weigh two each. Adding packets adds their weights. Multiplying packets multiplies their weights. What can this scale tell me about the particles inside a packet?

Take three copies of a single unknown light particle, either I or A. Start them at sites 0, 4 and 16 on a 32-site ring. Each picks its own direction by a fair coin toss and keeps moving. When two meet, II and AA both produce I. In the II case the survivor keeps one parent's direction. In the AA case it picks a fresh direction. A third particle can turn that hidden difference into another collision.

| When I check | Chance of one particle left from III | From AAA |
| ---: | ---: | ---: |
| 8 time units | **11.36%** | 9.94% |
| 32 time units | 49.68% | **54.39%** |
| Eventually | 100% | 100% |

**The timing matters.** Finding one particle left favors I early and A later. The table gives calculated probabilities for immediate reactions. The [32-site check](followups/moving-numbers/RING_SMALL_LIGHT.md) also covers fast finite reactions. At time 32, 2,600 independent launches suffice for both errors below 1%. That costs 7,800 input copies. The reversal [survives equal reaction and hop rates](followups/moving-numbers/RING_WAITS.md), with a smaller difference.

**Which assumptions do the work?**

| Model | What the scale can tell us |
| --- | --- |
| [One well-mixed vessel](followups/moving-numbers/UNFORCED_WEIGHT.md) | Equal contact rates hide the split between the two heavy types. |
| [Independent fair headings](followups/moving-numbers/RING_NO_STOCK.md) | With independent uniform start sites, keeping a matching particle’s direction makes three copies per preparation enough to recover all four counts up to swapping B and C, given exact time distributions and known rates. [Fresh directions](followups/moving-numbers/RING_HEADINGS.md) erase that information. |
| [Directed heavy particles](followups/moving-numbers/RING_TRIGGER.md) | A group of lights can compute whether the number of A particles is odd and use that answer in the next reaction. [Six launches](followups/moving-numbers/RING_SIX_COPIES.md) suffice at 1% errors with fast contacts, two identical heavies per launch and one shared random toggle. Five fail under those access rules. |

I supplied the table and the motion rules. How much could emerge without building in the arithmetic? And can a richer view actually save work? One [combined measurement](followups/moving-numbers/RING_POOLED.md) can cost exponentially many copies.

### A second view in starlight

In Hubble spectra of Vega and Sirius, three visible dips in each star’s light predicted [two infrared dips within 0.11%](followups/spectra/OPTICAL_INFRARED.md). The prediction comes from known energy differences. A constructed rival matches the visible series but fails in the infrared. [What still fits?](followups/spectra/OPTICAL_SPLITS.md) · [How a narrower search missed a line](followups/spectra/OPTICAL_FLANKS.md)

### Earlier questions and experiments

[Explore earlier results by question](QUESTIONS.md) · [Follow-up experiments](FOLLOWUPS.md) · [Guided examples](EXAMPLES.md)

## Try it on paper

Start with an arrow pointing up. As you walk around a ring, let the arrows turn clockwise at a steady rate. One ring makes 19 full turns and another makes 49. Can you tell them apart by looking halfway around, a third of the way around and a fifth of the way around?

![Clockwise from up, both rings read 180°, 120° and 288° at the first three positions. At a quarter lap the 19-turn ring points left at 270° and the 49-turn ring points right at 90°.](images/sampling.svg)

The difference is 30 turns. At those positions it adds 15, 10 and 6 complete turns. All three readings agree, even though 19 is prime and 49 is composite. **Move one sensor to a quarter lap** and the readings become 270° and 90°. That separates this pair. [Experiment 291](experiments/291-eyes/) asks what happens when you allow more counts and small errors.

## Watch a loop recover

<details>
<summary>Try the offline replay of a stretch, a squeeze and a small nudge</summary>

Download and unpack the repository. Open [the offline replay](experiments/03-twist/index.html) locally with `traces.js` beside it. Choose loop 19, switch between **Allow free tilt** and **Resist tilt**, and drag the time slider. Both trials start with the same small nudge.

![After a 20% stretch or squeeze, loop 19 returns to a length near 20.61. With the same small nudge, resisting tilt keeps it near 20.61 while free tilt brings it to the stopping length of 2 at model time 178.71.](images/loop-recovery.svg)

[Experiment 03](experiments/03-twist/) uses 432 loop lengths measured in [02](experiments/02-box/). It gives each loop a new internal wave. On the finest mesh at tension 0.04, 79 settled. All 79 recovered after stretching. All 79 hit the stopping length when the wave could tilt freely. The simulation stops there. It cannot tell us whether a real loop disappears.

</details>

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

- [What can a ring tell us about atoms?](ATOMIC_VIEWS.md)
- [Can I choose the calculation after the experiment?](followups/six-views/)
- [What can a single number hide?](SHADOWS.md)
- [More questions and examples](QUESTIONS.md#which-study-should-i-try)

[Failure criteria and outcomes](FALSIFICATION.md) · [Open questions](EXAMPLES.md#open-questions)

## How this started

I’m not a mathematician. My background is in programming, and this notebook grew out of two things I came across online.

The first was a metaphor [Héctor Pasten](https://x.com/hpasten/status/2133414590184599844) used while discussing [Levent Alpöge’s work in number theory](https://www.quantamagazine.org/the-ai-avalanche-continues-to-sweep-over-math-20261211/). He wondered whether seemingly unrelated facts about whole numbers might be shadows cast by the same deeper mathematical structure.

The second was watching xQc try his hand at game development. Seeing how far he got made me want to try something outside my own field, too. I’d been wondering how good AI had become at research. This seemed like a good way to find out for myself.

**How far could I get doing math research with AI? How much math would I need to learn to tell a good answer from a convincing mistake?**

I’ve used AI extensively to develop questions, write code, work through arguments, design checks and draft these notes. Mistakes can survive all of those steps. This is a personal project in progress, with no peer review or independent validation. I make no claim of new physics or mathematical priority.

## Credit and reuse

Please cite **Particle Numbers (2026), *Particle Numbers*, public edition through study 677**, with the study number or follow-up title and the public commit you used. See [CITATION.cff](CITATION.cff).

This edition is source-available under [MIT + NO CLAUDE (MITNC-1.0)](LICENSE) for eligible original material, including notes and datasets. It excludes Anthropic and the other parties defined in Section 2. Keep the notices and exclusion with copies or substantial portions. [Attribution and scope](ATTRIBUTION.md) explains prior grants, third-party rights and the limits of the exclusion.
