# Particle Numbers

**What if an ordinary number were the shadow of something richer?** I imagined an object that could move or have more dimensions than its shadow. What would a single number tell me about that object? What would it leave out?

“Particle number” is my working name for that imagined object. I wanted to know which rules of ordinary arithmetic would carry over if I worked with these objects directly. Would the shadow of a sum equal the sum of the shadows?

Could whole numbers arise from the stable ways a higher-dimensional object can vibrate? That question led me to waves and to counting turns.

In [experiment 93](experiments/93-shadows/), I looked at one simulated ring of arrows from three angles. At the same instant, I counted 5 turns, 4 turns and 3 turns. Only the view changed.

This is a personal research notebook in progress. I used AI extensively to develop the questions, write code, work through arguments, design checks and draft the notes. Mistakes can survive all of those steps. The work has no peer review or independent validation. I make no claim of new physics or mathematical priority.

[Experiment index](EXPERIMENTS.md) · [Guided examples](EXAMPLES.md) · [Reproduction guide](REPRODUCIBILITY.md) · [Sources and omissions](ATTRIBUTION.md)

## Try it on paper

Imagine walking once around a ring of arrows. The first arrow points up. Each successive arrow turns a little farther clockwise at a constant rate. One ring makes 19 full turns and another makes 49. Can you tell them apart by looking at three arrows?

| Fraction of a lap | Direction at 19 turns | Direction at 49 turns |
| --- | ---: | ---: |
| 1/2 | 180° | 180° |
| 1/3 | 120° | 120° |
| 1/5 | 288° | 288° |

The difference is 30 turns. At those positions it adds 15, 10 and 6 complete turns. All three readings agree, even though 19 is prime and 49 is composite. **Move one sensor to a quarter lap** and the readings become 270° and 90°. That separates this pair. [Experiment 291](experiments/291-eyes/) asks what happens when you allow more counts and small errors.

The signed number of turns around the ring is its **winding**. Some models also track **charge**, a measure of how the arrows rotate in time. Charge can vary continuously.

## Watch a loop recover

Download and unpack the repository. Open [the offline replay](experiments/03-twist/index.html) locally with `traces.js` beside it. Choose loop 19, switch between **Allow free tilt** and **Resist tilt**, and drag the time slider. Both trials start with the same small nudge.

![Recorded length of loop 19 after stretching, squeezing and allowing tilt](experiments/03-twist/recovery.png)

[Experiment 03](experiments/03-twist/) uses 432 loop lengths measured in [02](experiments/02-box/). It gives each loop a new internal wave. On the finest mesh at tension 0.04, 79 settled. All 79 recovered after stretching. All 79 hit the stopping length when the wave could tilt freely. The simulation stops there. It cannot tell us whether a real loop disappears.

## Run on macOS or Linux

With Python 3.12, the quick check uses only the standard library.

```sh
python3 -B verify.py --quick
```

It checks saved loop counts, merger records and replay endpoints in 02 and 03. To generate the arrow example in a new directory under `build/`, run `python3 -B run.py 291`.

The [full instructions](REPRODUCIBILITY.md) cover NumPy, compiled simulations, longer checks and six optional Lean files. The [index](EXPERIMENTS.md) keeps all 648 study numbers. **640 studies are included in full, two in part and six as source notes only.** See [data omissions](ATTRIBUTION.md#data-omissions).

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
| [What fits in a wave?](REPRESENTATIONS.md) | How much storage, computation and precision does a wave representation really take? |

[Failure criteria and outcomes](FALSIFICATION.md) · [Open questions](EXAMPLES.md#open-questions)

## Credit and reuse

Please cite **Particle Numbers (2026), *Particle Numbers*, public edition through study 648**, with the study number and public commit you used. See [CITATION.cff](CITATION.cff).

This edition is source-available under [MIT + NO CLAUDE (MITNC-1.0)](LICENSE) for eligible original material, including notes and datasets. It excludes Anthropic and the other parties defined in Section 2. Keep the notices and exclusion with copies or substantial portions. [Attribution and scope](ATTRIBUTION.md) explains prior grants, third-party rights and the limits of the exclusion.
