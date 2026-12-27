# 80 · What a wave can hear in two six-line diagrams

**All 32 pairs in the received Yijing gave nearly equal oscillation sizes under weak pushes.** The effect comes from a symmetry of reversing a sequence or exchanging every sign. Every one of 10,000 alternative pairings that kept the symmetry did just as well. When we made each push 100 times stronger, only 16 of the original pairs still matched on both grids.

For example, diagrams 19 and 20 give `++----` and `----++` when read from the bottom up. In a simulated cloud we used those signs for six equally spaced phase pushes. On the main grid the late readings were −0.316 − 1.033i and −0.728 + 0.798i. Their sizes were **1.0806 and 1.0799**. A clock reveals a difference that disappears almost entirely when we measure size alone.

## The historical pattern

[Edward Shaughnessy](https://doi.org/10.1163/9789004513945_012) describes the pairs in the received sequence of the Yijing, the Chinese Classic of Changes. Take the first and second figures together, then the third and fourth and so on. Turning a figure upside down gives its partner in 28 pairs. For the eight figures that look the same upside down, changing every solid line to broken and vice versa gives the other four pairs.

The [Mawangdui manuscript](https://brill.com/display/book/9789004513945/BP000012.pdf#page=6) arranges the same figures differently, grouping them by their upper three lines. We tried pairing its neighbors in the same positions. This is a comparison we chose. We make no claim that the manuscript groups figures that way.

The [plan](PLAN.md) gives both constructions. The public [checker](check.py) regenerates the order from trigram rules and the received pairs from reversal and sign exchange. The original check compared all 64 positions against [Shaughnessy’s number table at the Collège de France](https://www.college-de-france.fr/media/anne-cheng/UPL2197699797582767718_Unearthing_the_Classic_of_Changes060613.pdf#page=16) using [K. Hayata’s independent line codes](https://forma.katachi-jp.com/pdf/2701/27010055.pdf#page=3). Read the low bit first, with solid = 1. For example, manuscript position 9 corresponds to received figure 52, or `--+--+`. Position 57 corresponds to figure 57, or `-++-++`. This resolves a possible interchange of the Gen and Suan symbols in extracted PDF text. Deliberately exchanging these trigrams throughout the manuscript order gave four weak matches instead of five.

## Why the match works

Use a sign sⱼ for each line and z = exp(iθ) for the phase advance between pushes. An ideal linear oscillator adds the terms of

```text
P(z) = s₀ z⁵ + s₁ z⁴ + s₂ z³ + s₃ z² + s₄ z + s₅.
```

Reversing the sequence gives z⁵ times the complex conjugate of P(z). Changing every sign gives −P(z). Either way, the magnitude stays exactly the same **at every delay**. No special value of θ is required. Our mapping from lines to pushes, and our choice of delay, are modern experimental choices.

For an exact check, the squared magnitude for n pushes is n + 2 Σ Aₖ cos(kθ), where Aₖ sums products of signs k positions apart. Thus two words have equal spectra at all angles exactly when these sums agree at every lag. Testing every pair gave 40 matches out of 496 possible at length five, 80 out of 2,016 at six and 176 out of 8,128 at seven. The received reversal rule extended to each length paired **every** word with an equal spectrum. All 80 six-line matches can be obtained by reversal, sign change or both.

## Did the actual field obey that symmetry?

We applied each of the 64 words to the spherical cloud of [69](../69-memory/) at w = 0.988. Each solid line gave a positive phase push and each broken line a negative one. We used the same spacing of 325.7 time units on both grids. This comes from √2 − 1 times the main predicted breathing period, rounded to the nearest 0.1. We selected this delay to avoid the simple full, half and quarter periods of 69.

We measured charge inside radius 12 from 10,000 up to 16,000 after the final push. At the predicted breathing frequency we fitted a sinusoid and a constant. We divided its complex coefficient by the independently calibrated response to one weak push, scaled for strength. A size match needs a gap below 0.05 in these units **on both grids**. The RMS comparison instead uses √2 times the standard deviation on the same scale.

| Pairing | Identical linear spectra | Weak size | Weak RMS | Strong size | Strong RMS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Received pairs | 32 | 32 | 32 | 16 | 19 |
| Mawangdui neighbors | 0 | 5 | 2 | 2 | 2 |
| Exchange all signs | 32 | 32 | 32 | 6 | 7 |
| Reverse and exchange signs | 32 | 32 | 32 | 4 | 6 |

Each row has 32 pairs. In the last row, figures fixed by the operation were paired by exchanging signs. For the received pairs, the largest weak gap was 0.00278. In 30 pairs the complex readings differed by more than 0.20 on both grids. The delay matters for the five Mawangdui matches. None of its tested pairs matched as functions of **all** delays.

At the higher strength, 15 received pairs failed on both grids. One more pair, `--+-++` and `++-+--`, changed classification as the gap went from 0.04958 to 0.05116. For figures 29 and 30, the gap reached 0.261 on the main grid and 0.260 on the finer one. Among all 80 equal-spectrum pairs, only 20 retained a strong size match on both grids. These measurements do not separate nonlinear changes to the motion from a shift of its frequency relative to our readout.

## Which choices mattered?

We re-paired the 64 words 10,000 times per rule, keeping every word exactly once per draw. The last column permits each draw to take its best of eight scores across two grids, two strengths and two size measures.

| Shuffle rule | Mean weak matches on both grids | Largest weak count | Largest count with eight choices |
| --- | ---: | ---: | ---: |
| Any pairing | 3.94 | 12 | 12 |
| Same absolute sum of signs | 5.81 | 15 | 16 |
| Same group under reversal and sign change | 32 | 32 | 32 |

The relevant feature is how the lines transform. Six alone does not select this effect. The [plan](PLAN.md) also gives historical context for varying cakra counts and for six qi in a separate Chinese text. Our tests concern a property of diagrams and waves. They do not test the traditions’ wider claims or establish a historical intention to model oscillations.

## Reproduce

Run `python run.py 80` for the [driver](pairs.py), [256 records](diagrams.csv), [time samples](series.csv), [all pair comparisons](comparisons.csv) and [shuffle distributions](controls.csv). Letters `p` and `m` denote positive and negative pushes. The two grids use spatial steps 0.25 and 0.125, time steps 0.1 and 0.05 and outer radius 320. Push sizes were 0.0001 and 0.01. The largest charge imbalance including absorption stayed below 1.2 × 10⁻¹¹ and changes at individual pushes below 10⁻¹³. Run `python verify.py` to reconstruct the calibration from 69, fit the saved signals independently and check every matching and shuffle.
