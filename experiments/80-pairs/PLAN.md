# 80 · Can two different six-line diagrams sound alike to a wave?

## What comes from the texts

The [Stanford Encyclopedia of Philosophy](https://plato.stanford.edu/entries/chinese-change/) describes the six-line figures of the Yijing. In the received sequence consecutive figures 1–2, 3–4 and so on form pairs. [Edward Shaughnessy, chapter 10](https://doi.org/10.1163/9789004513945_012) describes 28 pairs related by turning a figure upside down. Eight figures look identical upside down. Those form four pairs by exchanging every solid and broken line. That rule gives the complete set of 32 pairs without needing their order.

An important historical comparison is the different order of the Mawangdui manuscript. Use [Shaughnessy, chapter 11, pp. 435–436](https://brill.com/display/book/9789004513945/BP000012.pdf#page=6) and [his table of manuscript and received numbers](https://www.college-de-france.fr/media/anne-cheng/UPL2197699797582767718_Unearthing_the_Classic_of_Changes060613.pdf#page=16). For reproducibility take solid as p and broken as m. Read from the bottom up. Use the following order for the **upper** trigram of each block and the **lower** trigram within a block. Move the lower trigram identical to the upper one to the front of each block, keeping all others in order.

| Position | Order of trigrams |
| --- | --- |
| Upper | ppp, mmp, mpm, pmm, mmm, ppm, pmp, mpp |
| Lower | ppp, mmm, mmp, ppm, mpm, pmp, pmm, mpp |

Join lower then upper for the six letters. Compare consecutive figures 1–2, 3–4 and so forth in this manuscript order. That particular pairing test is ours.

There is no single cross-cultural count to assume. For example, [Gavin Flood, The Tantric Body, p. 158](https://library.uc.edu.kh/userfiles/pdf/10.The%20Tantric%20Body.pdf#page=171) discusses both a six-cakra list with a further center at the crown and a five-cakra scheme. [The Stanford Encyclopedia, §1.1](https://plato.stanford.edu/entries/chinese-phil-medicine/) discusses six qi in the Zhuangzi. We give these traditions separate contexts. No shared physical mechanism, frequency or numerical prediction follows from their counts.

## What we add

Use the diagrams as instructions for **six equally spaced pushes** of the cloud in [69](../69-memory/), positive for p and negative for m. This mapping and all measurements below are modern choices. The motivation is mathematical. Reversing a real sequence or changing every sign preserves the magnitude of its Fourier sum at every frequency. Check this exactly by comparing all aperiodic autocorrelations, the sums of products of signs separated by each lag. Report the number of equal spectra among all pairs of distinct sequences at lengths 5, 6 and 7. Test the same reversal rule at all three lengths.

Simulate all 64 words, each at strengths 0.0001 and 0.01, on the two meshes of 69. Use w = 0.988, outer radius 320, (h,d) = (0.25,0.1) and (0.125,0.05), and identical damping and phase profiles. Choose a delay of √2 − 1 times the main predicted breathing period, rounded once to the nearest 0.1. Keep the resulting physical delay on both grids. This deliberately avoids the simple full, half and quarter turns of 69. There is no historical basis for this delay.

Keep all 256 charge records at radius 12 every 10 time units through 16,000 after the last push. Use the single-push complex reference C from 69 on each grid. Fit the same fixed-frequency complex reading Z in 10,000 ≤ t < 16,000, divided by C and by the strength relative to 0.0001. Use each mesh's linear frequency from [37](../37-spectrum/). No fit to any pair. Also measure the raw standard deviation over this window times √2 divided by the magnitude of the same normalization. Check total charge including absorption and the largest charge jump to within 10⁻⁷ of launch charge.

## Decisions and controls

* Primary prediction for the received pairs. All 32 pairs agree in fitted size to **below 0.05** in units of one scaled push at weak strength on **both** grids. Look for different complex readings despite this agreement, with |Z₁ − Z₂| above 0.20 on both grids. Compare raw variation at the same tolerance separately.
* Challenge with stronger pushes. Predict at least eight of the same pairs fail the size test on both grids. A failure can reflect nonlinear response, detuning or a change in shape. It cannot distinguish those explanations.
* Compare with the Mawangdui neighbor pairing, complementing every word, and reversing and complementing together. In the last case pair any fixed points by complement. The last two are mathematical controls. Test all same-spectrum pairs, including any beyond these constructions. Equal spectra need not specify a unique historical pairing.
* Draw 10,000 random perfect matchings of all 64 words for each of three controls. Pair uniformly without restrictions, then within classes of equal absolute sign sum, then within classes under reversal and complement. Use NumPy PCG64, seed 8001, 8002 and 8003 respectively, independently permuting members of each class then pairing neighbors. Compare the number of equal spectra and the number of weak fitted matches repeated across both grids. To allow for choosing an easier test, also compare the primary result to the **maximum** count each shuffle achieves across either grid, both strengths and either fitted size or raw variation. Report tail counts including ties. These controls quantify selectivity under defined shuffles. They cannot establish an intention behind the order or assign a probability to the choice of historical sources.
