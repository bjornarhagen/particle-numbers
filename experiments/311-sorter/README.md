# 311 · One detector can hide many channels

**A frequency sorter wired to send all prime counts to one port can give a perfect prime light. Someone must supply that routing.** The same apparatus can display Fibonacci membership or any other list. The ideal model gives the sorter unlimited resolution and as many orthogonal output modes as needed.

Take a ring whose arrows make n uniform turns. Separate the different turn counts into channels. Keep the selected channels separate until adding their **powers**. A detector covering the output port can do this when the channels have orthogonal patterns there. Adding the arrows first in a single mode can give zero even when two selected channels each carry power.

For example, with counts 1 through 8 route 2, 3, 5 and 7 to the prime port. Three turns light it and four leave it dark. A passive linear device routing all the selected power needs room for at least four independent complex modes in this port. One power reading hides that cost.

## How much error can the reading take?

Give the original pure wave unit power. Allow arbitrary additive field error of root mean square size ε. Normalize the detected power by the total received power and allow additional absolute error δ in that fraction. Say yes above one half. The [sharp condition](PLAN.md#one-reading-and-many-modes) is **ε²+δ<1/2**.

The [sampled examples](powers.csv) mix three and four turns. At ε²=1/4 a disturbed three-turn input can give 3/4 in the selected port, and a disturbed four-turn input 1/4. A final error of 1/8 is safe. At ε²=3/8 the two power readings can reach 5/8 and 3/8. Now both reports can be exactly one half.

The number of sites matters too. On eight equally spaced sites, −5 turns look just like 3. If arbitrary mixtures of counts 1 through 8 are allowed, [losing a single sample](PLAN.md#resources-hidden-by-the-detector-count) can leave a field with all power selected indistinguishable from one with none selected. Here the observer has no separate power measurement.

## Why this agrees with the camera limit

[300](../300-aperture/) allows cameras that mix samples of the field with fixed weights of finite total absolute size. Every finite list of selected bins has such a formula. For prime detection the weight needed to maintain any fixed positive margin must grow without bound as the count limit rises. The ideal infinite sorter lies outside that camera model. Its action on the whole field remains bounded because it only removes power.

For a second example, demand exact Fibonacci membership on all signed counts through ±610, selecting only positive entries. There are 14 selected bins. The [calculated lower bound](costs.csv) on the **square** of the total absolute weight is about 4.69. More generally, for m Fibonacci entries the necessary weight grows on the scale of √m. This bound concerns the cost of the spatial mixing formula. It gives no minimum hardware price.

Run `python run.py 311` or `python -B experiments/311-sorter/check.py --details`. The [driver](sorter.py) separates the modes. The [checker](check.py) uses the two-position spatial weight directly. All 40 power pairs and six exact cost bounds passed the [planned tests](PLAN.md#checks-before-scoring).
