# Can another arithmetic observer read the same pair?

Experimental proof · [Pair arithmetic](SCALE_PAIR.md) · [Test grids](one_ratio.py) · [Rotation audit](rotation_bounds.py) · [A different outcome](NEAR_READERS.md)

**If both arithmetic gates use the same scale update and one unit is calibrated, the only exact real arithmetic reading on the unit interval is the ratio.** The reader need not be continuous or linear. Under uniformly small absolute defects it also has to stay uniformly close to that reading.

Write a packet as (x,d), meaning raw data (xd,d), |x|≤1. Here d belongs to any nonempty set of allowed positive scales. Addition produces (x+y,H(d,e)) and multiplication produces (xy,H(d,e)). Assume the same function H returning an allowed scale for all input labels. It may be asymmetric. We only test additions that stay in range. Both the raw product update and a fixed correction qualify on closed operating ranges.

Let F_d(x) be any finite real reading. Require F_*(1)=1 at a single reference scale *. At all allowed pairs require

    |F_H(x+y)−F_d(x)−F_e(y)| ≤ ε,
    |F_H(xy)−F_d(x) F_e(y)| ≤ ε,

where H abbreviates H(d,e). This is a uniform test of a functional equation. For context on restricted forms of additive stability see [Jung and Park's discussion of Skof's interval theorem](https://projecteuclid.org/journals/taiwanese-journal-of-mathematics/volume-11/issue-5/ON-THE-STABILITY-OF-A-FUNCTIONAL-EQUATION-OF-PEXIDER-TYPE/10.11650/twjm/1500404881.pdf#page=2). The argument below includes variable scale labels.

## Remove the label

Write a_d=F_d(0) and g_d(x)=F_d(x)−a_d. Comparing 0+0 with 0 times 1 at the reference scale gives |a_*|≤2ε. Comparing 0+0 with 0 times 0 at labels d,* gives |a_d(1−a_*)+a_*|≤2ε. For 0≤ε≤1/16 this implies |a_d|≤4ε/(1−2ε)<1. Comparing both zero tests at d,d gives |a_d(2−a_d)|≤2ε, hence |a_d|≤2ε.

Compare the sum of 1 at * and 0 at d with the product of two ones at those labels. Then |g_d(1)−1|≤2ε. Comparing two additions at labels d,d, one with arguments x,y and one with x+y,0, gives

    |g_d(x)+g_d(y)−g_d(x+y)| ≤ 2ε.

These comparisons use identical output labels. Fix one d and write g=g_d. For 0≤x≤1 compare addition of x and zero with multiplication of two copies of √x, all at d. It gives F_d(x)+a_d≥−2ε, bounding g below. Addition of x and 1−x then bounds g above. Thus no boundedness assumption on the reader is needed.

## Sharpen the bound by doubling

Write r_d(x)=F_d(x)−x. The preceding argument bounds all these errors uniformly, including at negative x by addition of x and −x. Compare addition of x and the calibrated unit with multiplication of x+1 by the same unit. For −1≤x≤0 both outputs have the same value and scale. Hence |r_d(x+1)−r_d(x)|≤2ε.

Let T(x)=2x when |x|≤1/2 and T(x)=2x−sign(x) otherwise. Add two copies at scale d in the first case. In the second, add one copy to a copy shifted toward the origin by one. For h=H(d,d),

    2|r_d(x)| ≤ |r_h(T(x))| + ε + 2ε I(|x|>1/2).

Here I is the indicator. Taking a supremum gives an immediate uniform 3ε bound. In fact iteration gives (1+2|x|)ε since |T(x)|=2|x|−I(|x|>1/2) and the bounded remainder vanishes. This argument needs no regularity in the labels. At ε=0 it forces the ratio exactly. The numerical constant here is a sufficient bound.

An independent interval check works by repeated addition of x in [0,1] modulo one. For g=g_d the step differs from g(x) by at most 2ε without carry. At a carry use the addition bound for y−1 and 1, then for x and y−1, so the step differs from g(x)−g(1) by at most 4ε. The average carry converges to x and the average change to zero. This gives the weaker bound |g(x)−xg(1)|≤2ε(1+x) and explains the rotation audit.

A reader x plus a small scale-dependent offset of at most ε/4, zero at the reference label, passes both tests for the same ε range. Thus linear order is necessary in general. The code checks perturbations, an incorrect numerator reading and 1,034 rational rotation cycles. It also gives a reader agreeing exactly on a finite grid and wrong by ten elsewhere. The theorem requires uniform control. [Extra coordinates with different multiplication](NEAR_READERS.md) can behave very differently.
