# The factor of two was chosen. The compensation was forced

Experimental control · [Why five are needed](RING_FIVE_NEEDED.md) · [Verifier](ring_count_tuning.py) · [Control](ring_count_tuning_check.py)

In the ten-name example we chose t = 8 so the cube root would be two. We chose s = 1/192 to leave positive slack in the critical probabilities. The ratio can be arbitrarily large. There is a catch. **Both positive readings shrink toward zero in the large-ratio examples.**

## Exact parameter range

For positive s and t the displayed formulas give stochastic tables precisely when

    s ≤ 1/6,    1/T ≤ t ≤ T,    T = (2/3 + 13s)/(14s).

For fixed s in this range all the tables agree on every weight history through four particles. For s = 1/192 the allowed interval runs from 14/141 to 141/14. For the original t = 1 versus 8 comparison the largest possible s is 2/297.

Take an integer n ≥ 2 and use

    s = 2/(3(14n³−13)),    t = 1/n³ or n³.

The X readings are s/n and sn. The Y readings swap places. At n = 100 the ratio is 10,000, yet even the larger reading is below 0.000005. The absolute difference and the ratio answer different questions.

## Check the boundary

Put q = max(st,s/t). In the square with the larger coefficient of the other named input, the probability of A₋ is

    (2/3−q)/12 − 13(q−s)/12.

Its nonnegativity gives the bounds on t. In the other square the base masses are larger and the absolute correction smaller, since q−s ≥ s−min(st,s/t). In XY the O coefficient is 1/3−s².

For a product of X or Y with a paired name the base distribution is H times the corresponding P. Each affected name receives its coefficient in its own P divided by three before the signed correction. A shift into the A pair from a B or C name can subtract s/2 from the A₋ probability 1/12. This gives s ≤ 1/6. Shifts from A require 3s/4 ≤ 1/6 and shifts between B and C require q/2 ≤ 1/6. Both follow from the bounds above. Remaining entries are unchanged or nonnegative by inspection. The normalization, associativity and donor equations of the construction continue to hold throughout.

## Remove the balancing term

The O donor column reads H as 13/24, the average of 5/8, 1/2, 1/2, obtained by summing squares in each paired mixture. It reads R₁ as 1/2 and R₂,R₃ as zero. To offset the change of −s(t−1)H in X², the R₁ coefficient must be 13s(t−1)/12. The other corrections keep the multiplication associative. This explains the coefficient within this particular design.

Setting u = 0 in both squares still gives valid associative tables at the tested scales. Individual donors agree, but [X X][O][E] now has a full-retention coefficient change of −91s/24 from t = 1 to 8. The extra fractional reading survives even when its hiding mechanism is removed. The original five-particle gap is 63ρs³, which can approach zero while the ratio of the positive X readings stays two.
