# 51 · Fixed predictions for spiral counts

We can see Fibonacci-like spirals by eye. Could that happen at many growth angles, or does a single fixed angle predict the next pair of counts across several sizes? This is a geometric control. The angle is an input.

Use complex points zₖ = √k exp(2πi x k) for k ≥ 1. For every integer k in [K, 5K/4) at K = 64, 256, 1,024, 4,096 and 16,384 find the two nearest later points k + q by Euclidean distance. Search q from 1 to 2,048, allowing certified pruning. Bound larger q using the difference in radii. Break ties toward the smaller q and report the pair of gaps in increasing order.

Use x₀ = (3 − √5)/2 turns, x₀ ± 0.0001 turns (a change of 0.036°), 13/34 and √2 − 1. Sweep x = (j + ½)/4,096 for j = 0 through 2,047 over the reflected half-circle. Report descriptive fractions for this sweep, without assigning probabilities to real plants.

Both rules require opposite signs of the two wrapped angular offsets. The strict rule requires consecutive positive Fibonacci gaps. The loose rule requires the larger gap divided by the smaller to be within 5% of φ = (1 + √5)/2. An annulus passes a rule when more than half of its anchors pass. Count sweep angles passing at least once, at least four times and all five times.

* Predict five strict hits for x₀. Each perturbation should preserve a majority of identical pairs relative to x₀ at the smallest annulus and lose that majority by the largest.
* Predict a modal pair of (34, 68) at the last annulus for the rational input and at most one strict hit for √2 − 1.
* Predict a loose hit at least once for more than 5% of the sweep and at least four strict hits for less than 1%. Keep misses and ties visible.

Save the pair frequencies for named inputs in `neighbors.csv` and per-annulus scores and modal pairs for all angles in `angles.csv`. The same angle produces all five annuli, so the scores are dependent.
