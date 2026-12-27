# 68 · Which integer can be predicted without seeing the core?

**The boundary predicted the signed surplus of zeros in every test. It could not predict how many zeros there were.** In window C, two fields started with identical data around the boundary and even the same interior counts, two positive and two negative. One time unit later one field had five zeros and the other had three. Both had the predicted surplus of +1.

We chose the intervals after seeing [59](../59-recheck/). The new test withheld the central field from the predictor and varied that hidden field independently. It used the same [plan](PLAN.md) for each grid and each variation.

## An operational integer

Count two kinds of events. If inserting or removing one of each makes no difference to a measurement, the pairs (3, 2), (2, 1) and (1, 0) are equivalent for that measurement. Write (p, m) for the two counts. Each class is labeled by p − m. Combining two lists adds their labels. This is one construction of the integers. The choice to cancel opposite signs is part of the definition.

The field supplies a way to **measure** such a label without first identifying its interior objects. Travel counterclockwise around a square and follow the complex field value. Each upward crossing of the positive real ray adds one, and each downward crossing subtracts one. The result N is the number of turns around zero. A boundary passing through zero would leave this measurement undefined.

For isolated simple zeros of a continuous field, the degree on the outer path equals the sum of the signs at the zeros inside. One way to see this is to subdivide the square. Paths around adjacent cells traverse their common edge in opposite directions, canceling its contribution. Near a simple zero the sign records whether the local map preserves orientation. Consequently,

```text
p − m = N
p + m = |N| + 2 min(p, m).
```

So N predicts a minimum count and whether the total is odd or even. It leaves the number of canceling pairs open. In particular N = 0 allows an empty square or many zeros.

## What was hidden?

The [forecast](boundary.py) receives **only two initial layers of a square ring**. In coordinates relative to the observation center, it can read cells with 3 ≤ max(|x|, |y|) ≤ 7. The center, the region beyond the ring and every later field are withheld. The path has half-width 5. Hidden cells are filled with missing values.

One update of the nine-point stencil reaches at most one grid spacing h along each axis. The step is h/2. During the next unit of time nothing farther than two units along an axis can affect the path. We evolved only the supplied data using NumPy. Before running any of the three interior continuations we saved the resulting boundary values and winding predictions. One forecast served all three continuations.

For each interval we continued the original field and two modified fields with [59's independent solver](../59-recheck/confirm.cpp). The two modifications added opposite smooth disturbances within radius 2.75 at the start of the window. No root labels entered the disturbances. We computed the roots of each bilinear cell directly and checked the local Jacobian signs. Each modified field is a fresh initial condition. It need not arise from the earlier collision.

## What happened?

All final counts below agree on both meshes. Each pair of numbers gives (positive, negative). “Plus” and “minus” refer to the two disturbances, independent of the resulting zero signs.

| Window | Time | Forecast N, start → end | Original at end | Plus at end | Minus at end |
| --- | --- | --- | --- | --- | --- |
| A | 5.5–6.5 | 0 → 0 | (0, 0) | (1, 1) | (0, 0) |
| B | 8–9 | 0 → 0 | (1, 1) | (1, 1) | (4, 4) |
| C | 10–11 | 0 → 1 | (1, 0) | (3, 2) | (2, 1) |
| D | 5.5–6.5 | 2 → 0 | (0, 0) | (0, 0) | (0, 0) |
| E | 8–9 | 0 → 0 | (2, 2) | (6, 6) | (6, 6) |
| F | 8.5–9.5 | 0 → 1 | (2, 1) | (6, 5) | (6, 5) |

Windows A through C use opposite incoming signs. D through F use positive incoming signs. C and F shift the path off center. We tracked the sign of every crossing of the path in space and time using both triangulations from [54](../54-transport/). Their signed sums always matched the changes in the direct ray count.

* C first read +1 at 10.25 on both grids. D first read zero at 6.1875 on the main grid and 6.15625 on the fine grid. F first read +1 at 9 and 8.9375 respectively. These are sample times, with spacings of 1/16 and 1/32. Keeping the initial integer fixed would have failed at 84 of the 288 future path readings.
* We checked 12 initial and 288 future path readings, each against three interiors. All **36 initial and 864 future** interior comparisons passed. Zero were unresolved. The maximum complex difference between forecast and actual edge samples was below 2.9 × 10⁻¹⁵. These are repeated measurements within twelve windows, with many shared inputs.
* Across the 96 future samples common to both grids, the surplus differed once. At time 8.9375 in F the main grid gave zero and the fine grid gave +1. Each forecast agreed with the interior on its own grid. The grid offset (0.31h, 0.17h) moves the path center by (0.019375, 0.010625) between grids. This also affects the crossing time. At 12 of 96 samples at least one unsigned count differed across grids. At 71 of 96 samples there was a pair of interiors with different unsigned counts on both grids.
* In the original D at time 6 the main grid had (4, 2) and the fine grid had (2, 0). The surplus was +2 on both. This discrepancy concerns the early event. The later six-zero test in 59 used a larger square from time 9 to 9.25.

The degree identity is mathematical. What the experiment tested was whether the initial ring, the discrete evolution and two independent ways to measure the sign were enough to forecast the result. This does not establish that an integer is a physical particle, that roots have permanent identities or that the same forecast horizon holds for another update rule.

## Reproduce

Run `python run.py 68` to regenerate the [predicted paths](strips.csv), [interior counts](frames.csv) and [root witnesses](roots.csv). The path table saves alternating real and imaginary components starting at the lower left corner. The root coordinates are local to each window's nominal shift. Add the shift in the plan to compare with 59. The root finder records all four corner values of each containing patch.

Run `python experiments/68-boundary/check.py --details`. [The checker](check.py) recomputes the winding and triangle signs by phase increments, verifies each of 2,868 root witnesses, checks coverage and compares the original interiors with 59 where available.
