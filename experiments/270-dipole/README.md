# 270 · One distribution and a vanishing mean vector

**One axis can force an answer, allow both answers, or reveal that the assumptions were wrong.** Take a pure degree-two angular state with all three components of the mean angular momentum equal to zero. Suppose we know the five probabilities along one axis. Does the phase turn around its perpendicular great circle?

## One list with three outcomes

In order m=2,1,0,−1,−2 use the probabilities

    (6, 0, 2, 6, 3) / 17.

These probabilities can give **two positive turns**, **zero turns**, or **a zero on the path**, where winding is undefined. The trace is an ellipse drawn twice. Its center is fixed by the middle amplitude. The two outside amplitudes set its width and height. The probabilities leave room for the ellipse to rotate about its center. In this example such a rotation moves the origin from inside to outside. The [actual states](PLAN.md#a-simplification-that-needs-every-probability-positive) all have zero mean angular momentum.

## Which answers are possible?

[The complete test](PLAN.md) reduces the problem to an interval. Use A,B for square roots of the two outside probabilities and D=P₂−P₋₂. For D≠0, twice the product AB times the cosine of twice the ellipse angle lies in [−2AB,2AB]. The two transverse mean conditions cut off part of this interval or remove it entirely. A linear function of the remaining angle parameter is positive for two turns with the sign of D, negative for zero turns and zero for a node. When D=0 the ellipse collapses to a segment or a point. Every defined winding is then zero.

The [shorter test](PLAN.md#a-simplification-that-needs-every-probability-positive) for five positive entries and D≠0 failed in our first derivation when we allowed zero entries as well. Even the cyclic example (1,0,0,2,0)/3 gives equality in its strict test while the phase turns twice. The interval rule includes this case.

## A check on the cyclic model

Assume the measured second moment is 2 as in [267](../267-cyclic/), the list is feasible and D≠0. Allow the full class with zero mean vector. The same five readings admit **both** winding magnitudes on zero-free circles exactly when

    9D² < min(4P₀, 1−4P₀).

The false cyclic match in 267 passes this test. It even allows a node. At P₀=1/8 and D²=1/18, a node is the only possibility. Assuming the cyclic form independently gives the simpler probability rule of 267.

## Checks

The independent calculations agreed on all [3,581 lists](tests.csv) and all [19 controls](controls.csv). The grid contains every probability list in multiples of 1/48 with zero measured mean. The columns p2 through m2 are integer numerators in descending order. In the result column + and − denote signed double turns, 0 denotes no turn, N a node and X an impossible list.

| Possible outcomes | Lists |
| --- | ---: |
| Impossible with all three means zero | 940 |
| Only a node | 27 |
| Only zero winding | 1,138 |
| Only two turns in magnitude | 284 |
| Node or zero winding | 218 |
| Node or two turns | 2 |
| Node or either winding magnitude | 972 |

These counts depend on the grid. They give no frequency for prepared states. The result assumes exact probabilities, purity, a single degree and independent knowledge of zero transverse means. The [four fixed directions](../265-coplanar/) for arbitrary pure d states answer a different question.

Run `python run.py 270` and `python -B experiments/270-dipole/check.py --details`. The [checker](check.py) solves for one amplitude directly. The [driver](dipole.py) instead solves for both from their sum.
