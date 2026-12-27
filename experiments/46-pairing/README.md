# 46 · What breaks the two-clock prediction?

**Changing which clouds we pair changes the answer.** Near the charge minimum, a compact cloud took 6.273–6.275 growth times of its diffuse partner to complete a cycle when both had the same charge. Quadrupling only the diffuse cloud’s excess above the minimum gave 8.865–8.868. These ranges cover both grids and all three couplings at the smallest offset.

We also tested a guess suggested by the numbers in [43](../43-linear/). The first correction there looked close to 3/8. **It failed our tolerance in all 12 tests.** Changing the interaction strength had a much larger effect than refining the grid.

## Separate a definition from a prediction

The compact cloud oscillates at angular frequency σ. A small disturbance of the diffuse cloud grows at exponential rate λ. One full oscillation takes 2π/σ and one exponential growth time is 1/λ. So the number of growth times per cycle is **by definition** 2πλ/σ. We test the part that depends on the equations, λ/σ.

The approximation in [31](../31-clocks/) gives the same leading coefficient times the fourth root of each cloud’s excess charge. This predicts a ratio near one for equally matched partners. If the diffuse excess is four times as large, it predicts 4^(1/4) = √2. Both clouds still approach the same limiting shape.

We switched from the cube to spherical symmetry and searched for the rates without using the fourth-root prediction. We took δ = 4⁻ʲ for j = 3 through 8, using each grid’s own minimum Q★ at profile parameter w★. Here are the three comparisons at coupling g = 4.5 on the finer grid.

| j | Both charges Q★ + δ | Equal distances in w | Diffuse charge Q★ + 4δ |
| ---: | ---: | ---: | ---: |
| 3 | 0.95496 | 0.97141 | 1.31872 |
| 4 | 0.97722 | 0.98561 | 1.36590 |
| 5 | 0.98854 | 0.99278 | 1.38991 |
| 6 | 0.99426 | 0.99638 | 1.40203 |
| 7 | 0.99712 | 0.99819 | 1.40811 |
| 8 | 0.99856 | 0.99909 | 1.41116 |

Entries are λ/σ. In the last column we keep the compact excess at δ. In the middle column we use w★ ± √(δ/A), where A = Q″(w★)/2. The two excesses then agree to leading order only.

## Can we predict the difference?

Define C = (1 − λ/σ)/√δ. Denote its two matched values by C_Q and C_w. Write z = w − w★ and expand the charge and the signed squared rate R near the minimum,

```text
Q − Q★ = A z² + B z³ + …       B = Q‴(w★)/6
R = a z + b z² + …             R = λ² on the diffuse side, −σ² on the compact side.
```

Assume a smooth continuation of this vibration through zero with a > 0. For s = √(δ/A), solving for equal charges gives z = ±s − B s²/(2A) to second order. Equal distances use z = ±s directly. Substitute each pair into √[R(diffuse)/(−R(compact))]. To leading order,

```text
C_w ≈ −b/(a √A)
C_Q ≈ C_w + B/(2 A^(3/2)).
```

The unknown coefficients of the vibration cancel in the difference. This lets us predict it using only the stationary charge curve.

| g at j = 8 | C_Q coarse | C_Q fine | C_w fine | Difference, fine | Predicted difference, fine |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4.45 | 0.33626 | 0.33630 | 0.21074 | 0.12556 | 0.12562 |
| 4.50 | 0.36839 | 0.36843 | 0.23171 | 0.13672 | 0.13686 |
| 4.55 | 0.40051 | 0.40054 | 0.25283 | 0.14771 | 0.14800 |

The [decision rules](../../FALSIFICATION.md) used j = 7 and 8 for the near-minimum tests. Every matched ratio was within 0.01 of one and every unequal ratio within 0.015 of √2. The predicted difference agreed within 0.000382 against a tolerance of 0.02. No C_Q was within 0.005 of 3/8. The equal-charge ratio stayed below one in all 36 cases including the larger offsets.

These observations challenge an unconditional clock ratio and a universal correction. They cannot prove a limit, exclude a particular value at one coupling in the continuum, or establish a bound on other branches. The comparisons share profiles and are correlated.

## Searching without a predicted rate

We used a fixed vacuum wall at radius 128. Spacing and time step were (0.25, 0.10) and (0.125, 0.05). We solved for Q′ = 0 in [0.988, 0.993] using the charge across adjacent time layers. Centered differences of Q′ at steps 10⁻⁵ and 5 × 10⁻⁶, with the leading squared-step error removed, give A and B.

For compact profiles we counted negative eigenvalues of the symmetric three-field matrix of [37](../37-spectrum/) with a fixed wall. A change from 1 to 2 brackets a vibration. For diffuse profiles we used the sign-reversed phase equation of [17](../17-radial/) and subtracted one negative direction per radial node. A change from 1 to 0 brackets growth. We scanned nine rates spaced geometrically from 0.0002 to 0.0064 and bisected each bracket 32 times. All 108 pairs had the expected crossing pattern. A finite scan can miss multiple crossings in an interval or modes outside this range.

Run `python run.py 46` for [rates.csv](rates.csv). The two probe columns give the counts in increasing rate order. Columns `a` and `b` store the charge coefficients A and B. The unequal case leaves the correction blank. Failed searches retain a status and omit the missing rates.

`python verify.py` also checks the j = 7 and 8 roots in a different basis. It uses the rotating field and its complex conjugate separately and tests determinant signs at ±3 parts per million around each reported rate. All 54 distinct brackets passed. Skipping the two extra Newton steps on the stationary profiles missed eight of those brackets here. This diagnostic can vary with roundoff. It warns against reading the bisection precision as physical accuracy.
