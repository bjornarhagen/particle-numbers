# 247 · When each circle has its own phase reference

**For shell n≥2, the smallest number of great circles that can distinguish every state is 2n−1.** Place the circles so that no point belongs to three of them. If all circles are meridians through the same poles, even observing every meridian can leave two states indistinguishable.

Use the [ideal hydrogen model of 141](../141-atoms/PLAN.md#physical-inputs). Choose a known radius where all radial factors for the shell are nonzero. Each observer reports complex values on a known great circle. Within a circle all arrow lengths and relative angles are available, but the observer may rotate the whole set of arrows through an unknown angle. The goal is to recover the state up to one overall rotation of its complex values. This is a question about mathematical data. It assumes access to more information than position probabilities.

## Why the intersections matter

At a point shared by two circles, a nonzero arrow tells the two observers how to align their angles. A zero tells them nothing. For many states the circles connect through nonzero intersections. Then **n** views already suffice by the common-reference result in 141. The sharp guarantee has to include states with zeros in precisely the wrong places.

Consider shell three. Its highest angular frequency on a circle is two. A nonzero trace can vanish at most four times around that circle. If five circles have no shared triple intersection, each meets the others in four different antipodal pairs. At most two of those pairs can be entirely zero. Each active circle must therefore agree on phase with at least two others. Two separate groups would need at least six circles. All active circles must share the same phase, and an identically zero trace needs no alignment.

The [general proof](PLAN.md#why-the-threshold-changes) uses the same count for maximum frequency d=n−1. It also shows why removing one circle can spoil the result. Split any 2d plane equations into two groups of d. Call their separate products P and Q. Then

    F=P+iQ,     G=P−iQ

agree exactly on the second group and differ by a sign on the first group. No single phase aligns them on the whole sphere. Both are allowed shell fields because their polynomial degree is at most d. In a real angular basis their physical coefficients are conjugate after dividing by the known radial factors. Thus normalizing the physical states uses the same multiplier for both. Even the intensity over the whole sphere is identical.

The use of connectivity in phase recovery has precedents. [Cheng, Daubechies, Dym and Lu](https://arxiv.org/abs/2006.11709) relate recovery and stability to a graph determined by the signal for a family of local measurement schemes. Here the degree limit on a great circle bounds how many intersections can fail, independently of the particular state. This yields a worst-case count for the shell and an explicit error bound based on the placement of the planes.

## Two ways to lose the angles

On any meridian through the z axis, x+i y and x−i y differ only by a constant phase. Both vanish at the poles. No additional meridian can fix that. With a common phase reference, [149](../149-views/) found that evenly spaced meridians could work very well.

For an example without a common axis take shell three and set P=x²−y² and Q=y²−z². The same F and G above give

| Planes | Relation | Phase multiplying G to give F |
|---|---|---:|
| x=±y | P=0 | −1 |
| y=±z | Q=0 | 1 |
| x=±z | P=−Q | −i |

All six traces are active. The twelve intersections between groups use only four distinct antipodal pairs, where x²=y²=z². Both fields vanish there. This explains how six circles can fail where five well-placed ones succeed.

## Finite samples and noise

On each of the 2n−1 circles, **2n−1 distinct samples** suffice for exact recovery. They determine a trigonometric polynomial of degree at most n−1. With one fewer sample per circle, some placements can miss a real polynomial Q consisting of d additional plane factors. Simply sample at the intersections with those planes. Then 1±iQ match at every sample, even with a common reference. This is a worst-case result for arbitrary distinct positions on each circle. It leaves open designs using fewer specially chosen samples.

For equally spaced samples the [stability argument](PLAN.md#finite-readings-and-error-bounds) gives a finite bound on the discrepancy anywhere on the sphere after correcting one common phase. It requires no lower bound on every shared arrow length. Interpolation forces enough intersections of each active circle to carry a fixed fraction of its largest amplitude. This controls the error in aligning strong traces while allowing greater uncertainty in the phase of a weak trace.

We tested normals (1,t,t²) with t=0,…,2d and with t equally spaced from −1 to 1. Here are upper bounds on the factor multiplying the maximum sample discrepancy after aligning each circle separately, rounded up.

| Shell | Number of circles | t from 0 to 2d | t from −1 to 1 |
|---:|---:|---:|---:|
| 2 | 3 | 422 | 115 |
| 3 | 5 | 3.53 × 10⁷ | 4.28 × 10⁴ |
| 5 | 9 | 2.85 × 10²⁰ | 5.67 × 10¹² |
| 8 | 15 | 1.50 × 10⁴⁴ | 4.00 × 10²⁷ |

Centering the normals' parameter reduced the calculated bound in every shell tested, by a factor exceeding 3.73 × 10¹⁶ at n=8. Even the smaller bound is enormous. The proof can greatly overestimate the actual error. These comparisons do not establish which design has the smaller true worst-case error. Recovering shell coefficients adds sensitivity to small radial factors.

Run `python run.py 247` and `python -B experiments/247-phaseviews/check.py --details`. Independent rational arithmetic verified all 14 [placements](placements.csv), 16 [ambiguity tests](witnesses.csv) and the [bound comparisons](controls.csv). The two placement parameters σ and δ bound the sines of angles between plane normals and between intersection lines within a plane, respectively. The counts of nodal and shared intersections refer to antipodal pairs.
