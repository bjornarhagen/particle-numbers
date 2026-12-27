# 271 · Can better current estimates give worse decisions?

Use the same independent preparations, exact axes, scores and nominal estimator of [268](../268-precision/). The target is the equator. Estimate A and b=(B,C) from the angular momentum outcomes, splitting N shots equally between the pole and the tilted set. Decide by the strict plug-in rule

    |Â|>‖b̂‖ gives 2 sign Â,
    |Â|<‖b̂‖ gives 0,
    equality gives no answer.

Score the exact signed answer. Count ties as failures and record them separately. Here the estimator is required to answer, with no further confidence cutoff. The optional confidence rule of 268 can abstain more often. We do not compare optimal classifiers, other allocations or noisy directions.

Put D=x²−y², E=2xy and R=x²+y²−2z². Test two families for ε>0,

    f₂=D+i ε E,           f₀=D+i ε R.

Divide each by its norm for measurement. Their squared norms in the sphere mean convention are d₂=(4/15)(1+ε²), d₀=(4/15)(1+3ε²). By [254](../254-octupole/) the true current triples are respectively

    (2ε/d₂,0,0),       (0,0,2ε/d₀).

So the equator is zero-free in both cases. The winding is +2 or 0 respectively. They approach the same nodal real state D. We predict that the four-axis design more often gives the right answer on f₂ and the **seven-axis** design more often gives the right answer on f₀ close enough to this state. Better estimation of the two tilted coefficients can hurt a decision that uses their length as a threshold. The comparison uses the form of the 268 designs and rough estimates of their variances. No probability sweep or finite-shot pilot was used.

## An analytic limit with nonzero margins

At ε=0 the two families coincide. Use φ for the azimuth and h for the height of a tilted axis. Put r²=1−h², c=cos(2φ), s=sin(2φ). With the frame

    (h cos φ,h sin φ,−r),     (−sin φ,cos φ,0),     (r cos φ,r sin φ,h)

use p,q,r₀,u,v of [261](../261-outcomes/PLAN.md#five-probabilities-and-the-winding). For a linear combination A D+B E+C R these are

    X=A c+B s,       Y=B c−A s,
    p=(1+h²)X/2−3r² C/2,      q=h Y,        r₀=−(r² X+(1−3h²)C)/2,
    u=r h (X+3C),             v=r Y.

In this paragraph A,B,C are field coefficients. All single-shot probabilities follow from |p∓i q|², |u∓i v|² and 6|r₀|² divided by their sum.

For D the odd scores have mean zero and the sums of the probabilities at the two signs of |m|=2 and 1 are

    S₂=(1+6h²+h⁴+r⁴ cos(4φ))/8,
    S₁=(1−h⁴−r⁴ cos(4φ))/2.

The tilted score variance is (225/16) S₂ for seven, (9/16) S₂+(9/4) S₁ for four. Using the covariance formula in 268 gives these variances for the three estimates after scaling by √N. The covariance matrices are diagonal by reflection in φ and independence of the pole.

| Design | A | B | C |
|---|---:|---:|---:|
| Four | 225/8 | 25/2 | 175/8 |
| Seven | 225/8 | 1125/16 | 975/16 |

Take ε_N=t/√N for fixed 0<t≤1/64 and let N grow through multiples of 12. Both true margins times √N tend to 15t/2. The joint law of √N(Â,B̂,Ĉ) tends to the normal law with the corresponding covariance above and mean vector of length 15t/2 along A for f₂ or C for f₀. Indeed the centered estimate is a sum of N independent vectors uniformly bounded in norm by a constant times 1/√N. Their covariance sum tends to the table by continuity of the probabilities. In any fixed projection, expanding the characteristic functions through second order leaves total remainder O(1/√N), giving the stated Gaussian limit. The equality cone has limiting probability zero since these normal laws have densities. Thus strict decision probabilities converge.

For the centered normal law write σ²=225/8 and let β_min, β_max be the lesser and greater of the two tilt variances. Then the probability of either signed turn lies in

    [F(β_max), F(β_min)],       F(β)=1−√(β/(β+σ²)).

Couple the two standardized tilt coordinates and compare their length to the isotropic cases at the two endpoints. In either isotropic case the three standard normal coordinates have uniform direction on the sphere. The absolute pole component of that unit direction is uniform on [0,1], giving F. Half this probability is for +2. The complement gives zero.

A mean shift of length m along one coordinate of variance v changes the probability of any event by at most m/√(2π v). Integrating the two one-dimensional densities on either side of their crossing at m/2 gives this by bounding the density by its maximum. Use the weaker bound m/(2√v) from π>2. At t≤1/64 predict a four-axis advantage greater than .05 in the limiting probability of correctly returning +2 on f₂, and a seven-axis advantage greater than .12 for correctly returning 0 on f₀. This covers nonzero margins of order 1/√N. It implies strict comparisons at all sufficiently large N for any such fixed t. It gives no starting index. For ε_N=o(1/√N), ε_N>0, the centered bounds themselves apply in the limit.

## Exact finite comparisons

Use N=12,24,48,96 with ε=1/64,1/4 on both families. Evaluate the full decision probabilities with rational arithmetic and signed square roots. These ε values are fixed for the finite tests. They do not depend on the convergence argument.

Record the pole sum P in units of 15/4. Group the tilted observations by e_j=(cos(2φ_j),sin(2φ_j)). Both designs give N/6 shots in each of three groups, which we may take at azimuths 0,2π/3,4π/3. The opposite partners on seven axes have the same outcome law because both fields are invariant under a half turn about z. Record group sums Z_j in units u=3/4 for four and u=15/4 for seven. With

    T=Σ Z_j² − Σ_{j<k} Z_j Z_k,

compare P² with 5T/9 for four axes or 12T for seven. Indeed the pole estimate is 2(15/4)P/N and the squared tilt length is 16u² T/(N² g²) with g as in 268. A strict excess gives 2 sign P. At equality retain the tie as a separate outcome.

Each group law is an exact convolution. On f₂ the signed outcome differences contain √5 or √3 from h, respectively for four or seven. On f₀ they contain h sin(2φ_j), so √15 or a rational. After summing the probabilities for a fixed T, the irrational parts cancel. For f₂ flipping the radical sends all Z_j to their negatives in distribution. For f₀ the two nontrivial azimuths exchange and the first has only rational probabilities. Pole probabilities are rational for both states. Use these cancellations as checks.

## Forecasts and rejection

1. Verify the single-shot variances, means and covariance table at D, and the shifted-Gaussian advantage bounds, with outward rounding at 2⁻⁸⁰ for square roots. For each tested family and ε check the shot probabilities sum to one and give the correct normalized current under the estimator. Check the predicted strict winding with its positive margin.
2. For ε=1/64 predict strictly higher signed success for four on f₂ and for seven on f₀ at **each** of the four budgets. As a control, test the same comparisons at ε=1/4. Expect at least one reversal on f₀ as the larger tilt signal outweighs the effect of fluctuations. Test whether counting ties separately can matter by requiring positive tie probability for at least one design and state. Also report whether the two inequalities at ε=1/64 would survive giving every tie to the losing design.
3. Save probability records in `bounds.csv`, margins and misses in `controls.csv`. Use two standard-library implementations with no inputs. Obtain the one-shot laws independently, and check counts by distinct aggregation methods. Use exact integer comparisons for the signs of the finite estimates and exact rational totals. Retain missed finite forecasts. A false geometric sign, invalid limit, or bad probability calculation withdraws its dependent results. A finite miss alone leaves the analytic limit to be assessed independently.
