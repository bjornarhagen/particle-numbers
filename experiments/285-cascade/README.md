# 285 · The difference appears when the photons stay paired

**Either photon alone can miss two turns.** Consider the ideal spinless electric-dipole cascade 3d → 2p → 1s, with photons labelled by their lines. On the unit sphere take either of these initial d waves,

    f₊=(x+i y)²+√2 z(x−i y),     f₋=(x+i y)²−√2 z(x−i y).

Choose the great circle x=z. Start at (1,0,1)/√2 and move toward (0,1,0). The first wave winds twice forward and the second makes no net turn. On either arc away from the two points x=z=0, divide the wave by x² and put t=y/x. With q=±√2 the result is

    1+q−t²+i(2−q)t.

At y=0 the two real values have opposite signs. At x=z=0 both original waves equal −1. Only the first ellipse encloses zero.

Write f=rᵀA r with A symmetric and trace zero. If we discard the second photon, the distribution of the first depends only on AA† divided by its trace. The same applies on exchanging the labels. Both states give **the same matrix**, even for complex polarization tests. The [angular integrals](PLAN.md#the-angular-model) show why. Ignoring one partner sums over its three possible intermediate contributions. A phase shift between contributions can disappear from that sum.

Conditioning on the partner direction can reveal the difference. Take the first photon along z and the second along (1,0,1)/√2. Among such pairs, the probability for the first to pass an x polarizer is **1/2−q/7**, about 30% or 70%. We did not need the second polarization in that comparison.

## Two settings give the signed answer

Assume the initial wave is a pure d state and has no zero on the chosen great circle. In the coherent model let both labelled photons travel along its normal. Measure both members of each pair with orthogonal polarization analyzers.

1. Give the first arm the linear labels X,Y in the circle's plane. Give the second arm the circular labels (X±iY)/√2. Orient X,Y so their cross product is the chosen normal.
2. Repeat after rotating the linear pair by 45°. Keep the circular labels unchanged.
3. For each linear label subtract the joint probability with the minus label from that with plus. Use the same units for all four differences.

These differences sample the phase current at 0°, 90°, 45°, 135°. The current has the form A₀+B cos(2θ)+C sin(2θ). The average of the first two differences gives A₀, half their difference gives B, and half the difference of the last two gives C. If |A₀|>√(B²+C²), the wave makes two turns with the sign of A₀. Otherwise it makes none under the zero-free assumption.

Either calibrated joint densities or probabilities conditional on both directions work. In the [finite-cone estimate](PLAN.md#a-finite-angular-margin), common apertures of half angle 1/512 radian preserve both answers for f₊ and f₋. The estimate is inconclusive at 1/128. It assumes transported analyzers and matched collection on both settings. No rate or sample size is inferred.

**One such pair of analyzer bases cannot guarantee even the magnitude.** This remains true with any two orthonormal polarization labels per arm at those same directions. In an elliptic basis the two first-arm outcomes can select different pieces of the wave. Their relative phase is hidden. The [construction](PLAN.md#can-one-setting-suffice) covers linear and circular special cases too. No minimum is claimed for more general measurements.

With real analyzers alone, conjugating the wave leaves every power unchanged and reverses the sign. Three real settings still give the magnitude. An extra normalization issue appears when the two analyzers stay parallel. Their equal-label power follows the density around the circle. In absolute units even a constant wave on the circle and exp(2iθ) can match. Dividing by the total in those directions adds a constraint. In those conditional units five equally spaced [parallel readings](PLAN.md#which-real-readings-suffice) give the magnitude.

## Losing the intermediate phase

Suppose a record of the intermediate p state destroys coherence among the three paths. In a circular p basis about z the f₊, f₋ pair then gives identical **joint** readings everywhere. In a circular p basis around the chosen target normal, the specified circular second analyzer already selects an individual path. The same two settings still work. Interchanging the arms can break that guarantee.

This is an angular model. [NIST](https://physics.nist.gov/Pubs/AtSpec/node17.html) gives the electric-dipole selection rules. [Chluba and Sunyaev, §3.2](https://www.aanda.org/articles/aa/pdf/2008/12/aa7921-07.pdf#page=5) discuss the 2p cascade in hydrogen and interference with nonresonant terms. The calculations here omit competing amplitudes, frequency dependence, spin and external fields.

## Checks

Run `python run.py 285` and `python -B experiments/285-cascade/check.py --details`. All [23 state cases](states.csv) and [27 controls](controls.csv) passed. The driver counts signed crossings in a coordinate chart. The independent checker uses an ellipse test and integration on a 14-point sphere rule. Its first run stopped on a polarization normalization error. It had treated raw X and Y as having squared length two, like the unscaled diagonals. The corrected path check uses squared length one for X,Y and two for the diagonals. The forecasts and saved powers were unchanged.

The columns T,A,B,C store the unnormalized total and the three current coefficients. Pairs of numbers represent p+q√d in the order p,q. Divide each field by L to get the calibrated units of the [plan](PLAN.md), or divide A,B,C by T to work in conditional units. Each `cone` control records whether the bound certified the winding. A zero there was expected at 1/128.
