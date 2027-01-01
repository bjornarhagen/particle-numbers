# A cost of exact multiplication by motion

Experimental · [Transport model](PACKET_SHEAR.md) · [Interpolation bound](generator_bound.py) · [Controls](rotation_control.py) · [Grid](GRID_PACKET.md)

**A fixed number of norm-preserving rotations driven by ordinary pulse areas cannot give their exact product by a fixed linear reading on any open rectangle.** This remains true with infinitely many coordinates if the operators generating the rotations are bounded. A smooth cloud moving through continuous space avoids that last condition.

## Which devices are covered?

Start with a fixed vector z. Apply finitely many maps exp((αᵢa+βᵢb+γᵢ)Aᵢ), where Aᵢ is a fixed bounded skew-adjoint operator and a,b are the signed areas. Read with a fixed bounded linear functional ℓ. Fixed rotations between stages are allowed. The gain budget G is ‖z‖ ‖ℓ‖. Each exponential is norm preserving for real arguments. The reading never exceeds G in magnitude.

Fix a nonzero b in the proposed rectangle. The reading as a function of a extends to an entire function by the operator exponential series. Agreement with ab on an interval forces agreement everywhere, contradicting the real bound. This argument also excludes any nonconstant polynomial by restriction to a suitable line.

## A finite error floor

Take b=1 and −1≤a≤1. Put Ω=Σ|αᵢ| ‖Aᵢ‖. By the product rule and the multinomial formula the nth real derivative has magnitude at most G Ωⁿ. Interpolate the error reading(a)−a at n≥2 distinct nodes uᵢ in the interval and evaluate the interpolating polynomial at x=G+1. There the true error has magnitude at least one. The real interpolation remainder and the triangle inequality give

    maximum error on [−1,1] ≥ (1 − G Ωⁿ ∏(x−uᵢ)/n!) / Σ |Lᵢ(x)|,

where Lᵢ are the Lagrange basis polynomials. For fixed budgets the numerator eventually becomes positive since ∏(x−uᵢ)≤(G+2)ⁿ. Even increasing the dimension cannot remove this floor while keeping both budgets fixed. With unit gain and rate, four equally spaced nodes give a lower bound above 0.0177. These bounds can be very small.

## Ways to change the budget or the task

* Two rotations can give k² sin(a/k) sin(b/k) with gain k². On the unit square the error is at most 1/(3k²) by the cubic sine remainder. Replacing the two angles by arcsin(a), arcsin(b) gives an exact result there but supplies a nonlinear preparation.
* Three ordinary coordinates (mass,U,P) suffice to implement U←U+a mass followed by P←P+bU. Starting at (1,0,0) gives the exact product. This register changes its Euclidean norm. The cloud model has exactly this small description for its visible moments.
* In a periodic square one can translate and shear a smooth compact cloud inside a patch, with no boundary crossings over a specified range. Choose a smooth periodic shear speed equal to u on the patch and a smooth observation weight equal to v there. The observation is bounded on L² and the flow preserves that norm. But translations have an unbounded generator. On a circle of length 2π, the derivative of the kth Fourier mode has norm k times the original norm. Compare the [translation example in Engel and Nagel](https://www.math.uni-tuebingen.de/de/forschung/agfa/members/engel-nagel_one-parameter-semigroups.pdf#page=82). On the entire plane even the first-moment readout lacks a uniform L² bound.

The theorem assumes a specific input law, fixed linear reading and exactness for a continuum of real values. Finite alphabets, arbitrary nonlinear feedback and general physical devices are outside its scope.
