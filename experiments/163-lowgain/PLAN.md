# 163 · Can weak binary kicks ever make a turn?

Take length 8π and damping γ = 1/2 as in [156](../156-persist/). Use the pulse shape and block setup of [160](../160-binary/), now allowing **all** cyclic arrangements of the occupied blocks with no touching. We predict that a low gain forces zero winding at every time once the blocks are sufficiently fine. The argument must be uniform over the arrangement, the number M of slots per block and all future times.

Here G is the raw multiplier in iG(bit × pulse − 1/9). The root mean square of this initial velocity is G √(466/6237). Thus a raw G = 2.2 differs substantially from a root mean square of 2.2. The earlier [133](../133-mesh/) used root mean square 2.235 with another length and damping. The result below gives no obstruction in that setting.

## A bound from dissipation before a zero

Use any smooth launch U(0) = 1 on this ring. The velocity need not be imaginary. Write w = U−1, K = ‖U_t‖², X = ‖U_x‖² with unnormalized spatial L². Let V(U) = (1−|U|²)²/4. The energy E = (K+X)/2 + ∫V satisfies E′ = −γK. We predict **no zeros** if E(0) ≤ 1.12. This exceeds the static barrier .939 from [156](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring). A sharper dynamical comparison uses how the kinetic energy starts to dissipate.

For the real inner product set Z = ⟨w,U_t⟩+γ‖w‖²/2. Integrating by parts gives

    Z′ = K−X + ⟨w,f(U)⟩,
    E = K−Z′/2 + ∫ (1−|U|²)|w|²/4 ≤ K−Z′/2 + ‖w‖²/4.

The second identity uses f(U)=(1−|U|²)U and |w|²=|U|²+1−2 Re U. Multiply by g(t) = 1−t/T on [0,T] and integrate. The Z′ term contributes −∫Z/(2T) ≤ 0 since Z(0)=0 and ∫Z = ‖w(T)‖²/2 + γ∫‖w‖²/2. By Cauchy–Schwarz ‖w(t)‖² ≤ t∫₀ᵀ K. Consequently

    T E(T)/2 ≤ ∫₀ᵀ g E ≤ (1+T²/24) ∫₀ᵀ K,
    E(T) ≤ E(0) / (1+γT/(2(1+T²/24))).

At T=.9 this puts E below .921.

While E(t) ≥ .921 one has t < .9 and

    ‖w(t)‖² ≤ .9(1.12−.921)/γ,    ‖w_x‖² ≤ 2.24.

Choose points of minimum and maximum |w|. The two arcs between them each contribute at least max |w|²−min |w|² to the total variation of |w|². By Cauchy–Schwarz this gives

    max |w|² ≤ ‖w‖²/(8π) + ‖w‖ ‖w_x‖ < .96².

Once E < .921, reaching radius .01 costs too much. In the radial bound of 156, allowing a minimum radius r ≤ .01 in place of zero loses at most √2 r from the integral, both with and without the retained potential floor. In the floor branch this follows by removing the initial part of the integral of the original square root, which is at most r before multiplication by √2. Thus such a minimum would cost more than .939−.015 > .921.

At all times some radius is below 1.2 since 8π(1.2²−1)²/4 > 1.12. Reaching 2 and returning from there would cost at least √2 times the integral of (s²−1) from 1.2 to 2 > 1.12. We have proved .01 < |U| < 2 throughout.

## How much energy remains after averaging?

Let N be divisible by nine, h = 8π/N, and let d = 2N/9 denote the number of occupied blocks. On block j of width h use the indicator bit b_j, extended as a piecewise constant function b(x). Assume b_j b_{j+1} = 0. Divide each block into M identical slots, all marked when b_j = 1, and give each marked slot the [160 quintic pulse](../160-binary/PLAN.md#from-marks-to-velocities). The full launch velocity is i v with v = G(b × pulse − 1/9).

First average b(x) over the centered interval of width 2h. The result p₀ takes values y_j/2 at block edges with y_j = b_{j−1}+b_j in {0,1}, and interpolates linearly between. Let R be the number of runs of ones in this cyclic y sequence. Equivalently, R counts the gaps strictly larger than two between successive marks on the **block** circle. Then

    mean p₀ = 2/9,
    mean p₀² = Σ_j (y_j² + y_j y_{j+1} + y_{j+1}²)/(12N)
             = 1/9 − R/(12N).

Next convolve with the positive unit-mass kernel 35(1−(x/h)²)³/(32h) on [−h,h], zero elsewhere and periodized. This yields a C² profile p with the same mean in the range [0,1/2]. Its mean square cannot increase by Cauchy–Schwarz. The smooth comparison U starts with velocity i V₀ where V₀=G(p/2−1/9). Hence

    E_U(0) = π G² (mean p² − 4/81)
           ≤ π G² (5/81 − R/(12N)).

In particular, G ≤ 2.2 already gives E_U(0) < .939 without using R. The dissipation argument extends the range to G ≤ 2.4. At G = 2.8 it predicts protection if every gap is at least three, using R=d. The fixed upper bound 22/7 for π is sufficient in all three.

## Transfer uniformly to the pulse launch

Predict that every arrangement with

    0 ≤ G ≤ 3,   (22/7) G²(5/81 − R/(12N)) ≤ 1.12,   N ≥ 2^224

keeps its original zero winding at every time for every M ≥ 1. The large explicit N is a sufficient bound, without a prediction of the least required size.

Set a = v−V₀. It has zero mean and |a| ≤ G by the common bounds on the two velocities. A primitive of v−G(b/2−1/9) vanishes at all slot boundaries and has magnitude at most Gh/2. The smooth p averages translates of b by at most 2h. Integrating any such difference of translates from 0 to x leaves only two endpoint contributions of length at most 2h each. Therefore

    ‖∫₀ˣ a‖∞ ≤ Gh/2 + (G/2)4h < 240/N.

Use [160's characteristic comparison](../160-binary/PLAN.md#the-discrepancy-seen-by-the-nonlinear-wave) on the fixed interval through T = 32. Put α = 1/4, e = u−U and q = exp(αt)e where u is the actual pulse launch. While |e| ≤ .01 both fields lie in the radius 2.01 disk. Bound the source of q by Λ|q| with Λ = α²+1+3(2.01)² < 16. It follows by the cone integral that

    ‖q‖∞ ≤ (240/N) cosh(4T) < 10⁻⁶.

Use exp(2/3) < 2, hence exp(128) < 2^192. This closes the assumption and excludes zeros through T.

At T, take the derivatives of the same integral along the two characteristics. Then

    |e_t ± e_x| ≤ exp(−8) (G + (α+16T)10⁻⁶) < .0011,

using exp(8) > 2900. Thus |e_t|²+|e_x|² < .0011². The difference of the squared field radii is less than 5 × 10⁻⁶. Applying the triangle inequality to the square root of the energy gives

    √E_u(T) ≤ √E_U(T) + √(4π (.0011² + (5 × 10⁻⁶)²/2))
             < .96 + .004.

The square is below .939. This excludes all future zeros. The argument uses no spatial derivative bound growing with N or M.

## Tests and possible failures

1. Verify the constants above with rational arithmetic. Use 3 < π < 22/7, the [147 integral](../147-continuum/check.py) for the upper bound, and finite exponential sums with a geometric remainder for upper estimates. Check the pulse and kernel integrals, the identity behind Z′ and the circular two-path inequality. Save the numerical comparisons in `bounds.csv`.
2. Compute the uniform upper energy for R/N = 0 as a limiting bound and R/N = 2/9 as a dispersed arrangement. Try raw G = 2.1, 2.2, 2.201, 2.235, 2.4, 2.41, 2.8, 2.9, 3 and 27. Include separate cases of root mean square 2.2 and 2.235 by using the exact conversion based on 466/6237. Test the static .939 bound and dynamical 1.12 bound separately. Predict that the static worst-case comparison fails by 2.201, the dynamical comparison fails by 2.41, and the dispersed dynamical comparison fails by 2.9. Both root mean square cases should exceed both budgets in both columns. Record also the energy of the actual pulse launch to distinguish it from the smoothed comparison. Save `gains.csv`. Failure to fit a budget makes no prediction of winding.
3. Enumerate all labeled binary block masks with d = 2N/9 non-touching marks at N = 9,18,27. Test the identity for mean p₀² directly. Count by R. Predict exactly

       (N/d) binomial(d,R) binomial(N−2d−1,R−1)

   masks. Indeed among d successive gaps at least two, choose R with positive excess and distribute the total excess N−2d. Choose the location of the first mark and divide by the number d of possible first marks. Thus at R = 1 the loss in mean square is only 1/(12N), and the uniform instantaneous estimate cannot be substantially improved by this particular averaging alone. Include the control mask of d consecutive ones at each size. Predict that it violates the .5 occupancy cap and that the energy of the first moving average at G=2.2 exceeds 1.12. Save `masks.csv`.

Check the tables independently. This is an analytic obstruction with finite arithmetic and counting controls. None of the enumerated N satisfies the very conservative size guarantee. No time-stepping simulation is involved.
