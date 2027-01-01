# One extra reading changes the noise law

Experimental · [Chain](EDGE_MINIMUM.md) · [Tuning](FRONT_TUNING.md) · [Full vector](full_front.py) · [Hidden directions](hidden_axis.py)

**At the single setting δ=π/2 the full front works for every chain length. Removing any one dimension of linear observation costs at least a square root in error.** At eight inputs all nine velocities together have a worst-case Euclidean gain between 1.80 and 2.00. With eight linear readings no finite gain suffices at this setting, though the last eight still recover the exact noiseless answer.

The hypotheses are those of the [one-sided front](EDGE_PAIR.md), with angles θᵢ=δMᵢ, ordinary real areas of magnitude at most one and no common bound on their slopes. Write Zᵢ=(−1)ⁱJᵢ. Allow limiting areas by continuity. A claimed uniform error inequality on smooth preparations must extend to the closure, since smooth pulses can approach both signs of area one.

## The hemisphere and its ordinary reading

Here the front reaches the entire unit hemisphere Z₀≥0. The magnitude of θᵢ is the polar angle between the absolute coordinate |Zᵢ₋₁| and the length of the remaining tail starting at i. If that tail vanishes, later angles are immaterial. The sign of each nonzero prefix of sines can be chosen by the sign of its last input given the preceding signs. Thus every admissible vector is reached, including by limits at coordinate zeros.

The product P has the sign of Z_L and magnitude equal to the product of the L angular magnitudes divided by δ^L. Return zero at Z_L=0. Since |M|≤|sin(δM)|≤δ|M|,

    |Z_L|/δ^L ≤ |P| ≤ |Z_L|.

For opposite signs of the answers this bounds their difference by the distance between just the final coordinates. For equal signs fold all coordinates to magnitudes, decreasing distance. The shortest spherical arc between positive unit vectors stays positive. In angular coordinates the tangent lengths per unit area are δ times the preceding sine products, including the empty product one. They are mutually orthogonal. Each component of the spherical product gradient in this frame has magnitude at most 1/δ by the displayed sine inequality. Thus its norm is at most √L/δ. Integrate along the arc and take limits at the boundary. The angle is at most π/2, so arc length is at most π/(2√2) times chord. Together these give an upper bound max(1,√(L/2)).

The opposite terminal poles give gain one. Moving all areas from one to 1−t gives product change Lt+O(t²), with chord δ√L t+O(t²). Thus the optimal full-vector gain is at least max(1,2√L/π). These bounds agree for lengths one and two. A [sharper arc estimate](QUARTER_GAIN.md) proves that the lower bound is exact for every length. They apply to differences of ideal records. A real-valued Lipschitz extension to off-model data exists by the [same infimum construction](CARRIER_PAIRS.md).

## Why every missing linear direction hurts

Let A be any fixed linear sensor with a unit vector k in its kernel. For a unit w perpendicular to k, follow z(t)=w cos t + k sin t. Then A sees only the factor cos t, an O(t²) change.

* If k_L=0 take w to be the last coordinate vector. Choose the sign of k so that k₀≥0. Every angular magnitude is now near π/2. The ith deficit from π/2 is |kᵢ₋₁| t+O(t²), since the corresponding tail length tends to one. The product drops by a nonzero linear term.
* If k_L≠0 and L≥2, take w perpendicular to k in the plane Z_L=0. Such a unit vector exists by dimension. Choose the signs of w and k to put both initial coordinates at least zero. Now |P(z(t))|≥|k_L sin t|/δ^L while P(w)=0.
* For L=1 and k₁≠0 choose the perpendicular w with w₀>0. Both z(t) and z(−t) are in the hemisphere for small t. Their signed areas differ and the readings agree.

Thus no uniform bound of the form C times the measurement error raised to any exponent above 1/2 can work with a missing direction. The last L coordinates attain exponent 1/2. Restore the first by the nonnegative square root of one minus the observed squared norm. Two ideal trailing records at distance η give first coordinates differing by at most √(2η), and the full-vector bound applies. In particular exact information and stable information have different minimum dimensions at this setting.

## Overshooting the setting

For any δ just above π/2 take two angles a,b with 0<a<π/2 and π/2<b<δ. Replace them by −a,b−π. Both input pairs stay in range and give exactly the same vector, since both the sine and cosine of the second angle reverse sign. The products differ. The same failure persists with additional identical nonzero factors. The full-vector setting is therefore a boundary for unrestricted signed inputs of length at least two.

The numerical checks cover 2,500 pairs, 266 lost directions, an explicit overdrive collision and the approach to the gain lower bound. This idealized boundary assumes equal propagation speed, separated slots, exact coupling and an observer of jump limits. Stability against velocity errors alone does not ensure stability against those physical changes.
