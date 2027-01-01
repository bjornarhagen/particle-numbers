# A product can remember its two inputs

Experimental · [Law](PACKET_SHEAR.md) · [Chaining](PACKET_CHAIN.md) · [Read the inputs](packet_views.py) · [Controls](packet_tilt.py)

**The product of zero and seven looks like zero to every later arithmetic gate. Its shape still records the seven.** The roles of the two inputs and even the last choice of brackets can be visible in the very packet whose ordinary value is the product.

## Three questions about one cloud

Take a positive unit receiving packet with horizontal and vertical averages zero. Its horizontal variance must be positive. Label the original internal coordinates u₀,v₀. A complete horizontal crossing followed by a complete shear gives

    u=u₀+a,      v=v₀+b(u₀+a).

Average over the whole cloud, including the longitudinal position. Its horizontal mean is a. Its vertical mean is ab. Its tilt, measured by Cov(u,v)/Var(u), is the old tilt plus b. A fixed blank with zero initial tilt gives the following three views.

| Last operation | Horizontal mean | Tilt | Vertical mean |
|---|---:|---:|---:|
| 0 × 7 | 0 | 7 | 0 |
| 7 × 0 | 7 | 0 | 0 |
| 2 × 3 | 2 | 3 | 6 |
| 3 × 2 | 3 | 2 | 6 |
| (2 × 3) × 4 | 6 | 4 | 24 |
| 2 × (3 × 4) | 2 | 12 | 24 |

Covariance here needs several moments and a known calibration. If the original tilt is unknown it is indistinguishable from a change in b by this rule. If all the original horizontal mass sits at one point, tilt cannot be measured. The blank supplies an extended reference.

The verifier recovers all 361 pairs of signed thirds. It uses centers of point lobes. For smooth lobes one must include their internal variance and covariance. The formula applies to the full continuous density as well, by centering the two coordinate identities above.

## Which views survive every arithmetic operation?

Use a fixed receiving blank for each operation, take complete separated crossings, and compare the finished new packets in their moving coordinates. For any two drivers x and y with P(x)=P(y), adding the same packet z to either produces the identical new packet. It is the fixed blank shifted by P(x)+P(z). This also holds with multiplication in each input role. An ordinary vertical copy erases the distinction on that output track. The original packets still exist, so that is no physical erasure of the whole system.

Suppose a single real-valued function T of a finished packet respects addition and multiplication for every preparation, without any regularity assumption. From the identical sums,

    T(x)+T(z) = T(y)+T(z).

Cancellation forces T to depend only on P. Conversely all real P occur, for example by a vertical shift. Hence T=t∘P for a function t on the reals preserving sums and products. Either t is zero, or t(1)=1 by multiplicativity. In the second case t fixes the rationals, sends positive numbers to positive numbers by squares and inverses, and is increasing by additivity. Squeezing between rational bounds gives t(r)=r for every real r.

So P is the unique nonzero real arithmetic view in this model. A separate finite search tests small linear combinations of the three displayed views on product inputs. It is only a control for the general argument.

This conclusion uses every real input, the fixed fresh blank and access only to each finished output. With extra interactions that actually use tilt, or with a view of all tracks at once, the argument needs to be reconsidered. A shape can carry useful information that no later gate asks for.
