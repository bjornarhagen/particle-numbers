# Keeping the shape or keeping the answer on a grid

Experimental · [Packet](PACKET_SHEAR.md) · [Bound](GENERATOR.md) · [Spectral test](grid_packet.py) · [Positive interpolation](deposit_check.py)

**Two ways to simulate the same motion conserve different things.** A grid can preserve a cloud's squared norm to machine precision and give the wrong number. Another method can lose half that norm and give exactly the right first moment.

## A periodic density

Represent the entire internal plane of the receiving packet on an odd square grid in [−8,8)². The longitudinal crossings are integrated along their characteristics. The code takes the strengths of the successive lobes as its inputs. It independently computes the motion of the internal density. It does not simulate the propagation along x.

Translate in u by shifting each column in Fourier space. Then translate each row in v by b times that row's u. The complex factors have modulus one and preserve the constant mode. This preserves total mass and discrete squared norm. A Fourier shift need not keep every entry nonnegative. Odd grids avoid a single unpaired nonzero frequency. Read the final density by its vertical first moment, including any small negative samples.

| Sites per axis | Largest absolute product error |
|---:|---:|
| 17 | 1.17 |
| 33 | 0.0508 |
| 65 | 0.00772 |
| 129 | 0.0000802 |
| 257 | 0.00000403 |
| 513 | 0.000000112 |

The maximum covers three different centered smooth shapes, four input pairs including negative and zero products, and a check that splitting a driver into opposing lobes gives the same sampled field within 10⁻¹². Each in-range final shape lies inside the square in the continuum. These are numerical results on twelve preparations.

A small centered cloud of half-width 1/2 driven by 3 and 3.5 should end at 10.5. It lies entirely above 8 and reappears at the bottom. The 513-grid result is about −5.500001. Increasing the resolution converges toward the wrong ordinary value for that box.

## An exact first moment with a changed shape

On integer sites, send each translated mass to its two nearest bracketing sites with linear weights. For a position n+r with 0≤r<1 put fractions 1−r and r at n and n+1. This preserves both mass and the desired mean. The same splitting works for a shear because the average of b times u is b times the average u. Each step therefore gives exactly the continuum first moment whenever no mass is clipped. The rational check tests 441 pairs.

A unit point shifted by half a site has squared norm 1/2. Shifting it back leaves three sites with masses 1/4,1/2,1/4. The method has lost reversibility. Input-dependent splitting requires continuous weights and additional arithmetic. It falls outside the [rotation bound](GENERATOR.md).

There is a practical choice here. If a calculation only needs the first moment, the three-coordinate update is simpler still. If another view of the same object matters, matching that one number is too weak a test.
