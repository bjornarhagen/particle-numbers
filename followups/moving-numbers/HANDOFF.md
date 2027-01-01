# Can a collision answer enter another operation on its own?

Experimental · [Complete evolution](handoff.py) · [Independent graph](flat_graph.py) · [Two readings](BANDS.md)

**Yes, for one designed connection.** Two packets meet on the original path. Their motion pushes on lines of masses. Farther down those lines a third input interacts with the record of the first encounter. A fixed linear reading of one later position snapshot gives the coefficients of ABC. No one measures or relaunches AB.

The third input uses a different format. This device has extra masses, two calibrated scales and an externally chosen observation time. Each pair of connected masses gives equal and opposite impulses. Every link is present throughout the run. This is a discrete construction, with no claim of continuous operation or efficiency.

## Follow the signal

1. Send A and B using the [independent polynomial launches](POLYNOMIAL.md). On observed site i the unperturbed position is M zᵢ(t) with M=8080 and zᵢ an integer.
2. Instead of one [probe](PROBES.md), attach the free ends of **two** identical [linear paths](STRING.md) to each site. The active line and comparison line initially receive the same impulses. In their common units they carry uᵢ(t)=Σ_{n<t−s}zᵢ(n) to a tap s steps away.
3. The third sender prepares four linear paths. At their centers they will supply c, −c, 0, 0 in a fixed sequence of slots, with c equal to 0 or 1. Link each active tap to the first two centers and each comparison tap to the last two. No control signal is applied after launch.
4. At the tap the nonlinear interaction uses g(v)=4v+v³. The difference in impulse between active and comparison is

       g(c−u)+g(−c−u)−2g(−u) = −6u c² = −6u c.

   The product with c uses the binary slot convention. Doubling the input amplitude multiplies this effect by four.
5. The difference travels farther down the two paths. A difference of positions two sites apart isolates a single impulse. Use the same spatial differences across i as in the first probe. They cancel the common pulse count. Add the slots for each exponent to form the coefficient list.

For A=2+x, B=1+2x and C=2+x the first product is 2+5x+2x². At the final time the raw coefficients are 48, 144, 108, 24. The fixed gain is 12, so the result is 4+12x+9x²+2x³. The independent graph replay evolves 705 unit masses for 32 ticks, verifies every slot before summation, and undoes the updates exactly.

## Scale and timing for a finite machine

Let all degrees be at most d. Bound each of the first two pulse counts by K≥1 and each coefficient of the third input by K. Use K consecutive slots per exponent, starting with as many ones as that coefficient. Define

    S = (d+1)K,    s = S+1,     N = 2d+3
    f = 4d+2K+8+s,              T = f+S+1
    B = 1+4KT(T+1),             H = KT+1
    P = 1+2T(N+2)g(H).

Use a path of half-width T+2d+5, 2N lines of length T+3 for the detector pairs at sites −1 through 2d+1, and four carrier lines with half-width T+2. Prepare the sequence on the carrier to move left one site per tick, reaching the center in slots f through f+S−1. For example, put the first symbol at coordinate f on the current row and f+1 on the previous row. Free ends cannot disturb the calculation in time. The carrier-center history is protected by its backward cone.

Use units of 1/(BP) for positions and impulses. Call a path position X, line position U and carrier position Y in those integer units. Apply the original path force to the distance in physical units, then multiply by BP. Each linear link applies the integer distance directly. Each detector endpoint receives

    P nearest((X−U₀)/(MBP)).

Each detector tap receives from a carrier center

    g(nearest((Y−Uₛ)/P)).

Clip the rounded argument to ±H. On these integer arguments g is exactly the [bounded cubic](bounded.py) evaluated at 24 times the argument with scale 24 and cap H. Use ties away from zero. In every case the other end receives the opposite impulse. All impulses precede the drift.

### Why mutual disturbances stay below the thresholds

First prescribe the ideal endpoint and tap impulses and solve the remaining path and linear equations. Check that this proposed motion generates exactly the prescribed impulses. Uniqueness then gives the actual motion.

* On the arithmetic path the two endpoint reactions together introduce at most 2K/B of extra acceleration per attached mass in physical units. Through T ticks this perturbs its position by at most KT(T+1)/B < 1/4. Using the original forces in the candidate remains valid. A zero gap stays inside the dead zone, and a nonzero gap remains saturated. Work on the infinite path and restrict to the taps' backward cones.
* Without nonlinear taps, each detector position is P times a sum of at most T integers of magnitude at most K. Carrier centers have magnitude at most P. The proposed tap forces are thus within g(H) per edge.
* A unit impulse inside a linear path, with no far-end return, gives at most one position unit anywhere. On the infinite line its response is one inside the light cone on one parity and zero elsewhere, as direct substitution shows. The near free end adds an image at the opposite parity. The two contributions never coincide. For these lengths the far end cannot reflect a tap impulse to the tap or either observation region in time. At the far end itself the same bound follows by reflection. For T ticks on a line longer than T at most two neighboring images can contribute, on opposite parities.
* Hence a detector line changes by at most 2Tg(H) units and a carrier center by at most NTg(H) units from the nonlinear taps. Their difference changes by less than P/2. Rounding recovers the intended argument. At the endpoint, even the full detector displacement is at most (KT+1)/B in physical units. Combined with path recoil this is much less than M/2. It still sends P zᵢ at each tick.

The two detector lines can each have large common disturbances. Their **difference** starts only at the first nonzero carrier symbol. For a slot j from 0 to S−1, set r=S−j. At time T take

    Dᵢⱼ = (Uactive − Ucomparison) at s+r
          − (Uactive − Ucomparison) at s+r+2.

The first impulse reaches distance r after r+1 updates. Earlier impulses on that parity occur in both terms and cancel. The earliest reflected difference would need more than S+1 updates. Therefore Dᵢⱼ=−6uᵢ(f+j)cⱼ. The total shift f−s includes the complete encounter. The [gap identity](POLYNOMIAL.md) now gives

    (D₀ⱼ−D₋₁ⱼ) − (Dᵢ₊₁,ⱼ−Dᵢⱼ) = 12 [xⁱ](AB) cⱼ.

Add each contribution to coefficient i+floor(j/K). The observer uses fixed linear weights. The timing and wiring encode the operations and the indexing.

## Controls and costs

Changing the path to a linear force or removing the cubic term at the taps gives zero in the example. Advancing the third sequence and its reading by twelve ticks on the same apparatus instead gives −6, 36, 0, 18 in raw units. The graph check uses a flat list of undirected edges without the staged computation. Both checks use exact integers. They are independent implementations within the same research effort.

In the 705-mass example B=12673 and P=409051329. A raw unit is one part in more than five trillion of an original position unit. These are sufficient margins for the proof. The carrier centers have degree growing with d. They are local in the connection graph, without a promised low-dimensional layout. Preparing the third input uses unary slots. The recorded waveform has a different structure from either incoming packet. This result establishes a particular handoff. It leaves the question of using a common representation open.
