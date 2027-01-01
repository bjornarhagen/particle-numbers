# The value can come back before the clock does

Experimental · [Orbit](RETURN_ORBIT.md) · [Margins](RETURN_MARGIN.md) · [Phase test](return_clock.py) · [Bounds](clock_margin.py)

**A small frequency mismatch can eventually make the output report a clean zero for 2 × 3.** The internal calculation and its reversal can both be exact. The port has arrived at a time when the working value is zero.

## A finite guarantee

Use point work tracks with the [original well centers](RETURN_ORBIT.md). Keep amplitude H by matching the launch speed to each frequency. Let the path on track i be σᵢ(H sin((1+ρᵢ)t/H)−τᵢ). The nominal period is 2πH. For the first N periods require

    |ρᵢ| ≤ 1/(4πHN).

Over the entire interval the position differs from the nominal path by at most H|ρᵢ|t/H≤1/2. The [contact bands](RETURN_MARGIN.md) therefore remain disjoint on every shared track. At the two ends of the band the oriented separation has reached the respective edges of the kernel support. A relative trajectory can wiggle inside a band. The integral of k(r) dr still depends only on its endpoints, since k has a primitive. There is no need for a constant relative speed. The same comparison applies to a centered output port crossing near the peak of each nominal cycle. Use independent straight output tracks with speed two. Each crosses the final work track only once.

Thus the internal values are restored at each nominal period and each copy carries the intended answer. The actual positions and velocities need not have returned to their initial values at that time. Initial position error, finite width and speed spread would have to share the same half-unit budget. The guarantee is sufficient and can be conservative.

## A late false zero

For the single product use H=20 and the original three tracks. Use only one output, after k nominal periods, so there are no earlier ports disturbing the state. In clock units θ=t/H, the nominal crossing center is θ₀=2πk+π/2. Slow all the work tracks by the same factor

    r = 2πk / (2πk+π/2+1/2).

The signed separation of the final work track from the output is H(sin(rθ)−1+2(θ−θ₀)). It is strictly increasing. At θ=θ₀+1/2 it vanishes and the work oscillator has just completed exactly k real cycles. Over the entire kernel of half-width 1/2 the actual phase differs from 2πk by at most 1/(2H), since the separation derivative is at least H. Hence the work coordinate H sin(rθ) has magnitude at most 1/2, far below the first product encounter, near eight. The copy reads the restored blank.

The same common frequency error leaves work encounters in the right order in their own time. An observer receiving only the outgoing centered blank shifted by zero cannot distinguish this result from a genuine zero product. The example does not require a missing packet. At k=1,000 the relative frequency shortfall is about 0.00032947. At k=1,000,000 it is about 0.00000032958.

The tests locate the ends of the wrong copy window, check 40 nominal copy windows and sample 64,000 band boundaries at the end of various certified runs. The linear accumulation follows from integrating the frequency mismatch.
