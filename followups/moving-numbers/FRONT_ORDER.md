# A partial overlap can disguise the product

Experimental · [Front equation](EDGE_PAIR.md) · [Critical reader](FULL_FRONT.md) · [Reordering](front_order.py) · [Simultaneous motion](order_field.py)

**A perfectly measured front can represent two different positive products if the order of the inputs is unknown.** Two coincident equal pulses with normalized product 0.25 give exactly the same vector as a different ordered pair with product about 0.12804. One can bound the damage if the amount of overlap is controlled.

## A collision with all channels present

Work in the signed coordinates Zᵢ=(−1)ⁱJᵢ. The front starts at (1,0,0). Let A rotate the first two coordinates and B the last two, in each case taking the first axis of the plane toward the second. Let a,b be the signed angular rates as functions of z. They are the two incoming profiles times the common coupling δ. The [front equation](EDGE_PAIR.md) remains Z′=(aA+bB)Z even if the pulses overlap.

Choose coincident identical nonnegative rates with total angle t each, 0<t≤π/4. Put r=√2 t. The generator is now a scalar times A+B. Integrating, or differentiating the following expression as a function of accumulated t, gives

    Z₀=(1+cos r)/2,     Z₁=sin r/√2,     Z₂=(1−cos r)/2.

The same vector comes from ordered pulses with angles α=arccos Z₀, β=atan2(Z₂,Z₁). Both are strictly between zero and t. Indeed sin(α/2)=sin(r/2)/√2 < sin(t/2) by the decreasing sine-to-argument ratio. Also tan β=tan(r/2)/√2<tan t. Thus αβ<t². Both preparations are possible by scaling the same [unit-slot pulses](FRONT_STRIP.md) and changing their timing. With t=π/4 the ordinary normalized inputs were both 1/2.

## How much order did we lose?

Let Q be the absolute angular weight of encounters in the wrong order,

    Q = ∫ |a(z)| (∫_{y<z} |b(y)| dy) dz.

The Euclidean distance of the actual final vector from the one obtained with all A before all B is at most Q. For a finite list of pure rotations, sort adjacent out-of-order pairs. Interchanging angles p,q costs at most |pq| ‖AB−BA‖=|pq|. To see this, first commute A through exp(qB) by integrating the conjugated bracket over q. Then commute exp(pA) through exp(qB) by a second integration over p. Multiplication by orthogonal matrices preserves operator norm. Here the bracket is a plane rotation generator of norm one. The sum over swaps counts each inversion exactly once.

For continuous bounded rates subdivide the slots and replace each small evolution by its two successive rotations with the integrated angles on that cell. The local error is quadratic in the integrated absolute rate on the cell by expansion of the evolution and exponential series. The sum tends to zero with mesh size. Absolute sums over inverted cell pairs are bounded by Q, and the sorted result has exactly the original total angles. This proves the estimate. For small coincident pulses Q=t²/2 and the final coordinate differs from the ordered one by t²/2+O(t⁴), so the leading constant cannot be reduced.

With the same quarter-turn range and L=2, an extension of the [full reader](QUARTER_GAIN.md) with gain one converts this into a product error bound Q. Equivalently, when the perturbed vector stays on the allowed hemisphere, apply the ordinary full reader directly. The bound requires a control on the timing of the inputs, independent of the final measurement precision.

The first check sorts 4,096 signed words. A separate integration rotates about the simultaneous instantaneous axis on a fine grid. Delaying the second of two equal unit-slot pulses by half a slot reduced vector error from about 0.260 to 0.0136. The corresponding bounds were 0.308 and 0.0182. Complete separation removed the error up to numerical integration precision.
