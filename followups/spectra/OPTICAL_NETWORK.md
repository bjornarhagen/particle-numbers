# Can one set of levels explain every transition?

Experimental · [Repeated-edge trap](OPTICAL_RECTANGLE.md) · [Verifier](optical_network.py) · [Control](optical_network_check.py)

Picture each level as a point and every transition as an arrow between two points. We know only the differences along the arrows. A tree has no consistency check because we can assign each new point a value as we visit it. Closing a loop creates a test. With an unknown common offset, **two different loops may also need to agree on that offset**.

Reconstructing levels from spectroscopic networks has an established literature, including [Furtenbacher and Császár on MARVEL](https://csaszar.chem.elte.hu/main_index_files/2012_Furtenbacher_JQSRT.113.929_MARVEL2.pdf). The calculation here is a small deterministic example using independent wavelength boxes and one additive wavenumber offset. It has no treatment of experimental covariances or assignment uncertainties.

## A formula for the whole network

Take one positive measured wavenumber yᵢⱼ per edge in a finite simple graph. Allow each true wavelength to be within a fraction η < 1 of its observation. Thus the true reading, multiplied by 1−η², lies in [(1−η)y,(1+η)y]. Absorb that common factor into the level values f and unknown offset b. A positive common gain also disappears into f. We require

    |yᵢⱼ − (fᵢ−fⱼ) − b| ≤ η yᵢⱼ.

There is no additional physical ordering constraint on the f values. Walk around a simple cycle C. Use sign + along a recorded orientation and − against it. Let X be the signed sum of readings, k the signed sum of unit steps and R the unsigned sum of readings. Summing cancels all levels. We need

    |X − kb| ≤ η R.

* For k = 0 the cycle requires η ≥ |X|/R.
* Otherwise it allows the offset in the interval centered at X/k with radius η R/|k|.

For each pair of intervals with centers a,c and radius factors r,t require η ≥ |a−c|/(r+t). The largest of these bounds, the balanced-cycle bounds and zero gives the minimum tolerance if below one. At the minimum choose the greatest lower endpoint, or zero when there is no interval. This b uses the rescaled units above.

## Why this suffices even with shared edges

For fixed b, the edge boxes give upper bounds on differences in both directions. Assign those bounds to the corresponding directed edges. A feasible assignment forbids a cycle with negative total bound. Conversely, if there is no such cycle, add a zero-cost source to all vertices. Shortest-path distances satisfy every bound by the triangle inequality. This is the standard [difference constraints argument](https://ocw.mit.edu/courses/6-046j-design-and-analysis-of-algorithms-spring-2015/312f4a419009b58f8147b75975db4347_MIT6_046JS15_lec11.pdf).

A negative closed walk would contain a negative simple cycle. The two-edge return on a single measurement is always nonnegative. All longer cycles in both directions are exactly the inequalities above. This is why testing only a convenient set of triangles separately can fail at nonzero tolerance. The verifier enumerates simple cycles on tiny examples. The control checks 205 five-vertex graphs against direct relaxation of the inequalities.

## The changes that remain invisible

With exact readings, adding any differences gᵢ−gⱼ plus a common constant simply changes the fitted levels and offset. Conversely subtracting any two exact fits gives precisely this form. A new edge can rule out some hidden mechanisms. No amount of consistency checking with these freely fitted levels can distinguish every mechanism.

The example and checks are synthetic. Enumerating all simple cycles can be expensive and is intended only for these small networks.
