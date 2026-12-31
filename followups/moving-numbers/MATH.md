# Why these pulses work

**Ongoing experiment** · [Worked example](README.md) · [Sources](../../SOURCES.md#moving-numbers)

## The two observations

For a pair a=(a₀,a₁), write S(a)=a₀+a₁ and D(a)=a₀−a₁. Use ordinary componentwise addition and two-cell cyclic convolution

    a*b = (a₀b₀ + a₁b₁, a₀b₁ + a₁b₀).

Expanding gives S(a*b)=S(a)S(b) and D(a*b)=D(a)D(b). Both readings also preserve addition. This is the familiar two-point Fourier transform. Given S and D, the cells are (S+D)/2 and (S−D)/2. For integer cells the two readings have the same parity.

Any expression made from these operations with fixed constants has the same sum when we replace an input by a pair with the same sum. The difference can change. This algebra alone says nothing about whether moving sites can carry out the expression.

## A local rule and its timing

At tick zero every position is zero. For initial increment vᵢ put xᵢ[−1]=−vᵢ. Only inputs and references have nonzero increments. Set f(z)=z+z³/4. On an undirected graph use

    xᵢ[n+1] = 2xᵢ[n] − xᵢ[n−1] + (1/6) Σⱼ f(xⱼ[n]−xᵢ[n]).

Every link conserves the sum of increments because f is odd. This synchronous rule defines the model. Changing the step changes the operation. No continuous trajectory is asserted to give these readings.

Assign the inputs to layer 1. Every link joins consecutive layers. Induction gives zero position at every site before its layer number. On that numbered tick for layers after the first, both previous positions and the positions of later neighbors in the preceding snapshot are zero. The first reading is exactly one sixth of the sum of f applied to the preceding layer's first readings. Feedback and motion after first arrival cannot overtake the first signal. A zero reading also has a scheduled tick.

The program uses this observation for a check. Its full update receives only initial increments, edges, force parameters and the tick count. Each link is used in both directions.

## One interface for every cell

Represent A by 16 copies each of A and −A and two copies each of 2A and −2A. For one positive copy at a new site, take eight neighbors at A and one at −2A. Their combined effect is

    [8f(A) + f(−2A)] / 6 = [(8−2)A + (8−8)A³/4] / 6 = A.

The eight comes from cubing two. The divisor six comes from the remaining linear term. Reverse signs to negate. Use two disjoint groups to double. Many different output sites may use the same incoming group. To add, include groups from both operands at each output site. To wait a tick, copy into a fresh group. Use distinct input groups for separate operands. There are no duplicate edges.

Multiplication takes two ticks. Make four sites with first movements

    uA + vB + uvR,    u,v independently +1 or −1.

Each term is copied by the preceding rule. Send the four sites to one output. The linear terms cancel. In the four cubes only the term using A, B and R once survives. There are six permutations in each cube, giving

    (1/6) Σ f(uA + vB + uvR) = (4·6)/(6·4) ABR = ABR.

A unit reference R gives multiplication. A zero reference gives zero. An opposite reference reverses the product. With this clock and a general cubic coefficient β, copying still works and this gate gives 4βABR. The choice β=1/4 is a calibration.

For a negative output reverse A. Duplicate the four intermediate sites for doubled outputs. For a sum of products, route one quartet per term into each receiving site. These choices give the same 36-site format at the output. The two-cell circuit implements (A*B+C)*D with unit references supplied at launch and copies aligning all arrivals. This proves correctness in exact arithmetic. It also explains how to compose more stages with fresh sites. We do not claim the width is minimal.

## Why the reference matters

Reverse all initial increments. Oddness makes every position change sign at every tick. With an odd input encoding, no fixed nonzero background and a linear reading, the result must reverse. Ordinary multiplication obeys (−A)(−B)=AB. A nonzero binary product on a sign-symmetric domain is therefore impossible under those assumptions. Keeping R fixed while reversing just A and B breaks the symmetry. Other choices of encoding or observation could do so too.

## Limiting the force

Clip each signed extension to [−20,20] before applying f. For integer inputs with each component between −2 and 2 and both references one, the following bounds apply on first arrival.

| Signal | Largest magnitude needed before the final read |
|---|---:|
| Launched and delayed cells, including doubled copies | 4 |
| First quartet | 2+2+1 = 5 |
| First product cell, including doubled copies | 2 × (4+4) = 16 |
| Sum cell, including doubled copies | 2 × (8+2) = 20 |
| Second quartet | 10+2+1 = 13 |

A receiving site is still at zero just before its first update. The bound on the sending position is therefore a bound on the extension that matters. All these first arrivals are integers. The final cell can be as large as 40, with doubled copies reaching 80. Feeding those onward would require a new range analysis.

For the integer program use 24 grid units per original unit. At an extension of 24z the desired grid impulse is

    24 f(z)/6 = 4z+z³.

For a general grid difference m, first clip it to ±480. Round m(4·24²+m²)/(24·24²) to the nearest integer, with ties away from zero. Give opposite increments to the two endpoints. At every required first arrival the formula is already integral. Thus rounding elsewhere cannot change the stated result. This leaves momentum conserved. It does change later trajectories. The scale 24 clears the denominator of f(z)/6 for all integer z. Already z=1 gives 5/24 in lowest terms.

The maximum degree is 52. Each integer impulse is at most 8,080 in magnitude. The initial increment is at most 96 and tick one has no force. Through tick six each position has absolute value at most

    6·96 + (1+2+3+4+5)·52·8080 = 6,302,976 grid units.

The site update fits signed 32-bit intermediates if it clips before cubing. Test totals can use wider accumulators. The Python program uses arbitrary-size integers. These bounds are for six ticks. They guarantee neither a stable stored answer nor a second launch on the same graph.
