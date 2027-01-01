# Does swapping two waves select a single reading?

Experimental mathematics · [Passing waves](OVERLAP.md) · [Grouping](GROUPING.md) · [Moving receiver](RESOLUTION.md) · [Exact boxes](swap.py) · [Geometric check](clip.py)

**One encounter per run suffices to pose the test.** Send two waves past each other at equal and opposite unit speeds. Repeat with the profiles exchanged. A stationary array of receivers records the same entire pattern. At any fixed nonzero tracking speed, every continuous reading of the pattern that always ignores the exchange can use only its signed area. This is a statement about all input pairs. One observed agreement cannot establish it.

## Two boxes

Give each wave unit area, uniformly distributed over a unit interval. Center the intervals at 0 and 2. Label a meeting at position x and time t by ξ=x−ct, the position relative to a frame moving at speed c. Measure the total up to ξ=1. Keep the same reference time in the two runs and integrate the complete encounter, including negative times if needed.

| Speed c | First center 0, second 2 | First center 2, second 0 |
|---:|---:|---:|
| 0 | 1/2 | 1/2 |
| 1/4 | 13/15 | 2/15 |
| 1/2 | 1 | 0 |
| 1 | 1 | 0 |

The whole area stays one. For speeds of magnitude below 1/2 the absolute difference is (4|c|−5c²)/(1−c²). At and above 1/2 it is one. The two records have half-width (|a|+|b|)/2 and centers at 1±c with a and b as defined below. Before separation the missing area for the box centered to the left is the area of a corner triangle with legs (1/2−|c|)/|a| and (1/2−|c|)/|b| in the input square. The separation threshold belongs to these widths, spacing and receiver. The change at c=0 in the statement about all inputs has a different origin.

## Proof for arbitrary profiles

In the full time integral of twice the local product, write u=x−t and z=x+t. Then ξ=au+bz with a=(1+c)/2 and b=(1−c)/2. The encounter puts the signed weight f(u)g(z) du dz at ξ. When both weights are nonzero the record is

    R(f,g) = D_a f * D_b g,      D_s f(x) = f(x/s)/|s|.

Here * is convolution. Allow all real integrable profiles and a reading P continuous in the L¹ norm with values in a metric space. Require P(R(f,g))=P(R(g,f)) for all pairs. The following argument works whenever |a| differs from |b|.

Set F=D_a f, G=D_b g and r=b/a. These variables F and G range independently. By commutativity of convolution the requirement is

    P(F*G) = P(D_r F * D_(1/r) G).

Shrink a unit-area box G to the origin. Both boxes on the two sides act as approximate identities, so P(F)=P(D_r F). Apply this equality to the whole convolution on the right. Dilation distributes over convolution, giving

    P(F*G) = P(D_(r²) F * G).

Iterate, using the inverse ratio if needed. The [contraction limit](GROUPING.md) gives P(F*G)=P((∫F)G). Exchanging F and G in this last identity and using a fixed unit-area G gives P(F)=P((∫F)G). Conversely, any continuous function of area passes. If the reading is real, nonzero and also preserves addition and multiplication, it must equal signed area.

At c=1 the operation is f∫g. Exchange against a fixed unit-area g gives the same conclusion immediately, even without continuity. At c=−1 the roles reverse. At c=0 exchange puts no restriction on P. This is where the [three-input grouping test](GROUPING.md) becomes useful. More generally, equal absolute nonzero weights with opposite signs merely reflect the result under exchange, so a reflection-invariant reading can retain shape.

## Limits

A fixed blur applied after the encounter can be included by applying the proof to the composite reading of the unblurred pattern. This constrains the reading on the attainable blurred records. It need not constrain an arbitrary extension outside that set.

The proof assumes arbitrarily narrow pulses and exact exchange symmetry across all pairs. The two box readings approach each other continuously as c approaches zero. A finite detector can miss the difference. This model supplies a local product and ideal observation over the entire crossing. Swapping the labeled profiles can shift the encounter into the past of the chosen time origin. A physical test must launch both runs early enough and preserve the shared coordinate reference. The [reciprocal wave system](TRAVELLING.md) only implements a related leading approximation.
