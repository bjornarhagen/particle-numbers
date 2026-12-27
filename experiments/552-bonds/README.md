# 552 · Which connections cost memory?

**Eight interactions can fill all 65,536
mode slots while the same state fits in
eight two-bit pairs.** The partners never
change in this example. Storing each pair
together takes 32 complex numbers. A
list of all the occupied winding modes
has to store 65,536 numbers plus labels.

Making each interaction weaker leaves
both exact counts unchanged. It makes a
big difference if we permit a 1% loss
in squared overlap.

## What evolved

Use the [planned quantum circuit](PLAN.md).
Each interaction acts on one fresh pair
of bits, one from register A and one from
B. The gate is

    U=√(1−p) I − i√p X⊗X

where X exchanges zero and one. Since
X⊗X is its own inverse and adjoint, U is
unitary. A fresh 00 pair becomes
√(1−p) |00⟩ − i√p |11⟩. Use the first k
pairs out of m. Apply a Hadamard rotation
to all of A at the end.

Put d=2^m. For label a in A and j in B,
the final amplitude occupies particle
mode ad+j by [546's launch](../546-density/).
The circuit supplies the interactions.
The particle description is a way to
record the amplitudes. [549](../549-mixing/)
tests an operation arising directly in
the classical wave equation.

## Exact and approximate reconstruction

Put R=2^k. Only j<R occur. Write w for
the number of ones in j. Before the
Hadamards a=j. Each final amplitude in
an occupied column j is

    (−1)^popcount(a AND j) (−i)^w
       √[p^w (1−p)^(k−w)/d].

So there are dR modes. The sign columns
are mutually orthogonal by the bit-flip
cancellation in [546](../546-density/README.md#entanglement-and-support).
Thus the matrix rank across the registers
is R. Its squared singular values are

    Pⱼ = p^w (1−p)^(k−w).

To approximate the state by r products
of an A vector and a B vector, keep the r
heaviest columns and renormalize. The best
squared overlap is their summed weight.
To see optimality, project the target on
the A-side span of any r proposed products.
The squared norm there is Σ Pⱼ tⱼ with
tⱼ the squared projection length of each
normalized A column. The columns are
orthonormal, so 0≤tⱼ≤1 and Σ tⱼ≤r.
This cannot beat the heaviest r weights.
Cauchy–Schwarz bounds the overlap with
any unit approximation in that span.

For a fixed number of particle modes the
same projection argument applies to the
individual entries. Now each Pⱼ splits
into d equal parts. The best list can
use part of a column. The [tests](tests.csv)
find the smallest budget attaining squared
overlap .99. The checker verifies the
failure of every next smaller budget.

| m=8 | k | Exact rank | Products for .99 | Exact modes | Modes for .99 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Either strength | 0 | 1 | 1 | 256 | 254 |
| p=1/2 | 4 | 16 | 16 | 4,096 | 4,056 |
| p=1/16 | 4 | 16 | 9 | 4,096 | 2,140 |
| p=1/2 | 8 | 256 | 254 | 65,536 | 64,881 |
| p=1/16 | 8 | 256 | 42 | 65,536 | 10,590 |

All modes with j<R remain nonzero when
0<p<1. Approximation allows us to take
advantage of the differing weights.

## Reorder the same state

To store the bits as a [matrix product
state](https://arxiv.org/abs/quant-ph/0301063),
cut the chain between adjacent bits. If
h active pairs cross this cut, the rank
is 2^h. Each split pair contributes two
orthogonal terms on either side and the
others factor across the cut. The final
single-bit rotations preserve these ranks.

A chain with internal dimension r at
the cut expresses a sum of at most r
products there. Conversely pass one binary
index along the chain from the first bit
of each active pair to its partner, with
the two factors of that pair at the ends
and identities in between. The open
indices attain exactly the required size.

Each bit has two physical values. Count
2 rₗ rᵣ complex slots for a dense tensor
with adjacent ranks rₗ,rᵣ, taking one
at either outer end.

* In order A₀,…,Aₘ₋₁,B₀,…,Bₘ₋₁ the
  rank doubles k times, stays at R until
  B, then halves k times and stays at one.
  The sum is 8(4^k−1)/3+2(m−k)(4^k+1).
* In order A₀,B₀,A₁,B₁,… at most one
  pair crosses any cut. Count eight
  slots per active pair and four per
  inactive pair.

At m=k=8 this gives **174,760 versus
64 slots**, for the *same* state.
Explicit pair matrices need 32 slots
and dense left/right factors need
2dR=131,072. An ordinary dense vector
has 65,536 complex entries. These count
the shapes of the arrays, including any
zero or redundant entries. In the timed
mode implementation each occupied entry
costs 16 bytes plus an eight-byte label.
The theoretical packed format stores
just 2m bits per label, plus a 2m+1
bit header for the list.

If the generator is shared, m,k and one
strength bit suffice to name a state in
this study. The examples exploit disjoint
pairs. A different sequence of partners
can invalidate the pair representation.
The [worst-case storage bound](../546-density/README.md#a-limit-on-any-fixed-length-code)
concerns arbitrary states.

## Cost to build and return every amplitude

The [driver](bonds.py) starts each call
with only the parameters, and includes
creating the state, applying the gates
and returning a dense complex128 array.
The [timings](controls.csv) below are
medians of nine calls in microseconds,
rounded to .1, with p=1/16.

| m | k | Dense | Winding list | Pair matrices |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0 | 11.2 | 14.9 | 31.8 |
| 4 | 2 | 19.0 | 18.7 | 31.7 |
| 4 | 4 | 25.3 | 23.2 | 31.4 |
| 6 | 0 | 50.3 | 20.1 | 60.5 |
| 6 | 3 | 116.5 | 30.0 | 62.7 |
| 6 | 6 | 174.7 | 52.7 | 61.3 |
| 8 | 0 | 932.2 | 63.1 | 397.9 |
| 8 | 4 | 2,229.4 | 86.3 | 391.1 |
| 8 | 8 | 3,676.8 | 482.3 | 395.2 |

On the last row the ranges were
3,427.3–3,804.3, 464.3–506.9 and
384.6–409.4 microseconds respectively.
This was Linux aarch64 in Docker with
one CPU, 512 MiB, Python 3.12.15, NumPy
2.3.5 and OpenBLAS and OpenMP limited
to one thread. Other jobs used the host.
We rotated execution order after warming
each method. Imports and checking the
returned array took place outside the
timer. Different implementations, sizes
and hardware can reorder the results.

Let N=d². As a repeatable work metric,
count complex entries emitted by gates
and Kronecker products. This leaves out
normalization, preparing zeros, managing
labels, copies and final scatter writes,
all included in the timings.

* Dense gates write (k+m)N entries. Each
  two-bit gate uses a temporary permuted
  array. Each rotation copies half a
  state to avoid overwriting its input.
* Here each gate doubles the mode list
  without collisions. It emits 2(dR−1)
  values and also generates the labels.
  Preparing the final dense output adds
  N zeros and dR scattered values.
  Occupied arrays and temporary copies
  cost O(dR) before that output.
* Pair matrices update 4(k+m) entries.
  Expanding to a dense answer costs a
  further 4(N−1)/3 from the successively
  larger products. Output and workspace
  still grow as O(N).

Any ordinary sparse vector code could
exploit the same no-collision property.
There is no simulation of a physical
field or physical speed comparison here.

## Verification

All three routes returned identical
arrays in the saved run. For the 42
cases the [checker](check.py) rebuilds
the coefficients from the bit labels
and verifies storage and overlap columns
with exact weight classes. The numerical
driver also forms the two approximations
and computes their overlaps. It uses the
known dyadic denominator to settle ties
when displaying millionths. For the 243
timing records the checker verifies order,
work counts and positive times. Elapsed
times themselves are observations and
are checked only for structure.

    python run.py 552
    python -B experiments/552-bonds/check.py --details
