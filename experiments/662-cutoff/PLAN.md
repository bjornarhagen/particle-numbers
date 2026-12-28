# 662 · Can four states beat the three-even cutoff?

[660](../660-counter/) searched
every deterministic parity update
at three switch rates. Its best
four-state rule at 10% loses its
gain slightly sooner than the
simpler three-even counter as
switches become more frequent.
The project suggested a proof
over the continuous range by
interpolating stationary cofactors.

## Contract and predictions

Keep the 660 input laws, a fixed
switch probability r∈[0,1/2] per
query, a uniform initial law and
long-run expected accuracy averaged
over time. Read the full current
d and the current memory state.
Use only its parity and memory
to set the next state. No external
clock state or feedback. Allow
different optimal fixed policies
at each r. Compare with sign d,
whose accuracy is 7/12.

Before a new search predict

* One or two states cannot beat
  7/12 at any r.
* Three states can beat it
  precisely below the two-even
  threshold α, the root in range
  of 1−22r+15r².
* Four states can beat it
  precisely below the three-even
  threshold β, the root in range
  of 11−109r+149r²−75r³.

Try to falsify especially the
four-state limit. Check whether
other machines tie at α or β.
Do not infer a ceiling on larger
memories. Distinguish a fixed rule
for unknown r from a pointwise
upper bound. Include the restricted
additive output of 660.

## Exact computation

Reduce to every strongly connected
class of size k=1,2,3,4 using
660's canonical code. Construct
the joint column transition P(r)
of memory and regime. The driver
interpolates the diagonal cofactors
of 5(I−P) after dividing out
one factor of r. This gives
polynomials Aᵢ,Bᵢ of degree at
most 2k−2 for each memory state i.
An improvement requires Aᵢ>2Bᵢ
in some state. Prove positivity
of the total mass and check the
signs of 2Bᵢ−Aᵢ over the proposed
no-gain interval.

For equality at a transition
threshold, divide by the negative
threshold polynomial first. Use
exact rational endpoint brackets
and a change of variable to a
nonnegative parameter, subdividing
as needed. Independently verify
the weights by polynomial
stationarity and normalization,
graphs by another enumeration,
and signs by exact root counting.
Any counterexample or failed
certificate must be disclosed.

## Tables

Use standard Python and integer
output. Write tests.csv ordered
by k,code,i with columns

    k code i A0 A1 A2 A3 A4 A5 A6 B0 B1 B2 B3 B4 B5 B6

The seven coefficients per law
are in ascending powers of r.
Write controls.csv ordered by
k,code with columns

    k code copies tieMask

Copies counts distinct labeled
machines up to state renaming.
Bit i marks equality of the two
actions at the expected cutoff
for k=3 or 4. Expect no ties
for smaller k. Require complete
graph coverage, exact integer
identities and rigorous polynomial
signs. Report any changes needed
to reach a conclusion. No wave
simulation or floating tolerance.
