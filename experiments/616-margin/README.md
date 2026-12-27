# 616 · Time and noise margins for the remote sign test

**The blank fourth wave reports the
correct sign product throughout a
full unit of time at amplitude .01.**
We can tolerate .0001 of absolute
intensity error. Simultaneous clock,
launch and coupling errors are
included. The guarantee extends to
small spatial errors on the length
96 ring. A different setting that
looked promising in the weak limit
is provably wrong for two negative
inputs at amplitude .05.

These are computer-assisted bounds
for the specified equations, with
integer and rational arithmetic.
The logic assumes a prepared device,
a timed observation and a threshold
at intensity one.

| Guaranteed case | Main | Failure |
| --- | ---: | ---: |
| (p,m), a | (7,13), .01 | (23,37), .05 |
| Inputs | all four sign pairs | (−,−) |
| Clock error around T | ≤.5 | ≤.2 |
| Intensity error | ≤.0001 | ≤.016 |
| Table budget ε for initial positions and speeds | 10⁻⁸ | 10⁻⁶⁰ |
| Table budget η for coupling | 10⁻⁷ | 10⁻⁶⁰ |

The table budgets work together.
The last two can be **multiplied by
ten** for uniform launches or used
as written for spatial launches under
the conditions below. The very small
parameter errors in the failure test
are deliberate. It is a counterexample
at essentially nominal settings.

## Setup

Use the real four-wave system of
[614](../614-relay/). The leaves
are inputs 1 and 2 and receiver D.
Each is coupled to a common mediator
B by the same reciprocal interaction.
There are no links among leaves.
With Uᵢ=1−yᵢ² write

    F_G(y) = diag(y) G U,
    y″ = F_G(y).

G has unit diagonal and −k on the
three edges, with symmetric entries.
All other entries vanish. Keep the
links fixed throughout. Take e=+1,

    k = −(1−p²/m²)/√3,   T=mπ/√2.

Start at rest with the two inputs
√(1+2as), √(1+2at) for signs s,t,
and D and B at one. The unperturbed
energy per unit length is 2a² for
every input. The perturbed launches
need not have exactly equal energy.
Read y_D²−1 once, predicting st by
its sign. All margins below are in
raw intensity units. No earlier
record is subtracted.

## Integer trajectory

To make a check over an entire time
interval, build an approximate
trajectory and bound its defect in
the differential equation. This
follows [605](../605-counter/).

Take S=10⁹⁰. Round the nominal edge
−k and initial positions down to
multiples of 1/S by integer square
roots. Denote the resulting matrix
by G₀. On each step of length 1/16,
let u increase from 0 to 1. The
candidate P is a vector of degree
48 polynomials in u with coefficients
in units of 1/S.

Given the first two coefficients
of each polynomial, choose its
coefficient of order j+2 as the
nearest permitted value to

    [uʲ] F_G₀(P) / [256(j+2)(j+1)]

for j=0,…,46. Here [uʲ] extracts
a coefficient. Ties round upwards.
At the next step start from the
value and first u derivative at 1.
Both are exactly on the lattice,
so P and its physical derivative
are continuous across all joins.

On each step sum absolute coefficients
over all components of

    256 ∂uu P − F_G₀(P).

Include **all powers through 144**.
Call the result ρ. It bounds the
Euclidean defect everywhere on that
step since |u|≤1. All these calculations
are integer operations after multiplying
the defect by S⁴.

The [driver](margin.py) directly
convolves full fields. The independent
[checker](check.py) works in coordinates
P−1 and evaluates the entire defect
at u=2¹²⁸⁰ by packed integer operations.
It extracts signed digits in that
base. To see why no carry corrupts a
coefficient, the absolute coefficient
sum per displacement stays below 1/5.
Thus the corresponding sum in U is
at most .44. The row sum of absolute
entries in G₀ is below 2.25. An upper
bound on the scaled absolute size of
each defect coefficient is therefore

    (256·48²+4) S⁴ < 2¹²⁷⁹.

## Stability bound

Let ε be the allowed error per
initial position and velocity and
η the allowed absolute error in k.
Each link may even have a separate
error within η. A star coupling
perturbation with edge errors dᵢ
has norm √Σdᵢ². This follows by
restricting to the mediator and
the leaf vector in the direction of d.
For rounded edge w, G₀ has eigenvalues
1 twice and 1±√3 w. The second term
has magnitude ≤1−p²/m²<23/32.
Consequently

    ‖G₀‖<1.72,    λmin(2G₀)>(3/4)²,
    ‖G−G₀‖≤(7/4)(η+1/S).

Here G is the actual perturbed
matrix, still positive definite.
The energy |y′|²/2+UᵀG U/4
precludes finite-time escape.

Use δ=y−P, with error norm

    E² = |δ′|² + 2 δᵀ G₀ δ.

It controls |δ|≤4E/3 and
|δ| |δ′|≤2E²/3. Write

    N(y) = F_G₀(y) + 2G₀(y−1).

On a step let b be the largest
absolute coefficient sum per
component of P−1 rounded up to
10⁻⁶, plus .0001. Set A=b(2+b).
While |δ|≤.0001, any point between
the candidate and the solution
satisfies |yᵢ−1|≤b and |Uᵢ|≤A.
The Jacobian of N is

    diag(G₀U) − 2[diag(y) G₀ diag(y) − G₀].

Its norm is at most
(2.25+2·1.72)A<5.7A using the row
sum for the first term and expanding
about y=1 for the second. The
coupling error in the force has norm
≤3.5(1+b)A(η+1/S) by |U|≤2A.

In the derivative of E² the linear
restoring force cancels. Taking norms
in the remaining inner products gives

    E′ ≤ g E + d,
    g = 3.8A,     d = ρ + 3.5(1+b)A(η+1/S).

At zero error the same inequality
holds for the upper right derivative.
At launch E≤5(ε+1/S) since
4(1+2·1.72)<25. For any part of
the step integration gives

    max E ≤ E_start + (g max E + d)/16.

Use (16 E_start+d)/(16−g) rounded
up to 1/S as the next bound, valid
also everywhere within the step.
The checker verifies g<16 and that
4/3 times this bound stays strictly
below .0001. This rules out a first
exit. The proof does not use the
observed numerical agreement in 614.

## Continuous readouts

Enclose T in adjacent multiples
of 10⁻¹⁸. The driver uses the
Machin identity π=16 atan(1/5)
−4 atan(1/239) with integer square
roots. The checker uses π=4[atan(1/2)
+atan(1/3)] and squares intervals
for T. Tangent addition verifies
both identities and the alternating
series errors are bounded by the
first omitted term. The lower
endpoints are 28.878739098029380605
and 82.193334355929775569.

Cover each closed block
[T+j/128,T+(j+1)/128], −128≤j<128,
including the uncertainty in T.
Intersect with all touched polynomial
steps. Evaluate P_D on each interval
by Horner's rule with interval
multiplication, rounding outwards
to 1/S. Add the error allowance
4E/3 in both directions rounded
outwards. The lower endpoint stays
positive, so squaring endpoints
and subtracting one gives the
intensity interval. The [controls](controls.csv)
round outwards again to 10⁻⁹ units.

The [summary](tests.csv) uses the
same calculation also at T alone
with ε=η=0, still allowing all
irrational rounding and defect
errors. Each scaled [614 reading](../614-relay/tests.csv)
after multiplying back by a² lies
inside these nominal bounds.

| m | Pair | Maximum candidate displacement bound | Defect bound | Perturbed E bound |
| ---: | --- | ---: | ---: | ---: |
| 13 | (−,−) | .011925 | 10⁻⁸⁰ | 8.30670·10⁻⁷ |
| 13 | opposite | .010209 | 10⁻⁸² | 6.46563·10⁻⁷ |
| 13 | (+,+) | .011818 | 10⁻⁸⁰ | 8.09889·10⁻⁷ |
| 37 | (−,−) | .072049 | 10⁻⁷⁴ | 10⁻¹² |

Define the signed margin as
st(y_D²−1), positive for a correct
answer. For m=13 the certified
minimum over the 128 central blocks
(|time−T|≤.5) is bounded below
by .000265254 on (−,−), .000126088
on opposite inputs and .000172541
on (+,+). For m=37 the 52 central
blocks cover |time−T|≤26/128>.2.
The signed margin there is at most
−.016141474. Thus both the desired
answer and the [predicted](PLAN.md)
failure have slack.

### Wider timing challenge

At the table budgets all 256 blocks
for (−,−) and the two opposite
inputs at m=13 certify correctness
even with intensity error .0001.
For (+,+) some blocks give definite
wrong signs. For example the first
has upper endpoint −.000694527.
Across the two-unit challenge window
the counts for (+,+) are

| Intensity error | Correct | Wrong | Unresolved | Guaranteed symmetric radius |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 179 | 75 | 2 | 87/128 |
| .00005 | 169 | 66 | 21 | 82/128 |
| .0001 | 158 | 58 | 40 | 76/128 |

A block counts only when the sign
holds strictly throughout, for all
permitted errors. The symmetric
radius uses contiguous certified
blocks around T. The data do not
establish the exact optimal radius.
At m=37 the negative pair has 76
correct, 179 wrong and one unresolved
block without sensor error. A change
of timing can change the answer.

## Extra slack and a spatial extension

The following are deductions after
the table runs. For uniform launches
multiplying ε and η by ten multiplies
the starting and forcing bounds by
at most ten. Thus ten times each
computed step bound on E suffices.
Indeed the step inequality is
linear in these bounds. All steps
still have 4/3 times the enlarged
radius below .0001, so the same
b and g remain valid.

Alternatively keep the original
ε and η. Replace y″ by y_tt−y_xx
on the periodic line of length 96.
Allow smooth initial errors in
y, y_t **and y_x** of at most ε
per component at every point. Allow
each reciprocal link its own smooth
time-independent spatial error within
η pointwise. G(x) is uniformly
positive. The conserved energy adds
|y_x|²/2 to the density above. As in
[596](../596-rhythm/README.md#what-energy-can-protect)
it controls gradients and fourth
powers, giving smooth continuation.

Compare the full solution to the
same spatially constant polynomial
candidate using

    R² = ∫ (|δ_t|² + |δ_x|² + 2δᵀ G₀ δ) dx.

The initial bound is at most
√[96·4(2+2·1.72)] (ε+1/S), less than
ten times the initial ODE allowance.
In the time derivative of R² the
gradient terms cancel by periodic
integration by parts. With spatial
L² norms, ‖δ‖₂ ‖δ_t‖₂≤2R²/3 as
before. The defect and coupling
source cost at most √96 d. Hence
R′≤gR+10d while the pointwise
displacement remains in the tube.

To check the tube, take a point
where |δ|² is at most its mean.
Integrate its derivative up to
a maximum along the two arcs, then
average. Cauchy–Schwarz gives

    ‖δ‖∞² ≤ ‖δ‖₂²/96 + ‖δ‖₂ ‖δ_x‖₂
           ≤ (16/(9·96)+2/3) R² < (.83 R)²

for R>0. Ten times the ODE bound
therefore closes the spatial estimate
too, with room to use the same 4/3
conversion for pointwise error.

For either extension the intensity
intervals need a further allowance
for the larger state errors. At
m=13, |y_D|<1.013. Enlarging the
state radius from 4E/3 to ten times
that costs at most

    2·1.013·9·(4/3)·8.31·10⁻⁷ < .000021

in raw intensity. For m=37 use
1.073 and 10⁻¹² in place of 1.013
and 8.31·10⁻⁷, for a cost below
3·10⁻¹¹. These allowances preserve
both main conclusions. The wider
timing counts were for the original
uniform budgets only.

## Reproduction

Both programs use standard Python.
The driver constructs 479 polynomial
steps per m=13 input and 1332 for
the m=37 challenge. The checker
reconstructs all five trajectories,
certifies the polynomial bounds and
rechecks all 1280 intervals. These
are costs of verifying the result.
The physical model uses fixed links
and one timed intensity comparison.
It assumes the required time reference,
launch tolerances and a measurement
that does not disturb evolution before
that readout.

    python run.py 616
    python -B experiments/616-margin/check.py --details
