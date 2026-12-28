# 659 · Certifying the pointer's two inputs

**Every one of the 56 allowed
pairs meets both error budgets
at h=1/64.** The larger budgets
at h=1/8 also hold. Two independent
integer calculations enclose the
continuous solutions, including
time constants, rounding and
integration remainders.

[654](../654-pointer/) found
these errors numerically. The
exact population calculation
in [655](../655-window/) assumed
the bounds on the two inputs.
This study closes that particular
gap for the idealized equations.
No new test population was used.

| Contact width | Channel | Certified error at most | Budget | Y,d at worst stored endpoint |
|---|---|---:|---:|---|
| 1/64 | D | .0006501 | .001 | 11.31, 3 |
| 1/64 | W | .0010276 | .002 | 4.31, −3 |
| 1/8 | D | .0413732 | .042 | 11.31, 3 |
| 1/8 | W | .0396248 | .040 | 11.31, 0 |

Each row of [tests.csv](tests.csv)
or [controls.csv](controls.csv)
gives lower and upper endpoints
in units of 10⁻⁷. The maxima
above use the more distant end
of each interval. None of the
previously stored 654 readings
falls outside its new interval.
Those readings were used only
for comparison.

## What this proves about a fresh answer

Use 655's equal initial mixture
of laws A and B, independent
switches of probability H and
128 earlier pairs. Start the
window at any pointer value in
[−1,1] with its prescribed phase.
The 654 read and exact undo give
the score D+7/16+m/2 and leave
the unshifted receiver unchanged.
The scheduled write gives

    m_next=.95m+.05 cos(πW).

For each step the receiver starts
fresh. Hence a bound checked on
every current input applies for
every possible preceding pointer
history. Add .01 worst-case error
on each reading separately to
obtain budgets 2 and 4 of 655.

Using 655's exact probability
tables gives the following bounds
on the probability of a correct
next answer, rounded outwards
in percent. The memoryless
benchmark is 58⅓%.

| h | Additional errors | H=0 | H=2% | H=10% |
|---|---|---|---|---|
| 1/64 | None | 63.413–63.969 | 60.156–60.855 | 57.354–58.179 |
| 1/64 | ±.01 | 62.379–64.925 | 58.870–62.076 | 55.844–59.634 |
| 1/8 | None | 58.591–67.689 | 54.400–65.744 | 50.760–64.097 |
| 1/8 | ±.01 | 57.133–68.525 | 52.769–66.889 | 48.971–65.516 |

At the shorter width and 2%
switching, even with added
errors, the lower bound clears
the benchmark. At 10% without
additional errors even the upper
bound lies below it. Many larger
budgets leave the sign unresolved.
The guarantee averages over
possible histories. It never
promises a gain along every path.

## Which continuous solution?

Set Ω=√2, T=π/Ω, δ=.01.
For each Y=4.31 through 11.31
by ones and d=−3 through 3
use X=Y−d. Begin C=1,p=C′=0.
Take fresh complex sources b at
times 0 and T. Their respective
launch intensities are δX and
δY. At initial intensity L use
b=√L, b′=i√(L+16L²). Any common
phase factor on b and b′ gives
the same C. The [632](../632-contrast/)
equations are

    C′=p,   p′=(1−C²−2I)C,
    b″=(1−2C²−16I)b,    I=|b|².

During each contact evolve both
fields for h=j/64. During the
gap T−h remove the source and
take I=0. At second release read
D=−p/(2δh). After another free
T/2 read W=(1−C)/(Ωδh). The
immediate undo in 654 is crucial.
Delayed undo, omitting it, timing
errors, new Y values or inaccurate
launches change this proof's inputs.

## Why finite arithmetic can prove the bounds

For a polynomial differential
equation compute the local Taylor
coefficients by substituting
power series. If y′=f then
yₖ₊₁=fₖ/(k+1) and each product
uses the convolution

    (ab)ₖ = Σᵢ₌₀ᵏ aᵢ bₖ₋ᵢ.

This is an identity of derivatives
divided by factorials. We use
finite Taylor's theorem with a
remainder, so convergence of an
infinite Taylor solution series
is unnecessary. Every step starts
from an interval containing the
true state. Bound all trajectories
on that step by a larger box,
then bound the first omitted
coefficient at **every point**
in the box. This encloses the
Taylor remainder. Each computed
endpoint is the starting interval
for the next step. Both programs
check every starting box and
step length with integer arithmetic.

### Driver with source intensities

[enclosure.py](enclosure.py) evolves
x=C−1,p and, during contact,
I,J=I′,K=|b′|². Write

    A=−2x−x²−2I,    B=−1−4x−2x²−16I.
    x′=p,  p′=A(1+x),
    I′=J,  J′=2(K+BI),  K′=BJ.

The source starts with I=L, J=0,
K=L(1+16L). Differentiating I
and K proves the source equations.
For the free receiver omit I,J,K.
The following componentwise
absolute bounds apply.

| Variable | At step start | Larger box | Derivative in box |
|---|---:|---:|---:|
| x | 1/8 | 1/4 | 1/4 |
| p | 1/8 | 1/4 | 85/64 |
| I | 1/5 | 1/4 | 1/2 |
| J | 1/4 | 1/2 | 81/16 |
| K | 3/4 | 1 | 49/16 |

For example |A|≤17/16 and
|B|≤49/8. Adding each derivative
bound times 1/24 to its starting
bound stays strictly inside the
larger box. No trajectory can
first exit the box during a step
of length at most 1/24. Local
existence extends across the
step since the field is polynomial
and this box is bounded.

Compute terms through degree 16
from the initial interval. Evaluate
the degree 17 coefficient recurrence
on the whole larger box, and use
that interval as the coefficient
of the remainder in Horner's rule.
Use 4j steps per contact, 64 in
the first gap and 32 after release.

Each interval is stored as a
pair of integer endpoints over
2¹¹². For products take the
minimum and maximum of the four
endpoint products. Divide by
positive integers with floors
on the left and ceilings on the
right, including when rescaling
the result of multiplication.

### Checker with Cartesian source

[check.py](check.py) instead keeps
C,p,u=(C²−1)/2 and the real and
imaginary parts of b,b′, plus I.
It uses

    C′=p,   p′=−2C(u+I),    u′=Cp,
    b″=(−1−4u−16I)b,
    I′=2 Re(conj(b)b′).

The extra variables have these
derivatives in the original system.
With consistent initial values,
uniqueness preserves the identities.
Every equation is quadratic after
adjoining the constant 1 to
represent any linear terms. The
largest sum of absolute polynomial
coefficients in an equation is
A=21 on contact and A=2 in free
motion.

Check every starting coordinate
has magnitude at most 3/2 and
each step t≤1/(24A). In the
box of radius 2 the maximum
derivative is 4A, so no coordinate
can move more than 1/6 before
the end of the step. This proves
the box by the same first-exit
argument. At any point therein
each Taylor coefficient of
degree k has magnitude at most

    2(2A)ᵏ.

Indeed this holds at k=0. At
degree k in a product the k+1
terms each have bound 4(2A)ᵏ.
Multiplying by A and dividing
by k+1 proves the next bound.
The checker stops at degree 19
and adds an absolute remainder
of at most 2(2At)²⁰≤2/12²⁰.
It uses 8j,128,64 steps for each
contact and the respective gaps.

Each quantity is an integer center
and radius over 10³⁸. For product
centers x,y and radii a,b, the
unscaled product radius is bounded
by |x|b+|y|a+ab. When dividing
the center by a positive integer,
add the full division remainder
to the numerator of the radius
and round that quotient upward.

### Time and output constants

The driver takes integer square
roots to bracket √2. For π it uses

    16 atan(1/5)−4 atan(1/239).

The tangent doubling formula gives
tan(4 atan(1/5))=120/119. Subtract
atan(1/239) to get tangent one
in the first quadrant. Alternating
sums with 32 and 33 terms bracket
each arctangent.

The checker bisects integer
squares for every square root.
For π it uses 6 asin(1/2).
The coefficient of x^(2k+1)
in asin x is
binom(2k,k)/(4ᵏ(2k+1)), from
expanding (1−x²)⁻¹ᐟ² and
integrating. It is at most one.
After 75 terms the remaining
contribution to π is bounded by
8/2¹⁵¹, below one unit of the
checker's arithmetic.

## Reproduction and scope

Run `python3 enclosure.py` then
`python3 check.py --details`
with standard Python. Assertions
must be enabled. Neither program
loads 654's simulation. Each
certifies the nearest multiple of
10⁻⁷ to the true value, requiring
the complete final interval to
lie strictly inside that rounding
cell. The stored interval extends
one unit on each side of that
multiple. Both programs verify
the stated budgets exactly.

The largest internal interval
width in the driver was below
1.84×10⁻²¹. The largest radius
in the independent replay was
below 1.10×10⁻¹⁴. All 224 rounded
cells agreed with no refinement
or budget changes. These are
computer-assisted bounds for
specified differential equations
and ideal impulses. They do not
certify the accuracy of laboratory
timers, sensors or actuators.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-659)
