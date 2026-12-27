# 591 · Three receivers and a hidden direction of motion

**For real analytic carrier data,
three prepared receiver profiles
suffice to predict all responses
in the radial observer class of
[588](../588-identity/).** One global
rotation or reflection of the complex
carrier remains invisible. The proof
uses exact derivatives of the receiver
intensity through order seven across
the ring. The seventh order can really
be needed for this readout.

This is an identification result with
repeated preparation. It does not
give a practical instrument or a bound
on the minimum number of trials.
For general smooth data even all
orders at launch can fail.

## Why tilt the receiver?

A spatially uniform experiment cannot
always tell whether a phase pattern
moves left or right. A receiver with
a known slope supplies a direction in
space. Its interaction exposes a dot
product between the spatial and time
derivatives of the carrier. This dot
product fixes the sign of the local
momentum density under our convention.

Use the same complex carrier v and
real receiver C as in [575](../575-enclosure/).
Write □=∂t²−∂s² with s the position
on the length 96 ring. Put

    I = |v|²,    U = C²,    f = 1−2U−16I,
    □v = f v,    □C = (1−U−2I) C.

Start the **same** unknown carrier
three times. Give C zero velocity and
the following three positive profiles.

1. Constant 1.
2. Constant 2.
3. A known profile G whose derivative
   is nonzero on a dense open set.
   For instance use 2+sin(2πs/96)/2.

These are distinct initial conditions.
The setup supplies their energy, the
spatial reference, and the ability to
read U all around the ring. The
coupling stays on throughout.

Near launch C=√U. Hence

    2I = 1−U−□C/C.

All mixed derivatives of U through
total order seven, measured at launch,
therefore give those of I and f through
order five. If I and U are both
available directly, order five suffices.
Time derivatives as functions of
position allow the spatial derivatives
used here.

## Recovering six dot products

Take p=v_t, q=v_s. We regard v,p,q
as vectors in a real plane. Their
matrix of dot products is the Gram
matrix. Three entries are immediate.

    v·v=I,    v·q=I_s/2,    v·p=I_t/2.

Write X=q·q, Y=p·p and J=q·p.
These symbols are local to this study.
The observations determine

    D = □I/2 − f I = Y−X,
    R = D_tt − f(I_ss+I_tt) + f_s I_s − f_t I_t.

The derivatives D_tt and R_t use
orders four and five in I. First
differentiate D=Y−X using the fields.

    D_t = 2p·q_s − 2q·p_s + f I_t.

Insert p_t=q_s+fv and q_t=p_s once
more. The resulting identity is

    R = B − 4 f X,
    B = 2|q_s|²−2q·q_ss+2p·p_ss−2|p_s|².

At the initial instant B and X are
the same for all three preparations.
Let Δ mean the chosen probe's reading
minus the first probe's, always at the
same position and instant. Comparing
the two constants gives Δf=−6, hence

    X = −ΔR/(4Δf),    Y = D+X.

This works also at zeros of v.

### One more derivative

When differentiating B, all the
probe-dependent terms come from
p_t=q_s+fv. They are

    2fv·p_ss + 2p·(fv)_ss − 4p_s·(fv)_s.

Collect coefficients of f, f_s and
f_ss. Including the derivative of
−4fX gives at launch

    ΔR_t = M Δf + (8J−2I_st) Δf_s
           + I_t Δf_ss − 4X Δf_t,
    M = 2v·p_ss + 2p·q_s − 4p_s·q − 4X_t.

In particular the coefficient of Δf_s
is 4p·q−4p_s·v=8J−2I_st. Every item
in M is unchanged by the choice of
probe since X_t=2q·p_s. Comparing
the constants first gives M=ΔR_t/Δf.
The third profile now gives

    J = (2I_st + (ΔR_t−M Δf−I_t Δf_ss
                   +4X Δf_t)/Δf_s)/8.

Here Δf_t=0 and Δf_s=−4GG′. Recover
J wherever G′≠0. At remaining points
use continuity. A small slope makes
this division sensitive to errors.

### From local data to global orientation

At points where v is nonzero, write
W=det(v,q), L=det(v,p). The recovered
matrix gives

    W² = IX−(I_s/2)²,
    L² = IY−(I_t/2)²,
    WL = IJ−I_s I_t/4.

Thus (W,L) is fixed up to simultaneous
sign wherever this pair is nonzero.
Two smooth launches giving the same
measurements must choose a constant
relative sign on any connected interval
with v≠0 and (W,L)≠(0,0). Make one
reflection if needed to match signs.
Let T rotate the plane through π/2.
On that interval

    v_s = (I_s v/2 + W T v)/I,
    p   = (I_t v/2 + L T v)/I.

A single constant rotation aligns v
at one point. The first equation and
uniqueness for a linear ODE then align
v on the whole interval. The second
aligns p. This also works on an
interval where W=L=0 throughout,
without any sign choice.

If v is nonzero somewhere, we have
such an open interval. For **real
analytic** initial v,p the identity
theorem extends that same orthogonal
map to the whole ring, including
the zeros. Only analyticity of the
initial functions is needed. For
smooth data with v and (W,L) both
nowhere zero the connected ring
already suffices.

If v vanishes identically at launch,
then v_tt=0 and v_ttt=p_ss+fp.
Taylor expansion gives

    I_tt = 2|p|²,    I_tttt = 8p·(p_ss+fp),
    |p_s|² = I_ttss/4 − I_tttt/8 + f|p|².

Recover p·p_s by differentiating
|p|². Apply the same orientation
argument to p and p_s on an interval
with p≠0, using det(p,p_s)² in place
of W². If p also vanishes identically
there is only one state.

Consequently on analytic launches,
agreement on these three exact records
forces a single global orthogonal map.
That map preserves every response
to the intensity-based observers of
[588](../588-identity/README.md#what-the-observer-can-do).
Conversely, agreement on all responses
implies agreement on the three records.
This gives a complete description up
to observable equivalence. It also
determines the full dot product kernel
from 588 in principle. It gives no
stable algorithm for analytic continuation.

The flat fronts in 588 show why the
extension to arbitrary smooth data
would be false from launch derivatives
alone. A local orientation can be
chosen independently on separated
pieces without changing any launch
derivatives of these intensity records.

## Why the seventh order matters

Take initial v=exp(iks), p=±iωv with
kω≠0 and 96k a multiple of 2π. With
any spatially uniform real receiver
data, v stays of the form exp(iks) z(t)
and C stays uniform. Replacing the
velocity sign conjugates z and gives
the same intensities forever. The
two fields still have different
signed charge and momentum. An
instrument reading these directly
would have an easier problem.

Now give C an arbitrary smooth real
profile G at rest. Write δ for the
positive-minus-negative velocity
comparison at this fixed G. At launch,
I=1 and I_t=0. Both signs have the
same X,Y and B. Since p is normal to
v, the expression for D_t is zero.
From the formulas for D, D_t and R
we successively get identical I_tt,
I_ttt and I_tttt. At each step
the receiver equation already gives
matching C derivatives two orders
beyond the known ones of I. Thus U
agrees through order six on the whole
ring. These are equal functions of s,
so their spatial derivatives agree too.

At the next order compare with the
constant-one preparation whose R_t
is identical for both signs. Here
M=0 and δJ=2ωk. At a site with
G=g and G′=j the formula for ΔR_t gives

    δR_t = 8(2ωk)(−4gj).

The only term contributing to δR_t
in its measurement formula is
δ(∂t⁵ I)/2. Differentiating □C five
times gives δ(∂t⁷ C)=−2g δ(∂t⁵ I).
Consequently

    δ(∂t⁵ I) = −128 gj ω k,
    δ(∂t⁷ U) =  512 g³j ω k.

Thus even infinitely many choices of
initial real receiver profile at rest
cannot replace order seven by order
six in this launch-derivative protocol.
Observing later is a different option.
The leading raw U difference is the
last coefficient divided by 7! times
t⁷. This can be far below sensor noise
before higher-order terms matter.

## Exact arithmetic checks

The [driver](phases.py) applies the
Leibniz rule to integer derivatives
in both equations. From U alone it
reconstructs C by a triangular square
root and divides by C to recover I.
The [checker](check.py) uses rational
power series. Three Picard substitutions
give the coefficients through total
degree seven since each integrates
twice in time. It uses binomial and
geometric series to invert the records.

The [96 rows](tests.csv) gave the
correct six dot products, including
16 cases with v zero at the site. We
also checked |p_s|² for the eight
identically zero initial v. The [planned
generator](PLAN.md) repeats modulo 11
after row n=16. These are 27 distinct
inputs. Repetition adds no evidence.
The [54 sign comparisons](controls.csv)
gave 36 nonzero contrasts and 18
zero contrasts, as predicted.

We used local polynomial receiver
profiles, ordinary spatial derivatives
through order seven and integer k for
the local tests. Smooth periodic data
can realize these finite derivatives
by a cutoff away from the test point.
The global periodic plane waves in
the proof use the allowed ring counts.
The exact arithmetic tests check the
derivative identities. The continuation
and symmetry arguments are analytical.

    python run.py 591
    python -B experiments/591-phases/check.py --details
