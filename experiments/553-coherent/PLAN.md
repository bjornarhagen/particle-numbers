# 553 · A single launch with complementary fringes

Can [545's](../545-detector/) wave equations
give contrast loss and recovery in one
deterministic preparation? There is no
trial-to-trial seed swap here. The proposed
source is spatial variation on a smooth
connected ring. Test both a signal-only
mode sorter and a separate detector field.

## Preparation

Use two arms A and B. Each is a periodic
ring x=Rθ with the [551 equations](../551-packets/PLAN.md)
and g=2, no damping. Use R=12 and 24.
At launch set

    u_A = u_B = exp(ix),    u_t = iu,
    b_A = .38 + .32 cos θ,  b_B = .38 − .32 cos θ,
    v = b exp(ix),          v_t = i√(2+16b²) v.

There are two different detector profiles
but no signal phase offset between arms.
The detector phase speed uses only the
local detector amplitude. Evolve the full
spatial equations through time 14.

## Signal measurement

At t=l/16 for l=0,…,224 form both
intensities from the signal fields with
φ=jπ/8 for j=0,…,15,

    I±(x) = |u_A(x) ± exp(iφ)u_B(x)|²/2.

Let brackets be a spatial mean and put

    T = ⟨|u_A|²+|u_B|²⟩,   C = 2⟨conj(u_A)u_B⟩/T.

The ratio of the mean difference to
the mean sum is Re(C exp(iφ)). The
visibility of the total + intensity
across continuous phases is |C|.
Test this against the full phase scan.

Let S shift any field by half a ring.
Apply each of P₊=(1+S)/2 and P₋=(1−S)/2
to the signal arms **before** measuring
intensity. Equivalently these resolve
even and odd spatial harmonics. Compute
the brightness fraction w in the even
subspace and the corresponding complex
coefficients Cₑ,Cₒ by using P₊ or P₋ in
the numerator of C on both arms. Keep
the original T in both denominators.
Thus their sum must be C. Each nonempty
group's visibility is the magnitude of
its coefficient divided by its own
brightness fraction.

## Use the detector instead

At each x take the detector weight

    p(x) = |v_A(x)|²/(|v_A(x)|²+|v_B(x)|²)

or 1/2 when both vanish. Sum p I± and
(1−p) I± separately over all sites.
Record the first fraction z=⟨p(I++I−)⟩/T
and Cₘ=2⟨p conj(u_A)u_B⟩/T. All signal
intensities still count. Compare with a
single detector number ⟨p⟩ multiplied by
the entire unsorted output. Distinguish
a sorter requiring spatially aligned data
from a local detector on a separate side.

## Predictions and challenges

1. Half-turn symmetry should give
   u_B=S u_A. Predict real C, Cₑ=w,
   Cₒ=−(1−w), w=(1+C)/2 and z=1/2.
   The even and odd modes show opposite
   fringes, each of unit visibility when
   nonempty. Only their weights change.
2. For R=24 predict a change of sign of
   C within the observation interval and
   at least one sample with |C|<.03.
   At the earliest such sample expect
   both detector-weighted groups to have
   visibility >.4. A constant weight
   should give no gain. Report the first
   crossing bracket and the smallest
   sampled contrast for both radii. A
   crossing on a numerical mesh supplies
   evidence for a zero in continuous time.
3. At R=24 use four controls in order.
   Set g=0. Set b_B=b_A with g=2. Replace
   cos θ in b_B by cos(θ+π/4) at g=2.
   Finally restore opposite profiles and
   use a constant initial detector speed
   √(2+16·.38²) in both arms at g=2.
   Predict full unsorted visibility for
   the first two. In the third expect
   |Cₒ+(1−w)|>.01 at some time. Test
   whether the fourth also reaches
   |C|<.03 without presuming it must.

## Tables and verification

Use NumPy. In tests.csv save 450 rows in
increasing R then l, setting mode 0. In
controls.csv save 900 rows in mode order
1,2,3,4 then l. Columns are

    mode,R,l,total,re,im,even,even_re,even_im,odd_re,odd_im,
    mask,mask_re,mask_im

After the first three integers use units
of 10⁻⁷ rounded to nearest. Save T, C,
w, Cₑ, Cₒ, z and Cₘ in order. Use real
then imaginary part where appropriate.
Use unrounded values for numerical claims.

Use both the Fourier splitting and
finite difference primitives of 551 with
independent implementations of the
measurements. Check refinement in space
and time for each. Compare real-space
projectors with Fourier bins. Check energy
and both charges on each ring. Aim for
drift below 10⁻⁵ in mean densities,
refinement and solver discrepancies below
10⁻⁵, and phase reconstruction and
symmetry errors below 10⁻⁸. Use the finer
meshes to assess predictions, including
any failures.
