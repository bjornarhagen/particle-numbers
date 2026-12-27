# 289 · What one early image determines

**Nine exact intensity readings can determine the eventual
winding magnitude whenever it exists. Eight can
miss that distinction.** This concerns a known equation and
initial field, a real launch of degree at most two and amplitude
at most four, and a sufficiently early image.

Use θ=x/4 on the 8π ring and start with u=1 and u_t=i v(θ).
For the damped wave of [156](../156-persist/), a single image
at any positive t≤2⁻²⁴ determines this v up to sign at **any**
nine distinct labelled sites. On a regular nine-site grid
t≤1/512 suffices. These are conservative times.

| Number of readings | What can happen |
|---|---|
| Nine | Recover v up to sign. Conjugation reverses winding and keeps all intensities. |
| Eight specially chosen sites | At each positive t≤2⁻⁵⁶ two launches can agree yet have eventual windings −1 and 0. |
| Eight equally spaced sites | A cosine and sine of frequency two can agree for every time. Both have winding zero when regular. |

For the middle row fix the eight **sites** by solving

    [2 sin θ + 1.1723 sin(2θ)]² = .05².

The two launch functions can depend on t. They stay within
2⁻⁵⁶ in sup norm of the displayed sine sum and the constant
.05, respectively. The proof combines a contraction with
[253's winding certificate](../253-span/) and an energy bound.
Alternatively fix those two **launches** exactly. For every
positive t≤1/512 some eight sites agree, now possibly moving
with t. These examples prove nine is sharp for a guarantee
over all site placements. They leave open which other
eight-site placements determine magnitude.

## Why an early image works

For degree at most d the exact launch count is **4d+1** in
this early-time setting. The leading scaled intensity change
is v². Two candidate launches give the product (v−w)(v+w)
as their leading difference. Its zeros can occupy all 4d
sites. Splitting those sites into two blocks lets us adjust
the launches so that the full nonlinear readings agree there
for all sufficiently small positive times, with a different
pair allowed at each time.

The extra site works because the nonlinear correction is small
compared with the **product** of the two factor norms. Counting
zeros on a complex annulus makes the time bound independent
of spacing. Clustering still affects noise tolerance. See
the [proof and error bounds](PLAN.md). Exact identification
fixes the future up to conjugation. It neither computes that
future nor proves that all launches settle.

## Reproduction

From this directory run `python3 shutter.py` and then
`python3 check.py`. The [bounds](bounds.csv) give the least
exponents j making the two sufficient tests pass at t=2⁻ʲ,
with B=4. Smaller exponents give longer times. The
[controls](controls.csv) cover the derivative, separation
and energy estimates. Both implementations passed all 12 degrees and
22 controls. For d=2 the dyadic tests even allow t≤2⁻²³ at
arbitrary distinct sites and t≤1/128 on the regular grid.
The checks address the arithmetic of
the proof. They do not simulate an image. No numerical pilot
was used.
