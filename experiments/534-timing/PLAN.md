# 534 · Let the camera choose the final peak

Can [531](../531-pilot/) discard its bit
by using more temporary measurements?
Keep its waves, gates and allowed first
reported maximum b₀, at an unknown index i.
Use n≥10⁷ with no ceiling and continuous raw
brightness error at most n^(−3/2). Restrict
the extra phase at this camera by

    |RΔ′(t)|≤.05 for T−.121≤t≤4.5.

Here R=5/2, T=πR/2, F=exp(−T/2), k=n/R.
The local average slope can also be used
if the same bound holds on its mean over
the actual interval between saved centers.
Do not assume this bound for general 531
waves. A wider class can obstruct any
such rule, a separate question in 535.

## Measurement

Run the complete 531 protocol inside the
camera, including its reader. Thus from
b₀, the very next peak b₁ and a temporary
peak at offset m from b₀, learn n. Keep
counting without slips. Use A=40000 and
for integer q≥1 write p=floor(q/A),
j=q−pA. Define

    z_q = p+.16+.52j/A+.16 1{j≥A/2}.

Choose q by q z_q ≤ n < (q+1) z_{q+1}.
Save b at offset q from b₀, advancing
q−m further returns after the temporary
peak. Transmit **only b₀ and b**, unchanged.
No times, indices, bits or auxiliary heights
reach the reader. As in 531 assume exact
operations on the stored heights.

## Reader and predictions

Put X=πR/[2 log(b₀/b)]. Seek the unique
integer N≥10⁷ and positive integer q with

    q z_q ≤ N < (q+1) z_{q+1},
    |q X−N| < .075.

Return N and round N/2−2N log(b₀/F)/(πR)
for the first index i. Predict recovery of
all three integers. The wait should satisfy

    198√n < q < 202√n.

The 531 temporary peak should precede this
wait. All swings should finish before 4.5.
Seek an extension of [510's estimates](../510-quarter/README.md#a-smaller-error-through-time-four)
to this horizon, giving true peaks within
relative 2/k² of their center dampings and
one gate report per return. Try for a log
coordinate error of 19.1 n^(−3/2) and
a contribution below .025 to |q X−n|.

For uniqueness, z_q increases in steps of
at least .52/A. Show that candidate waits
can differ by at most two and that any
overlap lies close to z_{q+1} of the
smaller wait. These values avoid both
integers and half-integers. Predict that
using z_q=q/A instead allows distinct
pure counts with identical transmitted
heights, despite perfect counting.

## Reports

In tests.csv use n in the following order

    10⁷,10⁷+1,10342399,10342400,10942799,10942800,102334155.

The four middle counts lie on either
side of the thresholds for q=640000 and
660000. Use case=0,1,2,3,4 in order at
angular site zero. Take the following
phase perturbations ψ(θ) at angular
distance θ from the site

    0, .025 sin(2θ), −.025 sin(2θ), .2 sin θ, −.2 sin θ.

Then take a=−119,0,19 and σ=−1,1 in
order. Start at the nearest index i to
n/2+ka/(1000π), breaking ties downward.
For offsets l=0,1,m,q set

    z=π(i+l−n/2)/k,   y=z−Δ(T+z)/k,
    report=F exp(−y/2)+sign·.9/n^(3/2)

with sign σ at zero and −σ at all
other offsets. Compute m from the first
two reports, and q from the internal 531
count. Check feasibility against all four
peak enclosures. Use 210 rows in this
nesting, with columns

    n,case,a,sign,i,m,pilot,q,b0,b1,temp,b,wait,count,index

Here pilot is the internal count. The
last three fields are the decoded q,N,i.

For controls.csv use the naive thresholds
z_q=q/A and p=16,18,20,32 in order. For
each compare q=pA−1,pA in order and take
pure n=pq with i=n/2. Use exact center
damping F exp[−πR l/(2n)] at offsets
0,1,m,q. Predict both pilots give the
correct counts, which select the indicated
naive waits. The two outer heights match
exactly. Give eight rows with fields

    p,n,m,pilot,q,b0,b1,temp,b

## Checks

Use guarded standard Python arithmetic
and independent checks of the measurement,
all rows, and the analytic inequalities.
Round displayed heights down in units
of 10⁻³⁰. Use unrounded values for all
decisions. Replay all rows by default
with extra output on --details. Keep
missed predictions in the report.
