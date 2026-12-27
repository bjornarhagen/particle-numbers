# 549 · Can the interaction compute a convolution?

[546](../546-density/) stored data in a
collection of angular modes. Now allow
them to interact under [540's equation](../540-tail/PLAN.md),

    uₜₜ = uₓₓ + u − uₜ/2 − |u|²u,    x=(5/2)θ.

The arrays below are new initial data.
Will the local cubic interaction write
all pairwise sums of products into an
empty band, with no multiplication in
the measurement itself except by fixed
reference factors?

## Proposed operation

Take L≥2 and two arrays a,b of length L
with entries in {−1,0,1}, zero outside.
Write eₙ=exp(inθ). Set

    f = 1 + Σ (aⱼ e₂L₊ⱼ + bⱼ e₈L₊ⱼ)/L,
    u(0) = f,        uₜ(0) = −5f/4.

The summation is over 0≤j<L. In modes
10L+r, 0≤r≤2L−2, predict

    uₜₜ(0) at mode 10L+r = −2 Cᵣ/L²,
    Cᵣ = Σ aⱼ bᵣ₋ⱼ.

Look at the possible sums of two launch
frequencies minus a third. The intended
triples use both data bands and subtract
the constant, in either order. Check the
other bands for interference.

### A finite-time reader

Set h=1/(128 L²), G=h²/L² and M=32L.
At one time t near h read the complex u
near θⱼ=2πj/M for 0≤j<M. For each output
form, with yⱼ the measured values,

    Dᵣ = −Re meanⱼ [ yⱼ exp(−i(10L+r)θⱼ) ] / G.

Return the nearest integer, ties up.
Predict |Dᵣ−Cᵣ|<.45 for all r, including
the following errors simultaneously.

* The launch errors in u and uₜ have
  combined sum of absolute Fourier
  coefficients at most G/32.
* The common measurement time obeys
  |t/h−1|≤1/(128 L).
* Each position can move by G/(1024 L)
  radians. Still demodulate at θⱼ.
* Each reading can move by G/8 in the
  complex plane, including any rounding.

Try a continuum proof. Set U=exp(t/4)u
to remove damping and use the integral
formula for the free wave. Control
the sum of absolute Fourier coefficients
of U by four. Approximate the integrated
source by its initial value times t²/2.
Seek a remainder below

    23 t³ + 248 L² t⁴

for the ideal launch. Budget the four
errors separately. Include aliasing from
all frequencies in the remainder. No
speed or resource advantage is assumed.

## Trials

For L=2,4,8,16,32 use four input pairs,
in order. For 0≤j<L let δⱼ=1 only at j=0
and zero elsewhere.

| pair | aⱼ | bⱼ |
| ---: | --- | --- |
| 0 | δⱼ | δⱼ |
| 1 | 1 | 1 |
| 2 | (−1)^j | 1 |
| 3 | (j mod 3)−1 | ((j²+2j+2) mod 3)−1 |

For each use σ=0,−1,+1 in order. Add
σ G e₁₀L/32 to the initial position,
leave the velocity unchanged, set
t/h=1+σ/(128 L), shift all sites by
σ G/(1024 L) and add measurement error
σ G exp(i 10L θⱼ)/8. The readout uses
the original h,G. Predict every output
correct and the largest absolute error
over the whole menu above .15.

In tests.csv give 60 rows in L,pair,σ
order, σ innermost.

    L,pair,sign,sites,frac,direct,fft,first,middle,last,miss,error

Give M and the least number of fractional
bits guaranteeing rounding error ≤G/8
for independent nearest rounding of both
real components **if it uses the entire
measurement budget**. Include L² integer
products for a direct method, then the
complex products for three radix-two
transforms of length 2L and 2L pointwise
products, excluding scaling. Give the
decoded integers at r=0,L−1,2L−2 and
the number of errors on all 2L−1 outputs.
Round the largest absolute error before
decoding to integer units of .0001,
nearest, ties up.

## Controls

Use pair 0 and σ=0. In controls.csv give
25 rows in L then code order.

    L,code,sites,first,miss

Change only the stated part of the trial.

| Code | Change | Predicted first decoded output |
| ---: | --- | ---: |
| 1 | Remove the constant from f and its velocity | 0 |
| 2 | Switch off the cubic term | 0 |
| 3 | Sample at M=16L | 2 |
| 4 | Add 3G exp(i 10L θⱼ)/4 to each reading | 0 |
| 5 | Round each component of raw u to 24 fractional bits | 1 at L=2, wrong at L=32 |

In 3 look for mode −6L reaching the same
samples as 10L. In 5 take nearest with
ties up. Report every outcome, with no
intermediate forecasts for code 5. A
miss here tests this reader and layout,
without excluding other decoders.

## Independent routes

Use standard Python. For the driver try
Fourier collocation with 64L sites,
pointwise cubic force and RK4, with two
then four time steps. For the checker try
the continuous Fourier time series through
degrees four then six, forming the cubic
coefficients by sums of products without
periodic wrap. Use alias sums to evaluate
the exact grid projection of each numerical
approximation. For control 5 materialize
the raw samples before rounding, exploiting
the 32-site repetition if useful.

Check all coefficients against ordinary
integer convolution. Seek change below
5·10⁻⁶ in the unrounded estimates on
doubling steps or adding two degrees,
apart from the discontinuous control 5
where we compare decoded integers. Seek
agreement in every displayed cell between
the finer methods. Keep missed predictions,
flag unresolved comparisons and distinguish
the analytical claim from the accuracy of
the numerical routes. Replay all rows by
default with --details for extra reporting.
