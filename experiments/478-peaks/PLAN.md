# 478 · Can a small overshoot certify a count range?

[474](../474-aliases/) rules out a fixed number of
noisy pictures without an upper count. Allow a search
that ends on every real input but can take arbitrarily
many trials. Can it still work with independent **clock
errors**, unknown smooth ripples and only brightness?

## Search by replaying the launch

Use [457's wave, push and launch bounds](../457-nodes/PLAN.md).
Write R=5/2, θ=x/R and k=n/R. The unknown integer
count n is at least 10⁶. Add an unknown smooth periodic
angle ψ(x) with the first four derivatives of exp(iψ)
bounded by 1/4 in physical distance. Use the same
launch on each replay.

1. At one fixed position try integers b=10⁶,10⁶+1,…
   in order. Put K=b/R and request time

       t=π/K−1/K².

   Let the actual time τ differ by at most .01/b².
   Read the raw squared length with absolute error at
   most .01/b². Multiply by exp(t/2) using **nominal**
   time to get the report Ĵ.
2. Stop at the first

       b²(Ĵ−1)>2.

   Predict b is either n−1 or n.
3. Set N=2b. Use [471's three-site reading](../471-early/)
   at time πR/(4N). Allow the simultaneous raw errors
   there, .004/N in brightness, .005 in physical
   position and .004/N² in time. Predict the exact
   count after rounding.

We assume exact arithmetic. The search uses at most
n−10⁶+1 single-site readings then three final readings.
The requested times get **earlier**. This needs
reproducible launches or equivalent access to the same
evolution. The rule uses the positive integer count
and has no input-dependent upper bound supplied to it.

## Make the early-time bound sharper

At any trial 0<τ<8·10⁻⁶. Set

    Δ=[ψ(x+τ)−ψ(x−τ)]/2,    S=ψ′(x+τ)+ψ′(x−τ),
    z=kτ+Δ,                  s=sin z,       w=cos z,
    A=exp(−τ/2),             B=1+5(1−A)/16,
    c=−1+17τ/32−3(1−A)/4,   V=ks−cw,
    J=exp(τ/2)|u(τ,x)|².

Here |Δ|≤τ/4, |S|≤.5, 1≤B<1.000002
and −1≤c<−.99999. We claim

    |k²(J−1)−D₂| < 40/k,                                      (1)
    D₂=B w²−V²+c²s²−A s²w²/4−c S s w.

Keep the actual time in [457's residual bound](../457-nodes/PLAN.md#explicit-error-for-the-whole-ring).
The half integrals now cost at most the same envelope
bound divided by k since all radii are below one.
Thus the field error times k³ costs at most

    (1+12+64τ) cosh(√3 τ) < 13.01.

Dropping third order adds one. As in 457 the two
lengths before squaring are below 9/8. Including the
omitted products gives (9/4)·14.01+4+4/k<40.
This estimate holds even at early trials with n much
larger than b.

### Rule out all large multiples first

If |V|≥2 the right side for k²(J−1) in (1), including
the error, is negative using |c S s w|≤.25.
Otherwise |s|≤3/k, so

    k²(J−1) < 1.000002+9/k²+1.5/k+40/k < 1.001.

In particular J<1.001 for all trials. Thus
|Ĵ−J|<.02/b². Indeed the raw error is multiplied by
less than 1.001 and the time factor exp((t−τ)/2)
differs from one by at most 1.001·.005/b².
At a trigger we must therefore have

    1.98(n/b)²/R² < 1.001,     so n/b<1.9.                    (2)

No bound on n/b was assumed to get (2).

Now let a=n−b≥2 and y=n/b. If this trial triggers,
1≤y<1.9 and

    k(z−π) ≥ y[πa/R−1.0016y−.786] > .7.

Indeed k²|τ−t|≤.0016y² and k|Δ|≤πy/4 since
τ<π/K. For a=2 use y≤1.000002. For a≥3 use
y<1.9. Also z<1.901π. If z−π≤.01, then
k|s|>.69 and c w>.99, so |V|>1.6. If z−π>.01,
use |s|>.009 to get the same conclusion. But then
(1) gives k²(J−1)<1.000002−1.6²+1+.25+.0001<0.
Thus no trial with b≤n−2 triggers.

## Only the last two candidates matter

For a=n−b equal to 0 or 1, put d=ψ′(x). Then

    |b²(Ĵ−1)−R²[1−π²(a/R+d)²]| < .08.                        (3)

Here is the error accounting. Write y=n/b≤1.000001
and χ=k(z−π). Since |ψ″|≤.25 by 457's assumptions,
|Δ−τd|≤τ²/8. From the definitions,

    |χ+1−π(a/R+d)|
      ≤ π(y−1)/R + (y²−1) + .0016y²
        + [π(y−1)+y/K+.01k/b²]/4 + kτ²/8 < .00162.

Use kτ≤πy for the last term. Hence |χ|<3.1.
We have V=−k sin(χ/k)+c cos(χ/k), so

    |V+π(a/R+d)| < .00162+.00001
                         + (3.1³/6+3.1²/2)/k² < .0017.

Replacing V² by π²(a/R+d)² costs less than .007.
The remaining changes in (1) from replacing B w² by
one and dropping the small terms and the remainder
cost less than .0002 in total, using |s|≤3.1/k.
Divide by y² and multiply by R². Since the absolute
target before this multiplication is below four,
and 1−1/y²<.000003, the total cost including .02
for measurement is below .08.

At a=0 the right-hand target in (3) is at least
R²(1−π²/16)>2.08. Thus b=n always triggers if reached.
At a=1, d≤−.15 also guarantees a trigger, while
d≥−.13 rules it out. In between, even the sign of a
small clock error may matter. The final three readings
handle both outcomes since b≤n≤b+1 implies
N/2≤n≤N. In particular, N≥2·10⁶. The [raw budget
in 471](../471-early/PLAN.md#raw-brightness-and-position)
then bounds normalized reading errors by .01/N,
so the final count error before rounding is below
.019+R·.185<.5. This is a separate observation
with its own error allowances.

## Finite checks

Use n=1000001,2000000,14930352,10⁹,10¹² in order.
At each count take profiles p=0,…,4 of the form
ψ=δ sin(2θ) with δ respectively

    0,   .26,   −.26,   −.15,   −.171875.

All meet the derivative conditions by [471](../471-early/PLAN.md#two-sites-at-opposite-ends).
At θ=0 use s=−1,0,1 in order. At each trial b=n−1,n
fit the full allowed errors with τ=t+s·.01/b²
and raw reading error −s·.01/b². Write 75 rows to
`tests.csv`

    n,p,s,early_low,early_high,own_low,own_high,first

Use (1) and the true versus nominal time factor.
Give bounds on b²(Ĵ−1) at b=n−1 then b=n. Round
outward in units of 10⁻⁹. Decide before rounding.
Give first=n−1 if certified early, n if certified
at the second only and −1 if unresolved. Predict

* all own lower bounds above two, including at
  settings where the search would already have stopped,
* first=n−1 for p=2 and for p=4 with s=−1,
* first unresolved for p=4,s=0 at n=1000001,
* first=n in all other cases.

Check the upper and lower estimates in (3) as well.
The tables skip trials already excluded by the proof.
The final count conversion is covered by the separate
471 checks.

### Omit the velocity correction

For each n and p above, take b=n but request t=π/K
without the −1/K². Use exact times and readings.
Save 25 rows to `controls.csv` in order

    n,p,low,high,trigger,shots,bits

Give the bounds in the same units as before. Predict
trigger=1 for p=2,3,4, zero otherwise. Use −1 for
unresolved. Thus we expect the uncorrected request
to miss even the pure launch at the intended trial.
For the **original** rule give the upper bound on
the total number of readings and the least integer
z≥0 with 2⁻ᶻ≤.004/(2n)², enough for all the clock
allowances through the final picture. Predict bits
above 88 for n=10¹².

Use two independent standard Python calculations.
The driver uses Machin's formula, Taylor sine, cosine
and exponential series and the squared term of (1).
The checker uses the arctangents of 1/2 and 1/3,
reciprocal exponential, angle addition and the
expanded brightness using double angles. Check the
scalar estimates with rational bounds including
the search and final accuracy budgets. Certify all
rounding and comparisons. Retain every miss. Leave
disagreement or inadequate precision open. Verify
every row by default with extra reporting under
`--details`.
