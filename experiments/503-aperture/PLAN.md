# 503 · One reading over an arc

Can a wide detector combine the measurements
of [499](../499-array/) before estimating the
count? We want one scalar and a fixed formula
for every integer n≥0, including zero.

Use the same wave, initial data and bounds.
The ring radius is R=5/2 and physical distance
is x. At the exact time T=.1 form

    y=exp(t/4)u,     Z=y_t+y_x.

Use a response weight w(x) between 0 and 1
whose mean over the full ring is W. Write
⟨a⟩ for the w-weighted mean of a, normalized
by the **actual** total weight. The detector
returns the root mean square r=√⟨|Z|²⟩ with
absolute error at most ε. Put

    reading = nearest integer to R √max(r²−B,0).

Predict the true count in both cases below.

| Coverage | B | ε |
| --- | ---: | ---: |
| W≥.70 | 1 | .0035 |
| W=1 | 1.035 | .020 |

The first case allows any arc of at least
252° with uniform weight on the arc. It also
allows gaps and variable response meeting the
same coverage bound. The second uses uniform
weight over the whole ring. Use exact arithmetic
and allow unbounded sensor range.

## Why a mean square can work

Write k=n/R, d=ψ′ for the starting phase
ripple derivative, and q=k+d(x+T). We have
|d|≤1/4 and the full spatial mean of d is
zero by periodicity. Applying this to the
missing weight 1−w gives

    |⟨d(x+T)⟩| ≤ μ=(1−W)/(4W).

For W≥.70 we have μ≤3/28. Therefore

    max(k−μ,0)² ≤ ⟨q²⟩ ≤ k²+2kμ+1/16.                     (1)

The lower bound uses the square of the mean.
The upper one uses the largest possible d².

At each point [499's characteristic estimate](../499-array/PLAN.md#follow-one-traveling-derivative)
gives

    ||Z|−m(q)| < .000345,    m(q)=|−1+iq+J(q)|.

Use the definition of J and [derivative bounds](../499-array/PLAN.md#why-the-inversion-is-stable)
from that plan. In particular |J|≤.045,
|J′|≤.0133, |J″|≤.005. The root mean square
is a norm on the observed region. Replacing
|Z| by m there costs at most .000345 in the
reported root mean square.

### The first three counts

The nearly constant contribution near q=0
matters most when distinguishing zero from
one. At zero

    J(0)=∫₀ᵀ [17(1−s)/16−exp(−s/2)(1−s)³] ds.

Bounding the exponential by 1−s/2 below and
1−s/2+s²/8 above gives

    .01695 < J(0) < .01701,     .966 < m(0)² < .967.

For |q|≤1.05 let v=−1+iq+J. Then |v|≤1.495.
Half the second derivative of m² is

    |i+J′|² + Re(conjugate(v) J″).

It lies between (1−.0133)²−1.495·.005
and (1+.0133)²+1.495·.005. Since m is
even this yields

    .966 + .965 q² < m(q)² < .967 + 1.035 q².               (2)

At n=0,1,2 the range of q meets this condition.
Let a,b be the left and right sides of (1).
Then the reported r lies in

    [√(.966+.965a)−E,  √(.967+1.035b)+E],
    E=ε+.000345.                                            (3)

The correct rounding window in r is

    (√[B+(k−.2)²],  √[B+(k+.2)²]).                          (4)

Drop the lower limit at zero. Predict (3)
lies strictly inside (4) for both settings
at their stated worst coverage.

### All higher counts

A simpler bound suffices. Dropping J in
the norm costs at most .045. Thus

    √(1+a)−E−.045 ≤ r ≤ √(1+b)+E+.045.                      (5)

Check (5) against (4) at k=1.2. The lower
margin increases with k since k−μ>k−.2≥0
and B≥1, comparing derivatives. The upper
margin also increases. Indeed,

    1+b = (k+μ)² + 1+1/16−μ²,
    1+1/16−μ² > B.

So the derivative of √(1+b) is smaller than
that of the upper limit in (4). Both (3)
and (5) improve as μ decreases. This gives
the same guarantees without an upper count.

## Ways to lose information

### Only a short arc

Observe a uniform arc of width 9° centered
at the site with x+T=0. Compare n to n+1
with launch angle ripples respectively
±.25 sin(2θ) as in [499](../499-array/PLAN.md#ambiguous-reports).
Here θ is the angular coordinate, zero at
the center transported to the launch.
Both slopes differ from k+.2 by at most

    .2(1−cos(2θ)) ≤ .4(π/40)².

Since m is Lipschitz with constant 1.0133,
either wave can report m(k+.2) with error
at most

    .000345+1.0133·.4(π/40)² < .0035.

This gives genuine ambiguity at the allowed
error. It does not identify the shortest
possible arc for recovery.

### Adding the arrows first

Replace √⟨|Z|²⟩ by |⟨Z⟩|. With pure launches,
the wave and Z have spatial dependence
exp(inx/R) at every time by rotation symmetry
and uniqueness. The coherent mean over the
whole ring vanishes for every positive count.
On a uniform arc covering fraction p/q, all
positive multiples of q vanish in this reading.
Thus even without any detector error it can
hide different counts. Our positive result
needs the local derivatives combined at each
point and the squared length taken **before**
spatial integration.

## Checks before running

Test the **bounds** for the full wave. These
are enclosures over all permitted launches,
not sampled heights or runs on a PDE mesh.
In order take the following five settings.

| Case | W | B | ε |
| ---: | ---: | ---: | ---: |
| 1 | .70 | 1 | .0035 |
| 2 | .75 | 1 | .0035 |
| 3 | 1 | 1.035 | .020 |
| 4 | .69 | 1 | .0035 |
| 5 | 1 | 1.035 | .021 |

Within each take n=0,1,2,3,4,5,7,13,34,144,
1000,10⁶,10¹²,10¹⁸ in order. Write 70 rows
in `tests.csv`

    case,n,low,high,margin,certified

Give both ends of (3) or (5) as appropriate.
Give the minimum signed margin to (4), omitting
the lower margin when n=0. Floor all three
to units of 10⁻⁹. Put 1 for strict containment
and 0 for open, using unrounded results.

* Predict all certified in cases 1–3. Predict
  the smallest margin in case 1 occurs at one
  turn and lies between .0003 and .0006. In
  case 3 expect zero turns with margin between
  .0006 and .0009.
* Predict only one turn open at case 4, and
  only zero turns open at case 5. A loose
  bound cannot establish actual failure.

Use the same ordered list of n for each group
of controls below. Write 56 rows in `controls.csv`

    kind,p,q,first,second,low,high,error

* Kind 0 uses the short arc 1/40 and counts
  n,n+1. Enclose the possible common report
  by √(1+(k+.2)²) ± .045. Give the bound on
  required error above. Predict that bound
  lies in (.0028,.0029) for every row.
* Kind 1 integrates the arrows first. Use
  p/q=1/1, 7/10, 3/4 in order and positive
  counts q(n+1), q(n+2). Predict a common
  reading zero with zero error in every row.

Use 10⁻⁹ units, rounding low down, high and
error up. Use two standard Python routes with
rational enclosures. The driver uses integer
square roots and moments of the cubic. The
checker uses bisection and direct polynomial
integration. Verify every entry and the scalar
bounds. Report insufficient precision as open
and retain all missed forecasts. Support a
short replay and extra output with `--details`.
