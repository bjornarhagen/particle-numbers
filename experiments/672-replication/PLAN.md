# 672 · Independent replication on fresh paths

The project requested a
confirmation after [671](../671-timescales/).
Freeze its training choices. Do
the gains hold up on many more
unseen histories? Keep the same
nonlinear couplings while replacing
only the input receiver by a linear
oscillator. Check whether a change
in the read threshold already
captures the gain. No tuning or
selection in this study.

## Independent seed groups

Take seeds 672201…672248. Per
seed, arm and starting combination
initialize random.Random(seed)
and run 16,384 steps. Use all four
combinations of initial rate and
law, sharing draws across paths
and arms. Always draw in order

    rate = randrange(8192)
    switch = randrange(4000)
    Y = 4.31 + randrange(8)
    s = randrange(3)−1
    ticket = randrange(40)

After step zero flip the rate if
rate<j and then flip A/B if switch
is below the resulting rate in the
table. Map ticket to q=−2,…,2
in order with masses (1,16,6,16,1)
in A and (4,4,24,4,4) in B.
Use X=Y−d with d=s−q.

    arm    j      rates in 1/4000
     1     1      1,80
     2     1      2,60
     3    64      1,80

## Fixed readers

Sensor 0 uses 654's D,W on its
h=1/64 grid, checked against the
659 enclosures. Sensor 1 uses
D=W=d sin(√2 h)/(√2 h) from
the linear control of 668 with
the same square pulses and timing.
Start m=u=0, v=.026. For each
sensor use the current state to
score D+.5+(m−i/32)/2 at cuts
±.5, ties miss. Use i_low at
v≤.026 and i_high above. Both
split readers receive the **same
cue** and two threshold constants.

    rule     k   i_low  i_high
      0      0     4      4
      1     20     4      4
      2      0     2      2
      3     16     2      2
      4      0     3      2
      5     16     3      1

Only after scoring update from
the observed pair

    x = cos(π W)
    t = clip((v−.019)/.016,0,1)
    a = .95+.046875 t²(3−2t)  if k=0
        1−k/640              otherwise
    m_new = a m + (1−a)x
    u_new = .99u + .01x
    v_new = .9995v + .0005u_new².

Sensor 2 uses arithmetic parity
history in a four-state probability
filter over the hidden law and
rate. Rule 0 knows the arm's
parameters. Rule 1 always assumes
arm 1. Add .75 to current d at
prior odds of A above two, zero
otherwise. Use the same cuts.
No realized rates, laws, labels
or future inputs go to any reader.

## Results and safeguards

At each history average predictions
over 120 equally weighted fresh
label and ticket combinations at
the current Y and law. Advance
only on the sampled pair. Record
sampled hits too. In tests.csv
write 2,016 rows ordered by
arm,seed,sensor,rule

    arm seed sensor rule cases hits expected lower upper

Use cases=65,536. Divide expected
and bounds by 120·cases, hits by
cases. For sensor 0 enclose the
effect of table input errors using
±.000005 on the final score and
±3.1·10⁻⁹ on v before the split
except at initialization. Justify
the allowances. When uncertain
charge zero or every possible
success for each vulnerable d.
Other sensors use point values.

In controls.csv write 864 rows
ordered by arm,seed,rule for 0…5

    arm seed rule differ near

Use differ for total fresh weight
of disagreements between sensors
0 and 1. Count histories within
3.1·10⁻⁹ of the cue cut for
sensor 0 excluding initialization,
the same count in each rule row.

* Primary contrast on arm 1 is
  rules 0 minus 1 on sensor 0.
  Predict a positive mean difference
  exceeding twice its paired
  standard error. 671 measured
  about +.494 percentage points.
* Secondary contrasts 2 minus 3
  and 4 minus 5 test thresholds
  selected in 671. Expect smaller
  advantages than the primary
  contrast. Compare 2 minus 5 to
  test if readout changes suffice.
  Challenge transfer on arms 2,3.
* Expect the linear control within
  .05 percentage points of sensor 0
  in pooled conditional accuracy
  for each arm and setting. Compare
  against the arithmetic priors.
  No claim of a hardware advantage.

Report paired standard errors and
win counts over 48 seed groups.
Keep contrasts sharing paths paired.
Two standard errors are a descriptive
yardstick. Report failures without
changing settings. Use two separate
implementations of draws, updates
and scores. Require exact integer
agreement. Investigate decisions,
group and allowance boundaries
within 10⁻¹² except the stated
initial tie. Use no 671 outputs
as inputs to either calculation.
