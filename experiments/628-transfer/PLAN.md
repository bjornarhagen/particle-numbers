# 628 · Can the new answer persist after contact?

In [623](../623-observer/) the sign
of a spatial contrast reversed on
some delays, including a failure at
the shortest probe. Change how the
unknown orientation enters the first
encounter. Seek a single threshold on
a conserved quantity after the second.

## Training and probe

Use 623's fields, schedule and k=π/3.
Now send a real traveling launch of
orientation r, unknown to the reader,

    v=V=[1+cos(kx)]/4,    v_t=−r V_x.

Do not add a reference wave. This
training preparation supplies a
physical direction tied to the source.
A traveling launch means just the
displayed data. The wave is free to
distort and recoil. The observer C
starts at one at rest. Discard v after
contact time h, carry C,C_t through
free flight d. Keep the fresh encounter
of 623 with

    v=A exp(iθ kx+iπ/7),   v_t=i s ω v,
    ω=√(1+k²+16A²).

Take fresh contact duration t and
set h=t²/4, before either encounter.
Use the sign s as the fresh label.
The nominal orientation is r=θ.
Neither a controller nor decoder
may inspect the record between
encounters. Include deliberate
mismatches and perturbations.

Release and read only the absolute
observer momentum |P|, where
P=−mean C_t C_x. The prearranged
threshold is

    μ=h⁴ mean[((V²)′)²]/3

for nominal V. Read + if |P|<μ,
− if |P|>μ. Count raw distances
≤10⁻¹⁶ as undecided. Also report
the effect of requiring 10⁻¹²
distance. Distinguish the input
timing cost from clock dependence
of the output after separation.

## Predictions

* Expect signed training momentum
  r μ+O(h⁶) that persists through
  free flight. Seek a short-time
  theorem for any fixed delay range
  bounded away from zero and infinity.
* With J=θ kωA², q=V² and
  L_d=sin(d√(2−∂xx))/√(2−∂xx),
  predict, as t decreases to zero,

      (μ−|P|)/(h²t⁶) →
          (512/720) r s J mean[((L_d q)′)²].

  Check the even-in-s baseline,
  including the observer mean and
  recoil. The two harmonics in q
  should avoid simultaneous nodes.
  Check independent translations
  and global phases analytically.
  The asymptotic read margin could
  cost ten powers of the clock scale.
* Predict the sign rθs on the finite
  nominal trials at d=.25,.5,1 and
  t=.125,.25 including mismatches.
  Stress other delays and larger t.
  Expect some misses from threshold
  errors or incorrect preparation.
  Record signed work, energy and
  momentum changes. Check conservation
  during one additional free unit.
* Test an explanation for the reversals
  in 623 with its original standing
  calibration. Let n=2−r, Ω²=2+n²k²,
  d=π/Ω−βt with h=t²/4 as above.
  Near this node the grating changes
  sign during the probe. For r=θ
  predict the sign of sM from
  β²−β+1/8 as t→0. Seek the same
  reversal in the finite controls.
  Each departure from 623's fixed
  training duration is intentional.

## Tables

In tests.csv use all keys in order

    mode,r,theta,s,time8,delay4,amp100

For mode 0 use all eight sign triples
in ascending order, time8=1,2,3,4,6
for t=time8/8, delay4=1,2,4,6,7,8,
10,14,16,32 for d=delay4/4 and
amp100=18,25 for A=amp100/100.
For modes 1–4 use r=θ, both signs
and both labels, time8=2,4,
delay4=2,7 and amp100=25.
Mode 1 resets C to one at rest
after flight. Mode 2 trains with
zero initial v_t. Modes 3 and 4
multiply V,V_x by .99 and 1.01
respectively without recalibrating μ.

For these 864 trials append

    limit,score,measured,threshold,before,after,
    train0,on1,off1,train1,stored,reset,
    probe0,on2,off2,probe1,observer

where limit is the signed asymptote,
score the scaled threshold distance
above and measured the alternative
using actual |before| instead of μ.
This last one is a diagnostic only.
Give these three in 10⁻¹⁰ units,
threshold and signed momenta before
and after probe in 10⁻¹⁸ units.
Other columns are energies per
length as in 623, in 10⁻¹² units.
Use full precision for decisions.

In controls.csv use 24 standing
tests with keys and columns

    r,s,time8,twiceBeta,D,M,P,scaled

where r=θ=±1, s=±1, time8=1,2,
twiceBeta=0,1,2 in ascending order.
Use 623 phase zero, A=.25.
Store D,M of 623 and final P in
10⁻¹⁸ units, scaled=sM/(h² t⁸)
in 10⁻¹⁰ units.

Use NumPy and both 623 solver
families at two resolutions each.
Seek balance, free energy and
momentum errors <10⁻⁷. Check the
fine decisions and signs against
each other. Seek absolute agreement
on scaled scores <10⁻⁵, on
unscaled fields <10⁻⁷. Keep any
misses, investigate sensitivity of
the weakest signals and document
needed refinements.
