# 636 · Can a third pulse implement the timing test?

Continue [635](../635-delay/). Keep
its intensity units δ=.01, X=Y−s,
Y in [4,12], Ω=√2 and half-period
d₀=π/Ω. Use the same uniform waves
and physical launch prescription for
all contacts. Durations are h. The
first interval between starts is
d₀+u with |u|≤ε. Add a fresh third
contact of known intensity 12δ
starting d₀+v after the second starts.
Neither timing depends on any reading.
Only observe free C energy E after
the last release.

## Predictions before calculation

* For v=0 expect the scaled
  R=√(E/(2h²δ²)) to tend to
  |12−z| of 635 with z=Y−X exp(iΩu).
  Seek the same optimal short-time
  timing radius as the two-coordinate
  decoder. Identify what the physical
  reference supplies. Include energy
  costs, the need for a second clock
  and whether energy alone can be
  read later.
* Fix ε=.4. For unknown |v|≤η≤.1
  put a=ε/√2, b=√2η, r=12−s.
  For each label conjecture the
  exact limiting range [m_s,M_s],

      m_s=12 cos(a+b)−s cos a,
      M_s²=r²+576 sin²(b/2)
             +48 r sin(b/2) sin(2a−b/2).

  Seek sharp limiting tolerances
  for fixed thresholds below and
  for any reader of the released
  energy. If ranges overlap strictly,
  try to prove actual scalar collisions
  for all sufficiently small positive h.
  These claims would concern energy
  alone, not the full release state.
* Before any run fix the two score
  thresholds at nominal v=0,

      T₁=(11+12 cos a)/2,   T₂=(12+13 cos a)/2.

  Read + if R<T₁, − if R>T₂,
  else 0. Predict perfect nominal
  direction at h=1/64, and failures
  with larger contact or clock errors.
  Check robust correctness with ±.05
  score noise. Keep every miss.

## Tables

In tests.csv iterate

    j,s,k,u5,site

with j=1,2,4,8,16 for h=j/64,
s=−1,0,1, k=−4,…,4 indexing

    v=sign(k) [0,1/64,1/32,1/16,.1]_|k|,

u5=−2,0,2 giving u=u5/5. For
site=0,1,2 use Y=4,8,12, shared
by all labels. For site=3 use

    Y=s/2+6 sin(a+√2|v|)/sin a

to test the conjectured minimum.
This fourth site is label dependent.
Give its diagnostics separately
from the balanced comparisons.

For 1620 rows append

    Y,limit,score,answer,before,ref0,on,off,ref1,energy,later

where limit is the short-contact
prediction with actual offsets, score
is measured R and answer the signed
decision. Store the free observer
energy just before the reference,
the reference's free source energies,
signed on/off work, final free C
energy and free C energy three
units later.

In controls.csv use the same columns
with code replacing k as third key.
Use j=1,4,8, all signs and u5, only
sites 0,1,2. Set v=0. Codes 1–5
replace reference intensity in units
of δ by 0, 11.88, 12.12, 11.4, 12.6
respectively. These 405 rows test
removing the reference or scaling
its intensity by ±1% and ±5%.
Keep the same thresholds.

Give keys and answer as integers,
other columns to 10⁻¹². Use standard
Python and the two independent 632
solvers, at two resolutions each.
Check absolute agreement and
refinement below 10⁻⁷, identical
decisions and energy balance through
each switch below 10⁻⁸. Report
the timing and precision limits and
any changed settings.
