# 643 · Does scaling a real outgoing wave work?

[639](../639-copy/) prepared the
third source afresh. Its speed per
unit radius depends on its launch
intensity. Does scaling an existing
wave give the same result? This
follow-up to the preliminary test
uses the same clock, field equations,
δ=.01, X=Y−s and energy thresholds.

## Candidate implementations

Use T=π/√2. Start the contacts h
long at times 0,T+u,2T+u+v. Read
R=√(E/2)/(δh) after the third
release, reporting 0 below .5,
+1 between .5 and 1 and −1 above
1. Count ties as errors. Keep all
inputs identical through the first
two contacts. Take g=1/32 unless
specified. Scaling means multiplying
the wave and its velocity by √g.

| Mode | Supply for the third contact |
|---:|---|
| 0 | Fresh rotating launch with intensity gδY as in 639 |
| 1 | Scale a duplicate of the original second launch |
| 2 | Scale the actual second outgoing state and hold it frozen |
| 3 | Let that outgoing state evolve freely, then scale it |
| 4 | Scale the outgoing state first, then evolve it freely |
| 5 | As 3 with g=1/64 |
| 6 | As 3 with g=1/48 |

Free evolution lasts T+v−h
under b″=(1−16|b|²)b for source b.
Model each scaling as an imposed
instantaneous orthogonal split with
an initially zero auxiliary source.
Include the other output, work and
auxiliary energy in the accounting.
All switches and the frozen delay
are externally supplied. No
intermediate reading is allowed
to set any apparatus parameter.

## Predictions before new trials

Modes 0 and 1 have different angular
speeds but they and mode 2 should
have the same short-contact limit.
Expect perfect clean decisions at
h=1/512 in these modes, with at
least one failure each by h=1/2.
Changing the launch velocity should
change short scores only at order
h² or smaller. Check this in modes
0 and 1 as h changes from 1/512
to 1/64. Report score differences,
including any classification flips.

Modes 3 and 4 can change intensity
during the gap even as h→0. Expect
mode 4 to fail at h=1/512 even
without clock errors. Mode 3 might
still pass. Use energy and angular
momentum to bound all possible
free-flight intensities in mode 3.
Predict that 1/32 allows too large
an intensity at some source phases,
while 1/64 and 1/48 guarantee
correct limiting decisions at ideal
observer timing for every Y∈[4,12].
Distinguish all allowed source
phases from the single actual delay.
Expect both weaker gains to pass
the shortest clean grid. Try to
break them by varying both clocks.

## Output

Use both tables with columns

    j u100 v100 y8 s mode I J K R answer
    supplied split discard source on off outgoing E

Loop over j=1,2,4,8,32,64,128,256
for h=j/512, timing pairs (100u,100v),
y8=32,39,46,53,64,75,82,89,96 for
Y=y8/8, all s=−1,0,+1 at every Y
and modes 0 through 6. Write
tests.csv at (0,0) for 1512 rows.
Write controls.csv at j=1,8,64
only, timing pairs in order

    (−2,0),(2,0),(0,−40),(0,40),(−2,40),(2,−40)

for 3402 rows. Keep keys and answer
as integers. Round other fields to
nearest 10⁻¹². Record third input
I=|b|², J=I′ and K=|b′|². Supplied
counts extra source energy beyond
the first two launches, split is
signed splitter work, discard the
unused output energy at the split.
Source is the third incoming free
energy, on/off signed switch work,
outgoing the third free energy on
release and E the receiver energy.

Use standard Python with direct
complex Runge–Kutta integration.
Replay with 632's Taylor intensity
equations. Use two resolutions
each, require identical decisions,
energy and angular errors below
10⁻⁸ and differences below 10⁻⁷
in each reported physical value.
Check rounding effects separately.
