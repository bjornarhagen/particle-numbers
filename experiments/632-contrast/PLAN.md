# 632 · A wave that compares successive observations

Switch from 623's unknown orientation
to an unfamiliar continuous intensity.
Use spatially uniform C,v with the
same free and contact equations and
energy convention. Start C=1 at rest.
Train for h with source intensity X,
fly freely and start a fresh encounter
with intensity Y for h. The contacts
**start** π/√2 apart, half a free
small-oscillation period. Carry
C,C′ directly with no observation
or feedback in between. Remove each
source at its own release.

For intensity Z launch a fresh source

    v=√Z exp(iφ),    v′=i√(1+16Z) v.

Use φ=0 and π/7 respectively. Global
phase should never matter. The launch
itself includes amplitude-dependent
speed. Challenge this with sources
at rest. No novelty decoder may
see either source or its preparation.

## Two questions

Let δ=.01 and label s=−1,0,1 by
Y−X=sδ. For each Y=.04,.05,…,.12
test all three labels equally.
The fresh pulse alone then gives
at most 1/3 accuracy. The training
pulse alone could give 11/27.
Report binary novelty against the
2/3 constant-change baseline too.

1. Read L=−C′/(2h) at release.
   Compare with ±δ/2 to predict s,
   ties going to zero.
2. Read free observer energy E at
   any later time. Predict a change
   when E>h²δ². This loses the sign
   but needs no late clock.

## Predictions

Seek proofs uniform over bounded
positive amplitudes. For the nominal
schedule expect

    C−1=(X−Y−4X²)h²+O(h³),
    C′=2(X−Y)h+b h³+O(h⁴),
    b=−2X/3−14X²/3−8X³+2(1+Y)(4X²+Y/3).

Thus E/h² should approach
2(X−Y)². At equality predict
C′/h³→4X² and E/h⁴→16X⁴.
An offline mixed-difference check
on velocity with the same clock

    C′(X,Y)−C′(X,0)−C′(0,Y)+C′(0,0)

should give 8X²Y h³+o(h³). Show
which effects a linear superposition
already explains. Assess real
backreaction and switch work.

Predict both rules perfect on the
finite nominal grid for h≤1/8.
Expect some misses at larger h.
Bound additive reading error by
each threshold distance, and count
robust correctness with uncertainty
±hδ/4 in C′ or ±h²δ²/4 in E.
Try to break transfer with clock,
duration and preparatory errors.

## Tables

For tests.csv iterate j=1,2,4,8,16
for h=j/32, then y=4,…,12 giving
Y=y/100, then s=−1,0,1. Store 135
rows with columns

    j,y,s,position,velocity,cubic,mixed,novel,
    direction,change,train0,on1,off1,train1,
    stored,probe0,on2,off2,probe1,observer,kick

where position=(C−1)/h²,
velocity=L, cubic=[C′−2h(X−Y)]/h³,
mixed is the mixed difference divided
by h³, novel=E/h². Direction and
change are signed and binary decisions.
Use 623's mean energies including
signed switch work. Kick is the
final fresh intensity minus Y.

In controls.csv use codes 1–12,
then j=2,4 then the same y,s in
each. Only change the specified part
of each trial.

1. Omit first coupling.
2. Reset C to one at rest after flight.
3. Train with .16−Y independent of s
   at fixed Y.
4. Train with X+.01.
5. Use a full period between starts.
6. Advance the second start by 1/16.
7. Delay the second start by 1/16.
8. Advance by 1/4.
9. Delay by 1/4.
10. Shorten the fresh duration by 5%.
11. Lengthen it by 5%.
12. Start both sources at rest.

Keep nominal h in the decisions.
In 648 rows store

    code,j,y,s,velocity,novel,direction,change,
    reset,observer,later

where reset is signed energy change,
and later is free C energy after
another three time units.

Use standard Python, two independent
time integrators and two resolutions
per solver. Give decision columns as
integers from full precision and
other observables to 10⁻¹².
Seek identical decisions, absolute
refinement and comparison errors
below 10⁻⁷, absolute energy errors
below 10⁻⁸ across switches and
free flight. Keep misses and state
any refinements.
