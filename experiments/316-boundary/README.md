# 316 · The answers at all four boundaries

The [earlier timing map](../312-regions/) left four exact
offsets unresolved. The real crossing in the original wave
approaches its final position **from the right**. This small
displacement decides all four answers.

Use the angle θ from 312. The numbers a and b are the two
roots of the integral J there. Each row refers to an exact
angle, including the roots themselves.

| Angle θ | All possible defined windings |
| --- | --- |
| π/2 or 3π/2 | −1 |
| a ≤ θ < b, apart from the tick above | −1, 0, +1 |
| a+π < θ ≤ b+π, apart from the tick above | −1, −2, −3, … |
| Everywhere else | Every integer |

The first restricted arc **includes its start**. The second
one **includes its end**. The root locations still have the
same numerical bounds as in 312. Knowing the answer at a
root does not tell us which side of it a nearby decimal lies on.

## Which observations does this cover?

On the ring of length 8π start with

    u(0,x) = 1,     u_t(0,x) = i [2 sin(x/4)+sin(x/2)+P_x(x)].

The unperturbed launch has P=0. Choose any fixed finite
number of low frequencies to keep exactly as in that launch.
Allow smooth real periodic P with no cap on peak speed.

1. Choose a fixed offset τ in a cycle. Its angle is
   θ=(2π+τ)/4 modulo 2π.
2. Take the observation time T=8πk+τ for a sufficiently
   large integer k for that offset.
3. Set any sufficiently small positive upper bound for
   (mean |P|³)^(1/3), at most 2⁻⁴². This bound can depend on T.

Each listed answer can use its own P. A zero leaving the
winding undefined is possible at any of these times apart
from the ticks. Every launch eventually keeps −1. There
is no numerical first k here and no common starting cycle
for all choices of offset follows from the proof.

## Why the side matters

[Study 299](../299-transient/) traces two incoming paths
to a crossing of the vertical axis by the original curve.
That crossing is near position 2π. A change in position
advances one path's arrival angle and delays the other's.
Exactly at a boundary one of the two infinite-time tests
reads zero. We need the sign at a finite observation time.

Two effects compete. Stopping the integral at T costs at
most a constant times exp(−T/4). The displacement of the
crossing decreases more slowly, at a rate about exp(−0.159T).
We prove that its leading coefficient is strictly positive.
Since both roots have nonzero slope, the displacement
eventually decides the sign. [Study 306](../306-pair/)
then gives the sets in the table.

## How we verified the displacement

The [proof](PLAN.md) separates one slowly decaying part of
the original solution. In its sign convention a **negative**
coefficient C places the crossing to the right. We bound C
from six different starting times, allowing for all omitted
future motion. The magnitudes use different time origins.
Only the signs need to agree.

| Start time | Upper bound on size H | Bounds for C |
| ---: | ---: | ---: |
| 52 | 0.000204 | H too large |
| 56 | 0.000108 | H too large |
| 60 | 0.000057 | H too large |
| 64 | 0.000031 | −0.00001923 to −0.00001194 |
| 68 | 0.000016 | −0.00000928 to −0.00000723 |
| 72 | 0.000009 | −0.00000466 to −0.00000408 |

H bounds the error from the limiting twist in a norm
including the velocity. The tail proof requires H≤0.00005.
See the [unabridged bounds](capture.csv) in units of 10⁻¹².
The old error estimate from [156](../156-persist/) first
lost its guarantee at extension step 276, at time 54.5.
An estimate adapted to the final twist worked through
all [416 steps](steps.csv).

Run `python run.py 316` to reconstruct the extension.
The default `python -B experiments/316-boundary/check.py`
checks the joins, error propagation and all six decisions.
The full check also needs

```sh
python -B experiments/156-persist/check.py --replay
python -B experiments/168-scale/check.py --replay
python -B experiments/316-boundary/check.py --replay --details
```

The last command independently substitutes every new
polynomial into the full wave equation. It retains the
error from frequencies outside the numerical cutoff.
