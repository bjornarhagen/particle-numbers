# Change the units before changing the machine

Experimental · [One-step limit](SHEAR.md) · [Scale search](units.py) · [Exact corner tests](corners.py)

**After 100 additions of ±1, a fixed change of units raises the safe final coordinate error from about 6.22×10⁻²⁴ to 0.00151.** Both cases start from (0,1), use one fresh coordinate per step and measure both final coordinates. The choice of units changes the rotations as well as the final reader. Merely magnifying the plot after the fact cannot do this.

## A fixed reading for a bounded run

Let N be the number of steps. Choose a positive scale r once at launch and read r x/d throughout. Adding ±1 now uses a shear with b=±1/r. Use the [largest positive gain](SHEAR.md) k in the same active-coordinate convention. After N steps,

    d = kᴺ,     x = d S/r,     k = exp(−asinh(1/(2r))),

where S is the sum of the instructions. The denominator is independent of their signs.

With an additive error of magnitude at most δ on each final coordinate, the absolute reading error is at most (r+N)δ/(d−δ), provided δ<d. All positive instructions with a positive numerator error and a negative denominator error attain this bound. The exact threshold for guaranteed nearest-integer recovery without a tie is therefore

    δ < kᴺ / (2(N+r)+1).

## Which scale?

At r=1 the gain is the inverse golden ratio at every step. At r=N use asinh(t)≤t for positive t. The safe threshold is at least exp(−1/2)/(4N+1). No choice of r in this family can raise it above 1/(2N+1). Thus a fixed scale chosen in advance for this horizon changes the decay from exponential to inverse linear.

The derivative of the log threshold vanishes precisely when

    r sqrt(4r²+1) = N(N+r+1/2).

The left side divided by N+r+1/2 increases from zero without bound, so this gives the unique maximum. The root lies between N and N+1/6. At N, sqrt(4N²+1)<2N+1/2. At N+1/6 even replacing the square root by 2r gives a larger left side than required. Thus r/N tends to 1 and the best threshold times N tends to exp(−1/2)/4.

| Additions | r=1 | r=N |
|---:|---:|---:|
| 10 | 0.000354 | 0.0148 |
| 50 | 3.45×10⁻¹³ | 0.00302 |
| 100 | 6.22×10⁻²⁴ | 0.00151 |

Entries are rounded thresholds. Use a strict margin below the formula for a guarantee. These results assume exact rotations and an error only at the end. A [separate test](NOISE.md) perturbs every step. The result does not apply to unrestricted multiplication. For example multiplying the reading by 2 with a single active block requires a scaled diagonal map with denominator gain at most 1/2 for every r. A reader that knows the exact denominator or exploits parity is a different experiment.
