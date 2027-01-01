# Can the same viewpoint handle subtraction and division?

Experimental extension · [Packet rule](WEIGHT_COST.md) · [Pair operations](subtraction_view.py) · [Nested programs](signed_controls.py)

**Yes for rational answers, with extra structure.** The original four-species packet alone supports pooling and multiplication. For subtraction use signed counts. For division keep a numerator packet and a denominator packet. The same fixed perspective then works for all four operations and the results can go straight into another gate.

## Why a new representation is needed

The [positive reading](WEIGHT_COST.md) w of the original packet takes nonnegative integer values. Subtracting a larger answer or producing 1/2 is outside that range. Even allowing arbitrary rational coefficients in one packet does not make every nonzero visible number invertible in the full product. The packet I+A reads seven under w, but zero under u. A full inverse would require 0·u(inverse)=1.

## A construction with no intermediate division

Keep signed packets (a,b) with w(b) nonzero. Read W(a,b)=w(a)/w(b). Each operation below uses the original packet multiplication in the displayed order and componentwise signed addition.

| Operation on (a,b) and (c,d) | Result |
| --- | --- |
| Add | (ad+bc, bd) |
| Subtract | (ad−bc, bd) |
| Multiply | (ac, bd) |
| Divide when w(c)≠0 | (ad, bc) |

Applying w to each product proves the four identities. The observer never has to decode and rebuild the scalar between gates on a valid input domain. Every rational has a representation using signed multiples of the identity. An example multiplies the two six-valued letters, divides by I+A and then multiplies by I+A. The two successive readings are 36/7 and 36. The second program tests nested expressions with signs and controls at zero.

The division guard is real work. A−B is a nonempty signed packet that reads zero. Checking only whether its counts all vanish accepts an invalid divisor. The verifier intentionally produces this bad denominator and checks that reading it fails. A safe device needs a promise or a separate zero test.

For nonnegative particles a signed count can be stored as two populations giving the positive and negative contributions. Cross products with equal signs feed the positive population and opposite signs feed the negative population. Subtraction swaps the two populations of the subtrahend. This adds species labels or compartments, routing and space for contributions that cancel numerically. No simplification, autonomous zero guard or bounded memory is implicit.

These are conventional fraction rules supplied by design. The fixed arithmetic view exists and continues to ignore order. The construction gives no reason to expect division to emerge on its own in the original collision table.
