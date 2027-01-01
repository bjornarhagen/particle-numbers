# Arithmetic with two readings and no intermediate quotient

Experimental · [Reading the pair](SMOOTH_PHASE.md) · [Comparison](PAIR_CONTACT.md) · [Packet program](scale_pair.py) · [Uniqueness test](scale_coefficients.py)

**Carry a numerator and a common positive scale as two ordinary packets. The same ratio reads every result.** The price of avoiding division appears as a loss of range. The representation is familiar fraction arithmetic. Here the pair can originate in an uncertain physical reading, where the scale was never chosen by the operator.

## What is forced?

Let (N,D) represent N/D and (M,E) represent M/E, with D,E positive. Suppose each output component is bilinear in the two pairs and its ratio agrees with ordinary addition or multiplication for all real inputs. Then, up to a common positive constant in each gate, the only possibilities are

    plus    (NE+DM, DE)
    times   (NM, DE).

To see this, normalize the inputs to (a,1) and (b,1). Both output polynomials have degree at most one in each variable. Write the numerator as the desired answer times the denominator. A nonconstant dependence of the denominator on a gives a quadratic term in a, impossible as a polynomial identity. The same applies to b. Thus the denominator is constant on the normalized pairs. Homogeneity restores the formula on the original inputs. Equality on the nine pairs from {−1,0,1} already suffices since the cross-multiplied differences have degree at most two in each variable. The independent check recovers the coefficients by elimination.

## Make the outputs act again

The packet program uses two ordinary products per pair multiplication, or three and an addition for a pair sum. Each product uses the [reciprocal forward, copy and reverse sequence](CLEAN_COPY.md). The output packets themselves drive the next gates. The code reads the final ratio only after computing (a+b)(a−b) on 54 cases with signed operands and different scales.

The comparison counts logical gate calls and assumes routing between the selected lanes. It keeps the intermediate packets as history. Restoring a product gate's own temporary work does not clear the program's history. A reversible machine must keep, recycle or reverse those extra packets too.

## Why the scales matter

Normalize the gate to preserve unit scale at (1,1). A real value one carried at half scale becomes two copies of 2^(−2ʲ) after j successive squarings of the represented quantity. After six squares that is about 5.42×10⁻²⁰ in each channel. The ordinary answer is still one. With absolute measurement error of that size a reader could receive two zeros. The algebraic recurrence assumes the necessary second input is available, whether from another register or a dedicated copy.

Choosing another fixed positive gain c only shifts the unstable scale of the recurrence D↦cD² to 1/c. Below it the scale collapses and above it the scale grows without bound. Relative errors and floating-point exponents are a different budget. This obstruction concerns fixed bilinear update rules. It does not exclude active scale control, conditional routing or a nonlinear change of coordinates.
