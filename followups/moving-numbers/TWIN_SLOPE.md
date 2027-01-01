# A zero that carries the next change

Experimental · [Pair rule](TWIN_VIEWS.md) · [Fixed network](PACKET_CAPACITY.md) · [Motion](twin_slope.py) · [Polynomial control](slope_check.py)

**At x=3 the expression (x²+1)(x−3) gives zero. The same finished packet also gives ten.** The ten says how fast the answer changes if we nudge x. One launch transports both quantities, with the same connections and no measurement between operations.

## The second reading acquires a job

Take the [two-channel shear](TWIN_VIEWS.md) with k=ℓ=0. An input x that moves at rate p is prepared as (x,p). A constant c is prepared as (c,0). Addition and multiplication then give

    (a,p)+(b,q)=(a+b,p+q)
    (a,p)×(b,q)=(ab,aq+bp).

These are exactly the sum and product rules for a value and its derivative. Induction over the [fixed track construction](PACKET_CAPACITY.md) proves the result for every finite polynomial program. The second reading respects addition and uses the first reading when multiplying. Its meaning survives reuse throughout the calculation.

This is conventional forward automatic differentiation with dual numbers. See [Baydin and coauthors, section 3.1.1](https://gkfweb.math.illinois.edu/MathMLseminar/seminarPapers/Baydin%2B%2BSurveyAutodiff-ML2018.pdf#page=11). The moving packet implements that rule physically only in the sense of the specified ideal transport equation. It does not discover the rule in nature. A program storing two numbers per value already has the required information.

## Compare three nearby laws on the same program

Start x at three and supply a unit change. Put F(x)=(x²+1)(x−3). The ordinary polynomial expands as F(3+t)=10t+6t²+t³.

| Internal rule | Finished vertical means | What a reader can infer |
|---|---|---|
| e²=0 | (0,10) | Value and slope at 3 |
| e²=e/10 | (0,10.61) | F(3)=0 and F(3.1)=1.061 |
| e²=1/100 | (0.06,10.01) | F(2.9)=−0.941 and F(3.1)=1.061 |

With e²=he, the two real views are a and a+hp. The second coordinate is the forward difference divided by h. With e²=h² the views are a±hp. They supply values on either side and the second coordinate is the centered difference divided by 2h. As h goes to zero the two ordinary views coalesce, but their normalized difference has a meaningful limit. The dual rule carries that limit directly, without subtracting almost equal final measurements.

These rows use the same graph and input pairs with different constitutive constants. The two readings **within** either of the last rows are genuinely different views of one final state. Across rows we changed the law. The centered rule even changes the first coordinate away from F(3).

## Cost and checks

We used three initial packets and four logical operations, including a repeated operand. The general construction uses 15 tracks. Tests cover 456 transports of this graph including different pulse spellings. An independent program expands the entire coefficient list for each of 80 generated arithmetic programs. It checks both the derivative and a separate finite change with rational arithmetic.

The second channel needs space. Starting at one with slope one, twelve squarings leave the ordinary answer at one and the slope at 4,096. Changing the initial rate changes the reported slope. We supplied that rate, the two cross terms in the interaction, and the reference blanks. The distinction from the [tilt of a single product](PACKET_VIEWS.md) is that later gates actually use this information.
