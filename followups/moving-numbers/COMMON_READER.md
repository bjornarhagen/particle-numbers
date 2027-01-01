# A second law can isolate the ordinary reading

Experimental · [Single law failure](NEAR_READERS.md) · [Feedback](SPLIT_READERS.md) · [Intervention](common_reader.py) · [Independent reduction](scaled_change.py) · [Unknown basis](HIDDEN_PLANE.md)

**Keep the observer fixed and change one hidden operation. An error of one millionth now forces every reading to be within seven millionths of the ordinary coordinate, independently of the number of hidden coefficients.** This uses full control of a second multiplication law. The conclusion is conditional on both laws representing the same packet coordinates.

Use the coefficient cube from the [local test](NEAR_READERS.md), with m≥2. Keep addition unchanged. Test one F with F(1)=1 to absolute error ε≤1/16 on every allowed addition and on products under both rules

    A     eᵐ=0,        B     eᵐ=e.

Both retain the constant term exactly. The reader sees the object alone. It cannot choose separate calibrations after being told the rule.

## One product addresses every hidden direction

Let v be **any** vector in the cube with zero constant coefficient. Multiply it by e^(m−1). Under A the result is zero. Under B it is v itself, since e^(m−1+j) reduces to eʲ for 1≤j≤m−1. Both results fit in the cube. The same predicted product F(e^(m−1))F(v) must be within ε of both readings. Hence

    |F(v)−F(0)|≤2ε,     |F(0)|≤ε,     |F(v)|≤3ε.

The second inequality follows by adding zero to itself. On constants, apply the [single-scale bound](ONE_RATIO.md) to obtain |F(x)−x|≤3ε. Adding x and v costs at most ε more. Thus |F(x+v)−x|≤7ε. No continuity, linearity, probability distribution or bound on the number of hidden channels enters the proof.

For B with eᵐ=e/r, r a positive integer, the two results instead are zero and v/r. Add r copies of the latter. All partial sums stay in range. This gives |F(v)|≤(4r−1)ε and |F(x+v)−x|≤(4r+3)ε. A smaller intervention gives a weaker guarantee.

## A practical control

At m=12, evaluation at 1/4 passes every local test to within one millionth under A. Multiplying e¹¹ by e under B gives the reading 1/4 instead of the predicted 4⁻¹². This fails by about 0.24999994 in one gate. The same test under A misses by only 4⁻¹².

The unit intervention is strong. It was chosen because the full hidden vector returns, while ordinary values remain identical. The [long program](CHAIN_TEST.md) instead separates much smaller changes at a greater cost in depth. Neither method discovers the original physics. They say how to discriminate among proposed arithmetic readings in controllable models.
