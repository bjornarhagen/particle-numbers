# Recover a common view without being told the ordinary axis

Experimental · [Intervention](COMMON_READER.md) · [Single-table search](BLIND_READERS.md) · [Recovery](hidden_plane.py) · [Conditioning](plane_noise.py)

**When two laws keep a common arithmetic reading, their differences can reveal which direction it is.** A three-dimensional table in this test has three exact answers before the intervention. An independent change of the internal multiplication removes the ambiguity.

## What is supplied

Use vector addition and two bilinear products A,B in m real dimensions. Supply one known unit u. Seek a real linear reading w that is unital and multiplicative for both. For each pair of displayed basis vectors collect the observed vector difference B(eᵢ,eⱼ)−A(eᵢ,eⱼ). A common reader must send every such difference to zero, since both predicted readings are w(eᵢ)w(eⱼ).

If these differences span dimension m−1 and u lies outside their span, there is exactly one normalized candidate. Solve the m linear equations using u and m−1 independent changes. Then **check both tables** on every basis product. The null direction alone proves agreement between products in that view, not that either gives ordinary multiplication. By bilinearity the final checks certify all inputs.

In the [coefficient intervention](COMMON_READER.md) the differences span exactly the hidden plane. They contain every nonconstant basis direction and have no constant component. An invertible change of displayed basis preserves the span dimension, since the products are bilinear. The code tries two mixed bases from the [single-table study](BLIND_READERS.md). It uses a numerical rank test to nominate independent rows, then exact rational solves and table checks. It recovers (1,0,1) and (2,1,−2) without receiving those directions.

## What can go wrong

Let A₀ be the square matrix of selected rows, with unit row first. For fixed row choices let s be its least singular value and ‖E‖=η<s the operator norm of a measurement error. With the same right side, subtract the two equations and use ‖(A₀+E)v‖≥(s−η)‖v‖. The estimated weights differ by at most η‖w‖/(s−η). This bound does not control switching which rows are selected. The simulation holds the measurement error at 0.00001 while shrinking the intervention. The worsening sensitivity is visible before rank is actually lost.

For a rank-deficient control, multiply (x,y,z) and (a,b,c) to give (xa,yb,yc+zb+λzc). Switch λ from zero to one. The unit is (1,1,0). Only one direction changes and both x and y remain independent ordinary readings. Rank deficiency by itself would not prove multiple answers. Here the two explicit readers do.

The useful protocol is to hold the reader fixed, choose interventions that span the suspected hidden coordinates, and test the surviving candidate on the original products. A designer still decides which changes count as preserving the mechanism. This distinction matters when asking whether a preferred perspective emerged or was specified.
