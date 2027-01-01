# A bounded program separates two nearly identical arithmetic laws

Experimental · [Local tolerance](NEAR_READERS.md) · [Table change](SPLIT_READERS.md) · [Programs](chain_test.py) · [Depth bounds](chain_bounds.py)

**After 26 gate levels the ordinary observer still reports zero under both laws. A second fixed reader reports zero under one law and one quarter under the other.** Every intermediate coefficient stays in [−1,1]. A distinct 28-level program turns local arithmetic errors below a millionth into a discrepancy of one.

## Run the same instructions on both laws

Use m=12 and t=1/4 in the coefficient system. The ordinary reading is the constant term. A candidate second reading is evaluation at t. Compare

    law A     e¹²=0
    law B     e¹²=4⁻¹¹ e.

All lower monomials are identical. Both laws retain the ordinary reading exactly. The candidate reader passes all bounded local tests under A to within one millionth, and is exact under B.

Start with e. Form e¹² by a balanced product tree, for example by forming e², e³, e⁶, e¹² using shared signals. This takes depth four. Then add the result to itself 22 times in succession. Under A the object is zero from the fourth level. Under B the small coefficient doubles at each step, ending at exactly e. Every product and addition stays inside the coefficient cube. The candidate sees zero and one quarter at the two ends. The ordinary value throughout is zero.

For the separate consistency test use **only A**, with 24 doublings. The packet still says zero. Ordinary arithmetic applied to the candidate input 1/4 predicts 2²⁴(1/4)¹²=1. Both the predicted and observed numbers stay in [0,1]. Running this longer witness under B would exceed the coefficient bound. The two tests must be kept separate. So must the error norms. Squaring e⁶+⋯+e¹¹ changes one coefficient by 6 times 4⁻¹¹, more than a millionth. Both output vectors are in the cube. The smaller guarantee is for the scalar reader defect under A. The 4⁻¹¹ price for changing laws is per basis product.

## How much amplification was purchased?

Suppose measured and predicted scalars all stay in [−1,1] and local absolute defects are at most ε. At an addition the two prior errors add. At a product the same bound follows by inserting one mixed term. With exact agreement on input readings, the maximum discrepancy at depth h is at most ε(2ʰ−1). For the actual finite coefficient bound in the [local study](NEAR_READERS.md), reaching one needs depth at least 21. The constructed depth is 28. A [separate finite certificate](WITNESS_DEPTH.md) proves the two depths optimal when the only input is e and only positive addition and multiplication are available.

This test assumes exact arithmetic on coefficients and signal reuse. If shared outputs are unavailable, a fully expanded tree for the 26-level witness needs 50,331,648 occurrences of e. Each doubled signal also doubles an inherited additive error. An apparatus that rounds the first nonzero coefficient under B to zero will give identical outputs. The witness trades final measurement resolution for internal precision, copying and depth. It provides a check on the observer. It provides no computational speed advantage.
