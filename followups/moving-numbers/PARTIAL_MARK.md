# How much product can a missed encounter hide?

Experimental · [Marking the stream](STREAM_MARK.md) · [All orders](partial_mark.py) · [Continuous control](partial_controls.py)

**If a trustworthy mark reads 0.99 and the two inputs have lobe strengths bounded by 5 and 3, the ordinary answer is within 0.15.** This worst-case bound is sharp. The mark gives no such absolute guarantee on unbounded inputs.

## Which paths are covered

Consider one point receiver initially zero in both pairs. Take a fresh copy target with zero horizontal coordinate in both pairs at every element. There is then no copy recoil. Use only the forward window. For each of the A, B and copy interactions assume nonnegative increments of integrated action. For each lobe the total cannot exceed its assigned positive mass. Add missing actions to the accounting as lost mass. The intended mass on each lane is one. Strengths are fixed per input lobe. Multiple visits count against that lobe's own budget.

Let P be the outgoing value and Z its mark. Label the action increments by their time and write their masses as m. Repeated substitution into the [three rules](STREAM_MARK.md) gives

    P = sum over A before B before copy of mA mB mC vA vB,
    Z = sum over the same triples of mA mB mC.

This holds for any discrete order, or as an iterated integral for continuous rates. Ties of positive point mass require an order. With simultaneous continuous profiles ties have zero product measure. On actual Hamiltonian paths these equations use the **actual** rates. Overlap can change the paths through recoil forces. This calculation does not guarantee they will stay monotone. It does not assume the [separated schedule](RETURN_STREAM.md) remains valid in an overlap.

## The missing fraction

All intended triples have total mass one and weighted value ab. The ordered triples keep a submeasure of mass Z. If |vA|≤L and |vB|≤M then

    |P−ab| ≤ LM(1−Z).

To reach equality let every strength on a lane be the same extremal value. Place fraction Z of A before all B and the rest after all B, then copy. With only root mean square bounds R and S, Cauchy–Schwarz instead gives RS sqrt(1−Z). Concentrating all A strength on its late fraction and keeping B constant attains this bound too. Even for Z arbitrarily close to one a single very large late lobe can hide a whole unit.

Simultaneous unit rates on [0,1] keep one sixth of the triples. The continuous check approaches (P,Z)=(1,1/6) for 2 × 3. The discrete check compares all 720 orders of a signed balanced example with direct enumeration.

## Limits

A repeated pass through the same lobe followed by reversal can give (12,1) for a true zero. A nonzero horizontal offset on work can be sheared before its balancing partner, adding a term omitted by the point formula. A stale copy can supply its own mark. These are reasons to check preparation, forward action and timing separately. The mark measures order under concrete hypotheses, not arbitrary data integrity.
