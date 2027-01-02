# Is there a reason to choose this particular ordinary reading?

Experimental synthesis · [Earlier classification](THREE_READINGS.md) · [Binary observer](ONE_VIEW.md) · [Ordered six-weight observer](SIX_RECEIVER.md) · [Verifier](scalar_identification.py) · [Control](scalar_box.py)

**On both tables, exactly one unital real arithmetic reading can recover every packet under our controlled observation rules. It is the strictly positive one.** This conclusion combines the earlier algebraic classification with the new experimental protocols. It assumes prepared copies, fixed ordinary polynomial preparations, selective consumptive contacts, arbitrary finite delays and no outside signal of completion. The six-weight protocol also requires ordered contacts.

Observation starts after complete delivery of the prepared samples. Pulses, when allowed, report only the local consuming stage. There is no separate population count or record of the preparation products. [Counting those contacts](PREPARATION_PULSES.md) changes the conclusion.

## Recover the candidates directly

Additivity fixes the reading from the values 1,x,y,z on I,A,B,C. Requiring multiplication on basis pairs suffices by distributivity. The earlier general classification has a short direct check here.

* Binary table. AA=I gives x=±1. AB=C and BA=B give z=xy and yx=y. Hence z=y. For x=−1 this forces y=0. For x=1 the BB cell gives y²=2+y, so y=2 or −1.
* Six-weight table. Comparing AA with AB gives (x+1)(x−y)=0. Comparing BB with BA gives (y+1)(y−x)=0. Thus x=y. Now z=x²−3x−3 and AC gives (x−4)z=5x. This factors as (x−6)(x−2)(x+1)=0.

Checking every basis pair retains all candidates.

| Table | Positive reading | Other readings |
| --- | --- | --- |
| Binary | (1,1,2,2) | (1,−1,0,0) and (1,1,−1,−1) |
| Six-weight | (1,6,6,15) | (1,−1,−1,1) and (1,2,2,−5) |

A global scale is fixed by the unit. The extra box scan is a control. The direct calculation covers all real values.

## Why the other two fail even together

In both tables H=I+A+B+C vanishes under both alternative readings. Consider X and X+H. All positive polynomial preparations agree in the two signed readings. The larger packet contains the smaller after every preparation by monotonicity. Run any finite history on the smaller, then reproduce those steps inside the larger packet, postponing all contacts of the extra particles. Every observation agrees. This applies even if invisible events are reported. A correct finite decision on the first can be made wrong on the second.

The two explicit positive readers prove sufficiency. The argument above proves necessity among single real unital arithmetic readings, with no requirement to impose positivity in the selection test. This tells us something about the observer inside the specified system. It does not select one collision table over another. A static positive weight still hides the split, and a different promise, end signal or nonlinear measurement can change the conclusion.
