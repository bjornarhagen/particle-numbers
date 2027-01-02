# One shared reference for the entire arithmetic

Experimental · [Two contrasts](RING_PACKET.md) · [Arithmetic](RELATIVE_ARITHMETIC.md) · [Verifier](ring_prepare.py) · [Control](ring_parity.py)

Take two copies of the input packet X and **one heavy reference Y**. Launch 2X+Y with independent uniform positions. Give all pairs the same local reaction rate. For n≥5 and known nonzero direction bias magnitude, the first five orders of ordinary weight data suffice, even for a single unknown light. The reference need not carry a visible label. Whether its type stays the same across trials matters.

## Why this preparation

Write L=i+a, H=b+c, h=b−c for X. The prepared counts are L′=2L, H′=2H+1, a′=2a. The light coefficient H′(L′−H′) cannot vanish and L′−6n−19(H′−2) is odd. Neither fifth-order test can cancel. Doubling uses one extra copy and the stock weighs two. The larger preparation 2X+I+B+C also avoids the two lines, with opposite parities. The extra light and second heavy are unnecessary.

If Y is independently fair on every launch, the measured contrasts use the average b′c′=4bc+H. The baseline is the same for both choices. The decoder recovers bc and a, hence X up to exchange. It forgets relative sign if used separately on different packets.

## Keep Y fixed across every input

Choose to call the reference B. This fixes a convention, without observing its direction. The recovered unordered heavy pair gives the absolute gap |2h+1|. Exactly one sign of that odd number equals 2H+1 modulo four because h and H have the same parity. Select that sign, subtract one and divide by two. This determines **signed h relative to the stock**.

For example X=B and X=C have identical original weight. With the same B reference they become BBB and BCC. The measured gaps are three and one. Picking a new independent fair reference every trial erases that difference.

Consequently each reconstructed input uses one common convention. The entire addition and ordered multiplication table is then available, including h(XY)=(iₓ−aₓ)hᵧ+hₓ(iᵧ+aᵧ−Hᵧ). A global renaming reflects all outputs together. The audit checks 6,561 ordered products and the exchange identity. The weight map itself already gives W(X+Y)=W(X)+W(Y) and W(XY)=W(X)W(Y) for the original static table. Reaction in time is a separate operation.

## Resource limits

Without any heavy stock, no number of identical copies of one unknown light lets these dynamics distinguish I from A. Thus one heavy is minimal as added heavy stock for universal recovery using copies and addition. With a single copy, even one heavy alone leaves the I versus A case blind. This does not optimize all preparations or measurement costs. Fixed reference identity supplies a relationship and sufficient repetitions must be available. There is no demonstrated computational shortcut.
