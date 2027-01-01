# Parentheses alone can write a packet

Experimental · [Order law](HIDDEN_ORDER.md) · [Different letters](FIBONACCI_MEMORY.md) · [Tree writer](grouping_memory.py) · [Parse and replay](parse_grouping.py)

**Take twelve copies of A, with no B inputs at all. Choosing where to put parentheses reaches exactly 56 final packets.** The A count can be any integer from 55 through 110. The same scalar φ¹² and the same 233 total particles appear in all of them. The order of operations carries the message.

## Claim and proof

For n≥3 copies of A, the set of possible A counts is exactly the integers from Fₙ₋₂ through 2Fₙ₋₂. Use the [Fibonacci totals](FIBONACCI_MEMORY.md) with F₋₁=1 for convenience. For any packet of length j define its excess bⱼ=aⱼ−Fⱼ₋₂, where aⱼ counts A. At lengths one and two the excess is zero.

Split a tree into a left subtree of length l and a right subtree of length r. An A comes from a left I meeting A, a left A meeting I, or a left B meeting any nonidentity. Consequently

    aₙ = Fₗ₋₁ aᵣ + (Fᵣ₋₁−Fᵣ) aₗ + Fₗ Fᵣ
    bₙ = Fₗ₋₁ aᵣ − Fᵣ₋₂ bₗ.

The second equality uses FₗFᵣ−Fₙ₋₂=Fₗ₋₂Fᵣ₋₂, directly from the Fibonacci recurrence.

First bound the range inductively. If r=1 then bₙ=Fₗ₋₁−bₗ lies between zero and Fₙ₋₂. If r=2 then bₙ=0. For r≥3 use Fᵣ₋₂≤aᵣ≤2Fᵣ₋₂ and 0≤bₗ≤Fₗ₋₁. These imply

    0 ≤ bₙ ≤ 2Fₗ₋₁Fᵣ₋₂ ≤ Fₙ₋₂.

The last inequality follows from Fₙ₋₂=Fₗ₋₁Fᵣ+Fₗ₋₂Fᵣ₋₁ and Fᵣ≥2Fᵣ₋₂.

Now fill the range. Direct evaluation at lengths 3,4,5 gives A counts {1,2}, {1,2}, {2,3,4}. At n≥6, ending with a single A gives the full excess interval [Fₙ₋₄,Fₙ₋₂]. Instead begin with a three-leaf subtree. Its excess is zero or one. The formula becomes bₙ=aₙ₋₃−Fₙ₋₅ b₃, covering [0,2Fₙ₋₅]. These intervals meet since 2Fₙ₋₅≥Fₙ₋₄. This is also a recursive algorithm to construct each grouping.

## Independent checks and cost

One calculation takes the union over every final split through length 22. Another parses 1,000 witness expressions through length sixteen and enumerates every tree through length ten, including 4,862 at length ten. Both compute exact packet counts.

Varying the letters and using one fixed grouping gives [Fₙ+1](FIBONACCI_MEMORY.md) alternatives. Varying just the tree on identical letters gives Fₙ₋₂+1. Both have the same limiting bits per input. A controller that chooses a tree supplied the information. Nothing here implies spontaneous memory or an advantage over storing the selected count directly.
