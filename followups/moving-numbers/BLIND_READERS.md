# Recover the arithmetic directions without labeling them

Experimental · [Nearby laws](SPLIT_READERS.md) · [Exact search](blind_readers.py) · [Held-out tests](blind_tests.py)

**Nine basis products recover the full set of linear arithmetic readers in these examples, even when no coordinate is labeled as ordinary.** Sometimes the table gives three different answers to the question of which direction is arithmetic. It does not tell us which one the designer had in mind.

## What is supplied

Use three coordinates, ordinary vector addition and a promised bilinear product over the reals. The generator makes the relation e³=λe in a hidden basis and mixes the coordinates by an invertible rational matrix. The search receives just the nine ordered basis products in displayed coordinates. It receives no matrix, λ, designated unit, generator or desired reading. The promise of a linear reader is a substantial restriction. The code is an exact algebra exercise on synthetic inputs.

## Recover all candidates or report failure

1. Try a displayed basis vector g. Solve g times u=g by linear equations, requiring the multiplication matrix of g to be invertible. Verify that u acts as an identity on both sides on the basis.
2. Require u,g,g² to form a basis. Write g³=c₀u+c₁g+c₂g². A unital multiplicative linear reading of g must be a real root of the corresponding cubic.
3. Use the rational root theorem after clearing denominators. Remove repeated factors. Certify that no real roots remain by degree zero or a negative quadratic discriminant. Report failure for unresolved cases.
4. For each root t fit the unique linear functional taking u,g,g² to 1,t,t². Test it on every basis product. Bilinearity extends that final check to all real pairs. Every valid reader had to occur in the candidate set.

For λ=0 and −1/16 both hidden bases give one reader. For λ=1/16 both give three. The original reading has weights (1,0,1) in one presentation and (2,1,−2) in the other. The independent test uses additional rational inputs including another feedback value, 49/121. All 400 held-out reader-product checks pass. A positive irrational-root case is deliberately reported as unresolved. A different basis without an invertible cyclic coordinate can also cause the search to decline a table.

## What the finite tests cannot certify

Add a term a₀a₁b₀b₁ to the first output coordinate of the product of a and b. The altered operation agrees on every training pair. On two copies of (1,1,0) the original reading in the second presentation now errs by two. We lost the bilinearity promise. Finitely many fitted examples cannot certify that promise for unrestricted dynamics.

This is recovery of a direction inside an algebra chosen to contain it. The algorithm also spends exact linear solves, polynomial root tests and full verification. It makes no claim that ordinary arithmetic appears in arbitrary unprogrammed dynamics.
