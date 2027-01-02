# Every real arithmetic view misses the same part

Experimental · [Construction](RING_SPLIT_PARAMETERS.md) · [Weight histories](RING_HIDDEN_FAMILY.md) · [Verifier](ring_scalar_views.py) · [Control](ring_scalar_views_check.py)

The example began with a scale that counts particles. Is the missing information an accident of choosing **that** scale? In this family, **all real linear readings preserving the unit and multiplication miss the same two directions**. Even the full list of these readings cannot tell whether two hidden differences multiply to zero.

Work with formal real mixtures of labels. Addition is vector addition. Multiply by extending the table bilinearly. A reading here is a real linear function w with w(E) = 1 and w(AB) = w(A)w(B) for every pair of mixtures. On one random output, this latter equation concerns the mean reading. Unit particle count also works on each individual draw.

## The three readings

Write Xᵢ = X+iU, Yⱼ = Y+jV for i,j equal to ±1. The construction gives U² = 0 and V² = vU, hence V³ = 0. No nonzero real number has a power equal to zero. Therefore w(U) = w(V) = 0. A direction whose power vanishes is called **nilpotent**.

The remaining equations force w(X) to be one of 1, 0, −L with L = a+(1−a)c, and w(Y) = (w(X)²−a)/(1−a). All three evaluations work by the cubic construction. For a = 1/6, c = 1/2 this gives

| View | E | Both X types | Both Y types |
| --- | ---: | ---: | ---: |
| Count | 1 | 1 | 1 |
| Second | 1 | 0 | −1/5 |
| Third | 1 | −7/12 | 5/24 |

Only count is nonnegative on every type. **Positivity makes the ordinary reading unique in this example.** The one-output rule already guarantees its existence. The other two are signed arithmetic readings.

## A difference that survives even a change of basis

Since the three roots are distinct, the common kernel is precisely the plane spanned by U,V. Equivalently, this is the set of all nilpotents. Every element in the plane has cube zero, and every nilpotent must vanish in all three readings. If v = 0 all products within that plane vanish. If v ≠ 0 those products span a line, because V² = vU. Any algebra isomorphism must preserve this dimension.

Thus the cases v = 0 and v ≠ 0 differ even if arbitrary real changes of coordinates are allowed. Nonzero values can be rescaled into one another by changing the U coordinate. Distinguishing all magnitudes uses the **named particle basis** and the probability interpretation.

## An intermediate view

Keep a number, a first-order part and a second-order part. Multiply as polynomials in ε, dropping ε³ and all higher powers. For each fixed v a product-preserving reading is

    E → 1,    X → 0,    Y → −a/(1−a),    U → vε²,    V → vε.

For example the square of the image of V is v²ε², just the image of vU. Keeping the second-order term allows a nonzero square invisible to every real reading. This construction **uses v**. It demonstrates representational capacity and cannot serve as a blind diagnostic of v. A fair comparison of two unknown tables needs the same observation under both.

The scalar obstruction and the coupling of physical paths are separate arguments. Neither establishes that the universe or ordinary numbers have these hidden directions.
