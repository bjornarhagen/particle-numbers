# What if we never specify how to multiply?

Experimental · [Transport example](PACKET_SHEAR.md) · [Counterexamples](motion_laws.py) · [Polynomial checks](law_checks.py)

**Two consistency requirements restrict the visible law of two otherwise unspecified motions.** In the setting below, the only possibilities are

    K(a,b)=γ ab         or         K(a,b)=a+b+γ ab.

The first includes ordinary multiplication after choosing units. The second includes addition. For nonzero γ the second is multiplication after the change of variable x↦1+γx. Nothing here says that an arbitrary pair of physical interactions will meet the requirements.

## What is supplied?

A receiving packet is a probability cloud on a finite-dimensional real space with a vertical coordinate v. Its initial mean is zero in every coordinate. Allow **every** smooth compactly supported nonnegative density with these first moments. Call one such blank μ. Read its mean vertical coordinate after two motions, first Φₐ and then Ψᵦ,

    Kμ(a,b)=∫ v(Ψᵦ(Φₐ(z))) dμ(z).

Both motions are smooth one-parameter groups defined for every real strength. Applying two parts of the same motion in succession is equivalent to adding their signed strengths. This assumption already supplies real addition in the control variable. In the [packet example](PACKET_SHEAR.md) each strength is the incoming vertical mean, irrespective of spelling. We do not prescribe a translation, shear, linear internal dynamics, an area constraint or a specific product.

For every blank and all real inputs ask for just these identities on the reported number, reusing the same blank type for each operation.

    Kμ(a,b) = Kμ(b,a)
    Kμ(a,Kμ(a,b)) = Kμ(Kμ(a,a),b)

Exchange swaps the input values while keeping the physical order of motions fixed. The second test compares the two groupings with the first input repeated. Full associativity, distributivity and the role of zero are not stipulated. The two identities are infinite test families.

## Why zero has only two roles

Write h(b)=Kμ(0,b). We have h(0)=0. Grouping with a=0 gives h(h(b))=h(b). A smooth idempotent map on the real line fixing zero is zero or the identity. Its image is an interval of fixed points. A nontrivial proper interval has a finite endpoint. By continuity this endpoint is fixed. Its derivative would be one from inside the interval, yet zero at a maximum or minimum. Thus the image is a singleton or the whole line. The choice cannot vary with μ, because h(1) varies affinely under mixtures of blanks but takes only values zero and one.

A continuous function with the same mean C on every centered blank is affine. Indeed, subtract C and approximate centered point mixtures by narrow smooth copies. The value at zero vanishes. The two points x,−x with equal weights give oddness. Three equally weighted points x,y,−x−y give additivity. Continuity gives real linearity.

## Why the visible law cannot curve

Apply that fact to Vᵦ=v∘Ψᵦ. Its mean is the common h(b), so every Vᵦ is affine in z. The family spans a space W of dimension at most the internal dimension plus one. Composition with Ψₜ sends Vᵦ to Vᵦ₊ₜ and acts linearly on W. In a basis this is a smooth matrix group, since evaluation at finitely many suitable points determines all coefficients. Differentiating the group law gives a constant-coefficient linear differential equation. The solution is a matrix exponential.

Consequently all functions b↦Kμ(a,b), for fixed μ and variable a, lie in the same finite-dimensional span of entire functions of b. The first motion and averaging simply apply a linear functional to Vᵦ. This conclusion uses finite dimension and the group law. The underlying motions only had to be smooth.

Fix a and call this function f. Grouping puts f composed with itself back into the family, now with first input Kμ(a,a). Repeating gives the iterates with iteration counts 1,2,4,8,… in the same finite span. The identities continue to complex b by analyticity. If f is nonconstant, take a linear dependence among the iterates and cancel the smallest common iteration on the right. This is legitimate because the remaining equality holds on the image of a nonconstant entire function, hence everywhere. The identity function now has nonzero coefficient. Every other term has at least one iteration, so rearranging gives an entire H with H(f(z))=z.

Thus f is injective and entire, hence affine. For completeness, bounded values along a sequence tending to infinity would contradict the continuous left inverse. So infinity is a pole, giving a polynomial. A polynomial of degree greater than one takes a generic value more than once. Compare the [standard injective entire function exercise](https://www.math.cmu.edu/~ceur/notes_pdf/Eur_ComplexAnalysis_Notes.pdf#page=13). Constant f is already affine.

Exchange makes the law separately affine in both inputs. With Kμ(0,0)=0 this leaves γμ ab+c(a+b), and the zero test gave c=0 or 1. Both branches satisfy the requested grouping identity.

## What remains arbitrary?

The coefficient γμ may vary with the blank. When zero is absorbing, requiring Kμ(1,1)=1 for every blank fixes the scale and gives ordinary multiplication. If zero is the identity and every input has an inverse, γμ must vanish since otherwise −1/γμ is absorbing. That gives ordinary addition. Those extra conditions select operations. Consistency alone does not choose between the branches.

The [packet shear](PACKET_SHEAR.md) realizes the first branch. For the second, translate both coordinates by a, then add b(1+γu) to the vertical coordinate where u is the horizontal coordinate. Other internal motions can have the same effect.

## Controls

* Drop grouping. In three dimensions rotate the first and third coordinates around a displaced center and then the first and second about the origin. The readout on every centered blank is sin(πa/2) sin(πb/2). This is symmetric, kills zero and gives one for (1,1). The grouping error at a=1,b=1/2 exceeds 0.18.
* Test only a point at the origin. Let h(x)=(x+x³)/2 and D(x,y)=h⁻¹(h(x)h(y)). This is a commutative associative law with unit one. Translate u by a, then replace (v,w) by (v+D(u,w+b)−D(u,w),w+b). Both are smooth group actions. On that point the reported answer is D(a,b), which can differ from ab. At (1,1/2) a centered two-lobe blank instead approaches 0.61807 as the lobes narrow. A single preferred preparation can conceal a change of arithmetic.

A separate search over 243 symmetric polynomial laws with small integer coefficients retained only six examples of the stated forms on its test grid. That finite check does not prove the classification. The main unresolved physical assumption is why a device should pass the consistency tests across such a wide class of shapes.
