# When formal moments can be made into a bounded probability law

Experimental proof for review · [Exact matrices](moment_matrix.py) · [Series and quadrature](spectral_check.py) · [Application](GAUSSIAN_CONSTANT.md)

**A formal series need not be a probability generating integral. We only need a growing finite number of its derivatives.** The following sufficient condition gives genuine positive weights and a bound on where they can sit. The final conversion is the finite matrix form of [Gaussian quadrature](https://dlmf.nist.gov/3.5#v).

## Claim

Write F(t)=Σ mⱼ tʲ/j! with real coefficients, F(0)=1. Suppose that for a parameter p tending to infinity and a fixed A,

    (log F)′(t) = t + Σ (r≥2) cᵣ tʳ,
    |cᵣ| ≤ A^(r+1) p^((1−r)/2).

For any integers K≥1 with K/p→0, for all sufficiently large p the coefficients mⱼ for 0≤j≤2K+1 are moments of a probability measure on at most K+1 points of [−5√K,5√K]. Only coefficients through r=2K matter. This is an asymptotic statement, with no useful small-p guarantee implied.

## Keep the truncated quadratic form positive

Interpolate by replacing cᵣ by s cᵣ for 0≤s≤1. This defines continuous formal moments and a linear functional L on monomials by L(xʲ)=mⱼ(s). At zero the moments are standard normal. Where the matrix H=(mᵢ₊ⱼ) for 0≤i,j≤K is positive definite, use the inner product L(fg) and orthonormal polynomials Pⱼ with positive leading coefficient. Set

    Dᵢⱼ=L(Pᵢ Pⱼ′),       Jᵢⱼ=L(x Pᵢ Pⱼ).

D is strictly upper triangular. J is real symmetric tridiagonal by degree and orthogonality. If aⱼ=Jⱼ₋₁,ⱼ for 1≤j≤K then aⱼ>0 is the ratio of the leading coefficients of Pⱼ₋₁ and Pⱼ. Thus Dⱼ₋₁,ⱼ=j/aⱼ.

The formal series identity for F′ gives L(xf)=L(f′)+s Σ cᵣ L(f⁽ʳ⁾) by matching coefficients, first for monomials and then by linearity. Apply it to Pᵢ Pⱼ and use the product rule. With transpose denoted by T,

    J = D + Dᵀ + E,
    E = s Σ (r=2,…,2K) cᵣ Σ (l=0,…,r) binom(r,l) (Dˡ)ᵀ D^(r−l).

Use the larger of maximum absolute row sum and maximum absolute column sum. This norm is submultiplicative, invariant under transpose and decreases weakly when entries are zeroed. While ‖D‖≤2√K,

    ‖E‖ ≤ Σ |cᵣ| (4√K)ʳ = O(K/√p) = o(√K)

by a geometric series. The first superdiagonal satisfies aⱼ−j/aⱼ=Eⱼ₋₁,ⱼ, so j/aⱼ≤√j+‖E‖. The higher superdiagonals of D are the negatives of those of E. Therefore ‖D‖≤√K+2‖E‖<2√K for sufficiently large p, uniformly in s. The initial value is √K by the same formula with E=0. Continuity prevents crossing the bound.

Nor can the matrix become singular first. We have aⱼ≥j/(2√K). The Gram determinant is the product of the squared norms of the monic orthogonal polynomials, namely ∏ aⱼ^[2(K+1−j)] for j=1,…,K. For each fixed p,K this stays bounded away from zero. Thus positive definiteness persists to s=1.

## Make actual points

Now ‖J‖≤5√K. Give each eigenvalue mass equal to the squared first component of its normalized eigenvector, using an orthonormal eigenbasis. These weights sum to one. The vector Jʲ e₀ gives the coefficients of xʲ in the polynomial basis for j≤K. Pairing two such vectors gives the moments through degree 2K. Pairing Jᴷ e₀ with J times that vector gives degree 2K+1 by the definition of J. This proves the claim. For parameters varying continuously, the spectral laws are measurable, since integrals of polynomials vary continuously and the supports are uniformly bounded on each fixed instance.

The tests use the particular family in the [Gaussian construction](GAUSSIAN_CONSTANT.md). They check 180 strict matrix inequalities with rational arithmetic, a low-concentration negative control, an independent power-series identity and nine spectral reconstructions. They test examples of the proof and do not establish its limiting quantifiers.
