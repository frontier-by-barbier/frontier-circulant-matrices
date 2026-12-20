# A computational nonexistence argument for CW(635,361)

Luis Barbier · FRONTIER by Barbier · 20 December 2026  
Computational work with OpenAI Codex. Local verification only. Independent review of the mathematical argument is requested. No priority claim is made.

## Reproduction

Run `python3 -I -S -B audit635.py` in the extracted directory on Linux with Python 3.11 or newer and a C++17 compiler (default g++). Allow 700 MB of memory. No network or third-party Python packages are used. Assertions must remain enabled. The two tables of algebraic integers are certificates. Their generation is unnecessary for verification. The checker verifies their required properties.

## Setup

Write a row as X in the integer group ring of C635. The involution * reverses indices. Suppose XX* = 361 at the identity, with coefficients in {−1,0,1}. By [McFarland's multiplier theorem as quoted in Tan, Result 3.2](https://arxiv.org/pdf/1610.01914#page=6), a translate is fixed by multiplication of indices by 19, since 361 is a power of 19 and 19 is coprime to 635. Negate if required to make the row sum 19. Both operations preserve the required identity.

We use the following standard cyclotomic facts. In Q(ζₘ), 19 is unramified for these conductors. The primes over 19 correspond to Frobenius orbits of primitive mth roots in residue fields, with conjugation pairing opposite orbits. Our vectors are fixed by the automorphism ζₘ → ζₘ¹⁹. An element whose finite valuations all vanish and whose complex conjugates all have absolute value one is a root of unity by Kronecker's theorem. For these odd m coprime to 18, a root of unity in Q(ζₘ) fixed by this automorphism is ±1. We normalize valuations by v(19)=1.

## The projection of length 127

Let Y be the sum over indices modulo 127. Its sum is 19 and YY* = 361 at the identity. Write y = Y(ζ₁₂₇). The 42 primes over 19 form 21 conjugate pairs. Choose representatives R as in data.json. The valuations eᵢ of y/19 at these primes belong to {−1,0,1}, with negatives on the opposite primes.

The auxiliary polynomial G in data.json has sum 20, is multiplier fixed and satisfies GG* = 19 at every nontrivial character. These statements follow directly from the checked cyclic correlations. At the prime mapping ζ₁₂₇ to uⁱ, vᵢ(G) is 1 if G(uⁱ)=0 and 0 otherwise. The verifier checks the order of u in F₁₉[T]/(T³−2). Put Gⱼ=G(ζ₁₂₇ʲ) and Aᵢⱼ=2vᵢ(Gⱼ)−1. The certificate checks AB=2d I, d=1528865, with every column of B of even sum.

For each column j form Lⱼ = ∏ Gₖ^(Bₖⱼ) / 19^(Σ Bₖⱼ / 2). Its valuations on R are column j of d I. Its absolute values are all one. Thus (y/19)^d = ∏ Lⱼ^eⱼ up to sign. Reduction at ζ₁₂₇=1 modulo 127 gives positive sign because 20² ≡ 19 modulo 127. Distinct possible Y must have distinct e. Indeed, equal valuations force their quotient to be ±1, the common sum fixes the sign at ζ₁₂₇=1 modulo 127, and the sum and primitive evaluation determine every coefficient.

For each checked prime q and divisor m of both d and q−1, evaluate at a primitive 127th root modulo q. The product on the right raised to (q−1)/m must equal one. The verifier counts all possible ternary exponent vectors obeying these tests via two independent blocks of 11 and 10 coordinates. The upper bound is 6931. It also checks 6931 distinct valid integer rows in full.json, proving completeness. Exactly 6384 have all absolute entries at most five. Multiplication by units modulo 127 leaves 152 orbits of size 42. We may choose one representative of Y from each **before** imposing any further filters, using a unit equal to 1 modulo 5 on the other coordinate.

## A ratio of primitive evaluations

Use C127 × C5 and take ζ₆₃₅ = ζ₁₂₇ ζ₅. Since 19³ fixes the first coordinate and negates the second, the five slices are a,b,c,c,b. Write s=1+2(ζ₅+ζ₅⁻¹), so s²=5. At the primitive character the value x is (U+sD)/2, with U=2a−b−c and D=b−c evaluated at ζ₁₂₇. Here Y=a+2b+2c. Let τ fix ζ₁₂₇ and square ζ₅. It changes s to −s. The ratio r=x/τ(x) has all absolute values one. The 84 primes over 19 split into quadruples under τ and conjugation, represented by (i,1) with i in R. The valuations fᵢ of r lie in [−2,2] and change sign under each of τ and conjugation.

Use the second auxiliary polynomial G from five.json. The verifier checks invariance and GG* = 19⁴ at every nontrivial character. The 635th root in the certificate is verified in (Z/19⁵)[T]/(T⁶−2). This is an unramified extension modulo 19⁵. In the residue field, 2 has order 18 and the binomial T⁶−2 is irreducible by the finite-field binomial criterion (both primes of 6 divide 18 and neither divides 18/18). Valuations are read by divisibility of all six coordinates and are at most four. The order of the residue root and its lifted power are checked explicitly.

Put Gⱼ=G(ζ₁₂₇ʲ ζ₅), Hⱼ=Gⱼ/τ(Gⱼ). The valuation matrix A of H on the representative primes satisfies AB=d I with d=443530485710, using the new B in five.json. The same unit argument gives

    r^d = ∏ Hⱼ^((B f)ⱼ).

The sign is positive since every ratio is 1 modulo the prime over 5 where ζ₅ reduces to 1. Denominators are units there by the norm identities. The same split-prime tests as above leave 2401 possible f. The C++ checker enumerates all 5¹⁰ and 5¹¹ assignments in complementary blocks. Matching uses all four residues with exact equality and preserves repeated keys. Individual modular products fit in unsigned 64 bits. One chosen residue root per prime is sufficient for a necessary test. These preliminary survivors need not be closed under all automorphisms.

## Determining D modulo five

Evaluate the right side directly in (Z/25)[C127][s]/(s²−5). For Hⱼ use Gⱼ τ(Gⱼ)* / 19⁴. This is the correct inverse formula even at the trivial 127-character since the 5-character is still nontrivial. At that character, both x and Gⱼ are real with square 19² and 19⁴ respectively, so their ratios equal one. Thus the displayed identity holds in the entire group algebra after inverting 19, by equality at all characters. In particular the sum of coefficients of D is zero.

Modulo 5, U ≡ 2Y is invertible since YY* = 361. Write r = 1+sW where W=2D/(U−sD). Then W reduces to D/Y modulo s. Each H similarly equals 1 modulo s. Its 25th power equals one modulo 25 by binomial expansion. Hence the checker may reduce B exponents modulo 25. As d is divisible by 5 exactly once, in r^d all terms of degree ≥2 in s vanish modulo 25. The coefficients of degrees two and three are divisible by 5, and s⁴=25. Consequently, if the right hand side is 1+sL, then L is divisible by 5 and

    D ≡ Y (L/5) (d/5)⁻¹ modulo 5.

The program multiplies cyclic polynomials by packing nonnegative residues in base 2²⁴. The largest coefficient in a reduced product before modular reduction is bounded by 6·127·24², smaller than the base. Reduction modulo the base raised to 127 minus one implements cyclic convolution.

For each of 152 normalized Y and each of 2401 possible terms, at every position the pair (Yᵢ,Dᵢ modulo 5) must belong to the 27 possibilities (a+2b+2c,b−c modulo 5) with ternary a,b,c. All 364952 pairs of vectors fail this test at some position. Thus the assumed row cannot exist, subject to the stated mathematics and verification.

The check of the smaller set closed under all dilations is diagnostic only. The final loop includes every one of the 2401 terms.
