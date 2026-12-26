# Deterministic Fixed-Parameter Recovery of Isotropic Cores of Alternating Trilinear Forms over F₂

**Revised mathematical manuscript for independent review | 24 December 2026**

**Status.** Candidate theorem with a complete written argument and internal checks. The independent review reports supplied by the author support the result but differ on the adequacy of the original rank-inequality proof. The expanded proof below addresses that objection. Novelty relative to existing literature has **not** been established.

## Abstract

For an explicitly given alternating trilinear form \(T\in\Lambda^3((\mathbb F_2^n)^*)\), let \(q^*(T)\) be the least codimension of a linear subspace on which \(T\) vanishes. We give a deterministic algorithm which, on input \(T,r\) under the promise \(q^*(T)\le r\), returns an isotropic subspace of codimension at most \(8r+2\), using \(2^{O(r)}\operatorname{poly}(n)\) bit operations. The construction combines a symmetric rank-moment reduction with a trace-based explicit small-bias multiset. It yields exact deterministic evaluation of cubic Boolean exponential sums under the same promise. We provide the complete algebraic proofs, explicit algorithm, edge cases, and review obligations.

## 1. Statement

Put \(V=\mathbb F_2^n\) and
\[
q^*(T)=\min\{\operatorname{codim}_V H:H\le V,\ T|_{H\times H\times H}=0\}.
\]

**Theorem 1 (universal deterministic isotropic-core recovery).** Given the coefficient table of \(T\in\Lambda^3(V^*)\) and an integer \(0\le r\le n\) with \(q^*(T)\le r\), there is a deterministic algorithm using \(2^{O(r)}\operatorname{poly}(n)\) bit operations that outputs a basis of \(K\le V\) satisfying
\[
T|_{K^3}=0,\qquad \operatorname{codim}_V K\le8r+2.
\]
The algorithm does not require the witnessing isotropic subspace.

The coefficient table has \(O(n^3)\) bits. All ranks and kernels below are over \(\mathbb F_2\).

## 2. Symmetric deterministic rank-moment reduction

For \(u\in V\), let \(M_u(x,y)=T(u,x,y)\). In characteristic two, the matrix of \(M_u\) is symmetric with zero diagonal. Define
\[
R(U)=\max_{u\in U}\operatorname{rank}M_u,\qquad
\Psi(U)=|U|^{-1}\sum_{u\in U}2^{\operatorname{rank}M_u}.
\]

**Lemma 2.1 (rank inequality).** Let \(A,B\) be matrices of the same rectangular shape over any field, let \(k=\operatorname{rank}A\), and let \(s\) be the rank of the restriction of the bilinear matrix \(B\) to the left and right nullspaces of \(A\). Then
\[
\operatorname{rank}B+\operatorname{rank}(A+B)\ge k+2s. \tag{1}
\]

**Proof.** Apply invertible left and right changes of basis simultaneously to \(A,B\), reducing
\[
A=\begin{pmatrix}I_k&0\\0&0\end{pmatrix},\qquad
B=\begin{pmatrix}X&Y\\Z&D\end{pmatrix},\quad \operatorname{rank}D=s.
\]
Here \(D\) is precisely the restriction to the two nullspaces. Permute the bottom rows and right columns so an invertible \(s\times s\) submatrix \(D_0\) is exposed. Partition rows and columns into this selected bottom/right pivot block and its complement. The corresponding pivot block of both \(B\) and \(A+B\) is \(D_0\); their off-diagonal blocks relative to this pivot are identical, because \(A\) is zero in the selected rows and columns. The Schur-complement rank formula therefore yields
\[
\operatorname{rank}B=s+\operatorname{rank}C,\qquad
\operatorname{rank}(A+B)=s+\operatorname{rank}(C+A'),
\]
where \(A'\) is the restriction of \(A\) to the complementary rows and columns, of rank \(k\). Thus
\[
\operatorname{rank}C+\operatorname{rank}(C+A')\ge\operatorname{rank}A'=k
\]
by subadditivity. Summing gives (1). This proof does not require symmetry or any characteristic assumption. \(\square\)

**Lemma 2.2 (symmetric core postprocessor).** Given \(T\) and any subspace \(U\le V\), a deterministic polynomial-time procedure returns \(K\le V\) with
\[
T|_{K^3}=0,\qquad
\operatorname{codim}K\le\operatorname{codim}U+2\log_2\Psi(U)
\le\operatorname{codim}U+2R(U). \tag{2}
\]

**Proof.** Fix a basis \(u_1,\ldots,u_d\) of \(U\). Start with \(W_0=V\). At stage \(i\), if some \(u_j\) has nonzero restricted matrix \(A=M_{u_j}|_{W_i\times W_i}\), set \(k_i=\operatorname{rank}A\) and take \(W_{i+1}\) to be the kernel of \(A\) *inside* \(W_i\). Since \(A\) is symmetric, its left and right kernels agree. Hence \(\operatorname{codim}_{W_i}W_{i+1}=k_i\), and \(A|_{W_{i+1}^2}=0\). Restrictions killed in earlier stages remain zero on all subsequent subspaces. The procedure ends after at most \(d\) stages. Let \(W_f\) be its final space and \(K=U\cap W_f\). Since \(M_u|_{W_f^2}=0\) for all \(u\in U\), we have \(T|_{K^3}=0\).

For each stage define
\[
\Psi_i=|U|^{-1}\sum_{x\in U}2^{\operatorname{rank}(M_x|_{W_i^2})}.
\]
Apply Lemma 2.1 with \(A=M_{u_j}|_{W_i^2}\), \(B=M_x|_{W_i^2}\), and \(s=\operatorname{rank}(M_x|_{W_{i+1}^2})\). Because \(M_{x+u_j}=M_x+M_{u_j}\),
\[
2^{\operatorname{rank}(M_x|_{W_{i+1}^2})}
\le 2^{-k_i/2}
\sqrt{2^{\operatorname{rank}(M_x|_{W_i^2})}
      2^{\operatorname{rank}(M_{x+u_j}|_{W_i^2})}}.
\]
Averaging and applying Cauchy–Schwarz, with translation \(x\mapsto x+u_j\) a permutation of \(U\), gives
\[
\Psi_{i+1}\le2^{-k_i/2}\Psi_i.
\]
At termination every restricted contraction from \(U\) vanishes, so \(\Psi_f=1\). Consequently
\[
\sum_i k_i\le2\log_2\Psi_0=2\log_2\Psi(U)\le2R(U).
\]
Finally,
\[
\operatorname{codim}_V K\le\operatorname{codim}_V U+\operatorname{codim}_V W_f
=\operatorname{codim}U+\sum_i k_i,
\]
proving (2). All steps use a polynomial number of matrix operations. \(\square\)

**Remark.** The symmetric one-space construction is essential to the improved constant \(8r+2\). The older two-space construction yields \(14r+4\).

## 3. Universal structured good directions

**Lemma 3.1.** If \(q^*(T)\le r\), there is a set \(G\subseteq V\) such that each \(v\in G\) satisfies
\[
\operatorname{rank}M_v\le2r,\qquad R(\ker M_v)\le3r+1. \tag{3}
\]
Moreover, \(G\) is an unknown codimension-\(r\) subspace minus fewer than \(2^r\) linear subspaces, each of codimension at least \(2r+2\) in \(V\).

**Proof.** Fix any isotropic \(H\le V\) of codimension exactly \(r\), possible by taking a subspace of an isotropic space of smaller codimension. Let \(Q=V/H\). For each \(\lambda\in Q\), put
\[
\Omega_\lambda(h,h')=T(\widetilde\lambda,h,h'),\qquad h,h'\in H.
\]
This does not depend on the lift \(\widetilde\lambda\), because \(T|_{H^3}=0\). For \(\operatorname{rank}\Omega_\lambda>r+1\), let \(F_\lambda=\ker(\Omega_\lambda)\le H\). Its rank is even, so \(\operatorname{rank}\Omega_\lambda\ge r+2\) and
\[
\operatorname{codim}_V F_\lambda=r+\operatorname{rank}\Omega_\lambda\ge2r+2.
\]
Define \(G=H\setminus\bigcup_{\lambda:\operatorname{rank}\Omega_\lambda>r+1}F_\lambda\).

If \(v\in H\), then \(M_v|_{H^2}=0\), so \(\operatorname{rank}M_v\le2r\). If \(u\in\ker M_v\), then for \(\lambda=u+H\) and all \(h\in H\),
\[
\Omega_\lambda(v,h)=T(u,v,h)=0.
\]
Thus \(v\in\ker\Omega_\lambda\), forcing \(\operatorname{rank}\Omega_\lambda\le r+1\) by the definition of \(G\). The \(H\times H\) block of \(M_u\) is \(\Omega_\lambda\). Adding \(r\) complementary rows and columns raises rank by at most \(2r\), hence \(\operatorname{rank}M_u\le3r+1\). This holds for every \(u\in\ker M_v\). \(\square\)

## 4. Explicit small-bias deterministic selector

An \(\varepsilon\)-biased multiset \(S\subseteq V\) satisfies
\[
\left|\mathbb E_{x\in S}(-1)^{c(x)}\right|\le\varepsilon
\quad(c\in V^*\setminus\{0\}).
\]
For any linear subspace \(L\le V\), the Fourier expansion of its indicator gives
\[
|\Pr_S[L]-2^{-\operatorname{codim}L}|\le\varepsilon. \tag{4}
\]

Set \(\varepsilon=2^{-(2r+1)}\). From Lemma 3.1 and (4),
\[
\begin{aligned}
\Pr_S[G]
&\ge2^{-r}-\varepsilon
-(2^r-1)\bigl(2^{-(2r+2)}+\varepsilon\bigr)\\
&=2^{-r-2}+2^{-(2r+2)}>0. \tag{5}
\end{aligned}
\]
Thus every \(\varepsilon\)-biased multiset contains at least one good direction.

**Lemma 4.1 (explicit generator).** Choose \(q=2^m\) as the smallest power of two with
\[
q\ge\max\{2,(n-1)2^{2r+1}\}.
\]
Construct \(F=\mathbb F_q\). For every \(a,b\in F\), set
\[
x(a,b)_i=\operatorname{Tr}_{F/\mathbb F_2}(ab^i),\quad 0\le i<n,
\]
with \(b^0=1\), including \(b=0\). Then the multiset \(S=\{x(a,b):a,b\in F\}\) is \(\varepsilon\)-biased and has \(q^2=O(n^2 2^{4r})\) entries.

**Proof.** For nonzero \(c\in\mathbb F_2^n\), the polynomial \(p_c(z)=\sum_i c_i z^i\) is nonzero and has degree at most \(n-1\). Averaging \((-1)^{\operatorname{Tr}(ap_c(b))}\) over \(a\) is zero unless \(p_c(b)=0\), when it equals one. Therefore the bias is the fraction of roots of \(p_c\) in \(F\), at most \((n-1)/q\le\varepsilon\). The size bound follows from minimality of \(q\). A representation of \(F\) can be obtained deterministically by enumerating degree-\(m\) monic binary polynomials and testing irreducibility. This takes \(2^m\operatorname{poly}(m)=2^{O(r)}\operatorname{poly}(n)\) time. \(\square\)

The trace generator is a standard construction in the small-bias literature; see Alon, Goldreich, Håstad and Peralta (1992), *Simple constructions of almost k-wise independent random variables*, Random Structures & Algorithms 3(3), 289–304. This citation credits the technique, not the present theorem's novelty.

## 5. Algorithm and correctness

```text
UNIVERSAL-CORE(T,r)
Input: coefficients of alternating T on F_2^n, integer r
Promise: q*(T) <= r

1. If r=0, return V (under the promise, T=0).
2. If n<=8r+2, return {0}.
3. Build the explicit epsilon-biased multiset S of Lemma 4.1.
4. For each v in S:
     U := kernel(M_v)
     K := SYMMETRIC-POSTPROCESS(T,U) from Lemma 2.2
     Verify T|_{K^3}=0.
     If codim(K)<=8r+2: return a basis of K.
5. If no candidate succeeds, report "promise q*(T)<=r not satisfied".
```

The final report in Step 5 is logically justified by the theorem: no successful candidate implies the promise was false. The algorithm is **not** claimed to decide the exact value of \(q^*(T)\).

**Correctness.** By (5), some \(v\in S\cap G\). For this \(v\), \(U=\ker M_v\) satisfies \(\operatorname{codim}U\le2r\) and \(R(U)\le3r+1\). Lemma 2.2 returns isotropic \(K\) with
\[
\operatorname{codim}K\le2r+2(3r+1)=\boxed{8r+2}.
\]
The loop therefore succeeds under the promise.

**Running time.** There are \(O(n^2 2^{4r})\) candidate entries. Each contraction, kernel, postprocessing step, and isotropy check takes \(\operatorname{poly}(n)\) bit operations. The field construction is also within \(2^{O(r)}\operatorname{poly}(n)\). Thus the total time is \(2^{O(r)}\operatorname{poly}(n)\).

**Edge cases.** If \(n=0\), \(T=0\) and the algorithm returns immediately. If \(r=0\), the promise forces \(T=0\). If \(n\le8r+2\), the zero subspace is a valid isotropic output. The multiset may contain repeated vectors; the probability argument counts multiplicities. No randomness is used.

## 6. Corollary: exact cubic Boolean signed sums

Let \(P:\mathbb F_2^n\to\mathbb F_2\) be given in algebraic normal form, of degree at most three. Its third discrete derivative is
\[
T_P(x,y,z)=P(x+y+z)+P(x+y)+P(x+z)+P(y+z)
           +P(x)+P(y)+P(z)+P(0).
\]
For cubic \(P\), this is an alternating trilinear form, and for distinct \(i,j,k\), \(T_P(e_i,e_j,e_k)\) is the coefficient of \(x_ix_jx_k\) in the cubic ANF.

Assume \(q^*(T_P)\le r\). Recover \(K\) as above and choose a complement \(W\) so \(V=K\oplus W\). Then
\[
\sum_{x\in V}(-1)^{P(x)}
=\sum_{w\in W}\sum_{k\in K}(-1)^{P(w+k)}.
\]
Because \(T_P|_{K^3}=0\), each \(k\mapsto P(w+k)\) has degree at most two. Its signed sum can be evaluated exactly in polynomial time by binary quadratic-form reduction, including affine and constant terms. Since
\[
|W|=2^{\operatorname{codim}K}\le2^{8r+2},
\]
the entire exact sum is computed deterministically in \(2^{O(r)}\operatorname{poly}(n)\) bit operations.

## 7. Related work and precise novelty boundary

This section distinguishes **structural existence**, **recovery of a slice decomposition**, **recovery of a common isotropic subspace**, and **worst-case deterministic parameterized running time**. These distinctions are essential to evaluating the contribution of Theorem 1.

### 7.1. The parameter and slice rank

For a trilinear form \(T\), let \(\operatorname{sr}(T)\) denote its slice rank: the minimum number of terms of the form \(\ell(x)B(y,z)\), \(\ell(y)B(x,z)\), or \(\ell(z)B(x,y)\) needed to represent \(T(x,y,z)\). For alternating \(T\), the following inequalities hold:
\[
q^*(T)\le\operatorname{sr}(T)\le3q^*(T). \tag{7}
\]
For the first inequality, intersect the kernels of the linear factors in any slice decomposition; on that intersection, each slice vanishes. For the second, choose an isotropic subspace \(H\) of codimension \(r=q^*(T)\) and expand \(T\) using a complement to \(H\): every nonzero term contains at least one complementary coordinate in one of the three slots, so grouping by the slot and complementary coordinate gives at most \(3r\) slices. Thus the present parameter is equivalent up to a factor of three to slice rank, but an **existence** bound for slice rank is not automatically an **efficient decomposition-recovery** algorithm.

### 7.2. Lampert: analytic rank and slice rank

Amichai Lampert, *Slice Rank and Analytic Rank for Trilinear Forms*, arXiv:2404.19704 (2024; subsequently published in *Discrete Analysis*), establishes a quantitative slice-rank bound in terms of analytic rank over finite fields. Its argument contains structural and constructive algebraic steps, including low-rank contraction considerations. The comparison of interest is not whether the existence of an \(O(r)\)-codimension isotropic subspace follows from such results; via (7), that type of structural existence is already closely related to known slice-rank bounds. The narrower question is whether Lampert's **published proof and an explicitly specified implementation** produce, for all alternating \(T\) over \(\mathbb F_2\), an isotropic subspace in deterministic \(2^{O(r)}\operatorname{poly}(n)\) time. The cited work does not state this exact algorithmic guarantee. This observation does **not** exclude an unstated algorithmic consequence of its methods.

Source: https://arxiv.org/abs/2404.19704

### 7.3. Karam: structure of slice-rank decompositions

Thomas Karam, *Small Sunflowers and the Structure of Slice Rank Decompositions*, *Journal of the London Mathematical Society* (2026), studies the structure and multiplicity of slice-rank decompositions over finite fields. Structural bounds on the number or organization of possible decomposition data should not be equated with an enumeration procedure, and an enumeration bound with quadratic parameter exponent would not by itself imply the present singly exponential running time. The key unresolved comparison is whether Karam's structural methods, possibly combined with other algorithms, yield **deterministic recovery** with \(2^{O(r)}\) parameter dependence over \(\mathbb F_2\).

Source: https://doi.org/10.1112/jlms.70485

### 7.4. Deterministic tensor decomposition is a different output problem

*Faster & Deterministic FPT Algorithm for Worst-Case Tensor Decomposition* (ICALP 2025) studies parameterized **tensor-rank** decomposition, especially over the real and complex fields, with parameter dependence of the form \(2^{k^{O(1)}}\) in its stated deterministic setting. Tensor rank, slice rank, and common isotropic-core recovery are different output specifications. A prior tensor-decomposition algorithm subsumes Theorem 1 only if one supplies a reduction that preserves the field, parameter dependence, determinism, and output guarantee. No such reduction is established in this manuscript.

Source: https://doi.org/10.4230/LIPIcs.ICALP.2025.28

Related finite-field tensor-rank and reconstruction algorithms, including work by Jason Yang and by Peleg, Shpilka, and Volk, likewise require a careful output- and runtime-preserving comparison; a result about rank-one tensor decomposition does not automatically recover a low-codimension common isotropic subspace.

### 7.5. Established ingredients and related structural methods

The trace-based \(\varepsilon\)-biased multiset used in Lemma 4.1 is a classical pseudorandomness construction. See Noga Alon, Oded Goldreich, Johan Håstad, and René Peralta, *Simple Constructions of Almost k-Wise Independent Random Variables*, *Random Structures & Algorithms* **3** (1992), 289–304. We do not claim this generator as a new construction.

Other relevant lines include Haramaty–Shpilka on biased cubic polynomials; Cohen–Moshkovitz on analytic versus partition rank; and Bhattacharyya–Hatami–Tulsiani on algorithmic polynomial regularity. They provide context for low-rank structure and polynomial algorithms, but any claim that one of them does or does not subsume Theorem 1 requires comparing the exact characteristic, parameter, output, determinism, and worst-case time.

### 7.6. Comparison matrix

| Work or research line | Main object | Main type of guarantee | Does the cited result *as stated* give deterministic \(2^{O(r)}\operatorname{poly}(n)\) isotropic-core recovery over \(\mathbb F_2\)? |
|---|---|---|---|
| Lampert, trilinear slice/analytic rank | General finite-field trilinear forms | Structural rank bound | Not explicitly stated |
| Karam, slice-decomposition structure | Finite-field slice decompositions | Structural classification/counting | Not explicitly stated |
| ICALP 2025 deterministic tensor decomposition | Rank-one tensor decompositions | Parameterized decomposition in different field settings | Not directly |
| AGHP 1992 small-bias construction | Pseudorandom finite sets | Explicit \(\varepsilon\)-biased generator | No, only a component |
| Present candidate theorem | Alternating \(3\)-forms over \(\mathbb F_2\) | Deterministic recovery of an \(8r+2\) isotropic core | Claimed and proved here, subject to independent verification |

### 7.7. Scope of the originality claim

**Precise proposed contribution:** Given an explicit alternating trilinear form \(T\) over \(\mathbb F_2\) and the promise \(q^*(T)\le r\), deterministically recover a common isotropic subspace of codimension at most \(8r+2\) in \(2^{O(r)}\operatorname{poly}(n)\) time **without** being given the isotropic subspace or a slice decomposition.

The structural existence of an \(O(r)\)-codimension isotropic subspace, the rank techniques, and the small-bias generator should **not** be claimed as individually new. The potential algorithmic contribution is their composition into the stated universal deterministic recovery guarantee and explicit codimension bound.

**Novelty qualification:** The cited papers do not state an identical guarantee in the formulations compared here. This is not a comprehensive priority proof. The author does not claim that no equivalent theorem or parameter-preserving reduction exists elsewhere. A publication referee should specifically check deterministic finite-field slice-decomposition recovery, matrix-space algorithms, and constructive consequences of the Lampert and Karam arguments.

The theorem does not settle unrestricted \(\mathsf P=\mathsf{BQP}\), \(\mathsf P\) versus \(\mathsf{NP}\), or elliptic-curve discrete logarithms.

## 8. Verification and independent-review instructions

The research program reports exact finite-field checks of the matrix inequality, deterministic selection, isotropic output verification, and cubic signed-sum comparisons. These are supporting checks only. The reviewer should independently verify (1) in full generality, the symmetric one-space rank-moment argument, the codimension and density arithmetic in (5), the field-generator complexity, and the third-derivative corollary. A separate literature review should assess novelty.

**Manuscript verdict:** A complete, self-contained candidate proof with the improved \(8r+2\) constant, prepared for independent mathematical review. This document does not claim publication, community acceptance, or formal proof-assistant certification.
