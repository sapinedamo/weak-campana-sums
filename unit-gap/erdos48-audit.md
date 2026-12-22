# Degree 48 and Erdős 366

## Result and scope

R18 already contains most of the missing implication in Corollary 37.5 and Theorem 37.6, pp. 165–166. These later sections supply a specialization of OpenAI's spectral theorem for the actual marks of Section 34. There is a shorter argument below for unstable data in the unit problem. No general theorem for all flags and all profiles is needed. The early warning after Corollary 34.6 (R18 lines 11924–11930) is accurate for Section 34 in isolation. It needs a cross-reference to Section 37 to avoid suggesting that the *specialization used on this fibre* remains an additional conjectural input.

The deduction uses [OpenAI, Absolute spectral height inequalities on the projective line, revision d8a83e95f2](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/paper.pdf), henceforth ASH, and the finite search in Lemma 27.2. I checked the statements and conventions against the text of the 14 December 2026 PDF, SHA-256 ceb103a5340739235684658f612f1eeebae88ffa1ba492c72710cf0fd58598b1. I did not reprove ASH or independently rerun the 1,238,588,366-input search. Those are distinct from the specialization and the numerical checks below. S, the two remaining Campana signatures and a common metric for both real embeddings do not enter this argument.

## Specialization

Write $F=\mathbb Q(\sqrt3)$ and let $E/\mathbb Q$ be Galois containing $F$, the twelfth roots of unity and the marks. It is totally imaginary. Put $H=\mathrm{Gal}(E/F)$, $d=|H|$, $[E:\mathbb Q]=2d$. For one fixed mark $P=P_U$ use the order $o=1_{[1,11)}+1_{[12/5,48/5)}$ on $H$ and zero elsewhere. Use $\Lambda_g=g^{-1}P$ for $g\in H$. Then $g\Lambda_g=P$ at every active slot, exactly ASH (10.6). The marked lines in the stability test are the conjugates over $F$. Each has mass $R/(2[F(P):F])$, where $R=215/176$. No mark is defined over $F$. Indeed complex conjugation sends the parameter to $1/\bar U$, whereas $|U|=1$ would imply $64|y|\le 2000$. The actual flags have coordinates in $F$ and height $H_0=(\log 2)/2$. The Gram matrices with diagonals 2 and off-diagonal $\sigma(\sqrt3)$ are determinant one, positive definite and conjugation compatible. Reindexing by $g\in H$ preserves them. Thus $h(g^{-1}P)=h(P)$. The family of metrics is permitted by ASH Theorem 10.2 on p. 196.

Use the order itself as the envelope in ASH (10.3). Every complex conjugation fixes $F$ pointwise. The active set is therefore invariant. Group all intervals at each active automorphism in one class, allowed by ASH Definition 9.13. The cross-class clipping correction vanishes. ASH (2.3), (2.4), (10.4), and the pair count in the proof of Theorem 10.5 give $dC$ from the same automorphism and $dD_+$ from $d/2$ unordered conjugate pairs, each counted over the full frequency square. The archimedean cost in (10.5) is $(C+D_+)/4$, the marked height is $Rh(P)/2$.

With $\nu(p)=1$ take the ASH weight to be $w_v\log p$. All local quantities below except heights are in valuation units. Let $R_2=\int o^2\,dR=R(1+2\lambda)$ and $\lambda=11/43$. Equations (10.6)–(10.8) and Lemma 10.3 of ASH give
$$
G_v^E=\frac{\log p}{2}\left(V_v^F-\frac12 C_v^F-\frac{\delta_{F,v}}4 R_2\right).
$$
Here $C_v^F$ is the scalar contact. Put $W=\sum_v n_v w_v\log p$, $\mathcal V=\sum_v n_v(\log p)V_v^F$ and $S_c=\sum_v n_v(\log p) C_v^F$. The only prime powers below eleven sharing a component are $2,4,8,3,9$. The two ramified primes have contact factor $1/2$, while $5,7$ are inert and do not repeat on the support. The different exponents at $2,3$ are $1,1/2$ from $2\sqrt3$, giving $\sum n_v\delta_{F,v}\log p=(\log 12)/2$. Double ASH (10.5), moving the two local corrections to the right. For stable data this gives
$$
\mathcal V-2WH_0\le Rh(P)+\frac{C+D_++S_c}{2}+\frac{R_2\log12}{8}
=R(h(P)+\Phi).
$$

For unstable data a mark cannot violate stability since its mass is at most $R/4$. Some flag $\alpha$ has $2W_\alpha-W>R/2$ and $W>R/2$. Apply R18 Lemma 37.4 with just this flag and set $B=\int o(z)\,dz/z=\log44$. The result is
$$
\mathcal V-2WH_0\le Rh(P)+(R-2W)H_0+S_c-\frac B2(2W_\alpha-W)<Rh(P)+S_c-BR/4.
$$
The direct interval computation gives $R\Phi-S_c+BR/4>0.5579955$. This proves the required estimate without any stability extension of ASH, auxiliary test or quadratic-mark estimate.

## Local rules and the numerical implication

ASH Section 10.2, pp. 196–198, explicitly allows the row on the evaluated line to lie outside $F$. The kernel generators on a component and ASH (6.3) give $v_j(\xi_i)=e^{-1}\min(1,p^{j-i})$ at unequal slots of one component. Brackets satisfy $v_j([t]_i)=p^{j-i}\nu(t)$. ASH Lemma 10.3 permits all interleavings respecting the order at each slot. For the first coefficient, in the same thickening after inverting $p$ the root with the stated evaluation is unique. For compatible brackets the absolute coefficient is multiplied by the evaluation of $\xi_{\rm abs}/\xi_F$, of valuation $\delta_{F,v}$ by ASH (10.9) applied from the absolute frame. See also R18 lines 13701–13850 for the direct generator, interleaving and isolated-pivot proofs. An integral unramified coordinate over $F_v$ has integral relative coefficient by a simple-root equation over the coefficient ring. These facts put the hypotheses for the local part of R18 Section 34 within ASH's frame.

For a unit gap $A$ cube-full, $B_0$ powerful, the correction $\mathcal W$ vanishes and $\mathcal E\ge0$. There are no poles. At 2 the sole cases are $m\ge3$ or $n\ge2$, at 3 they are $m\ge3$, $n\ge2$ or both zero. The independent verifier checks just these cases by reconstructing the dyadic recursion, the ternary savings, the scalar contacts, the different, the three archimedean bands and the error on the fibre. It uses integer and rational interval arithmetic. Even dropping the positive dyadic extra $J_2$, the maximum deficit at 2 is below $-1.1255$. The maximum at 3 is below $8.4665$. The resulting enclosures are
$$
20.559331931086<C_{81}<20.559331931994,
\qquad
20.569634517496<81(s-1)\log2<20.569634517497.
$$
The lower bound on the difference is $0.010302585503$. Hence $M\ge2^{81}$ contradicts the unit specialization of Theorem 34.5. Lemma 27.2 covers the entire remaining interval, with just $(8,9),(12167,12168)$ in the order (cube-full, powerful). Both have the powerful integer larger.

## Simpler fallback using the finite margin

One can also discard the harder end of the positive-weight ternary calculation in Section 34. At $p=3$, $m\ge3$, each of the twelve simple centres has $c=m-1\ge2$. Restrict the upper frequency to $3\le z<9/2$ with lower frequency $z/3$ of order one. Let $x=cz/6$. Then $c-x\ge1/2$. Read the lower slot first. Its vanishing imposes depth at least $c-x/3$ on the first unshifted column entry there, hence depth at least $1/2$ at the upper slot by the contact rule. The upper first pivot is at least $x/2+1/2$. The isolated second pivot is at least $x/2$ since $\nu(\partial_F t)\ge c-1/2\ge x$. Intersecting kernels cannot lower it. Thus the twelve contributions gain at least $6(1/3-2/9)/R=2/(3R)$. Replace $J_3=1/R$ by this weaker gain. Even with the archimedean error still evaluated at 81, $83(s-1)\log2-C_{81}-\log(3)/(3R)>0.2184184$. The bound $M<2^{83}$ still lies strictly inside the verification at 84 bits. The fallback needs no estimate for upper frequencies near six beyond the isolated rules.
