# Erdős 366 on the degree-24 cover

This audit uses the numbering of the [R18 manuscript](https://github.com/sapinedamo/weak-campana-sums/blob/0e0f062df136229784c023c06e8853e5bde62e0a/paper/Weak_Campana_Sums_R18.tex) and the pinned [OpenAI absolute spectral height preprint](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex) (ASH). The latter source has Git blob ID 35e2df39e877a246ec713b755ec3d49077cfd6c3.

## Logical conclusion

Equation (25.1) and the joint readings used in Section 32 follow from ASH Theorem 3.3 with the definitions of Section 2. They need neither averaged reflection S nor the degree-48 comparison nor an additional joint-kernel conjecture. This is also the rational part of R18 Corollary 37.5 (pp. 165–166, lines 14083–14104). Theorem 37.6 explicitly lists the profile used below. The standing assumption in Theorem 32.1 can thus be discharged by citation and specialization. Section 53, especially lines 19914–19921, must be read with this qualification. This audit does not independently establish the foundations of ASH Theorem 3.3 or its external antecedents.

For the classification one needs the finite checks as well. The numerical verifier independently checks the constants and covers every possible cube in the resulting range. For noncubes one needs a complete verification through $2^{83}$, supplied in the draft by the larger $2^{84}$ computation of Lemma 27.2. The verifier here makes no claim to have rerun that larger computation.

## Identification of the global inequality

Fix $A>1$ cube-full. For a powerful predecessor use $y=A$, and for a powerful successor use $y=-A$. The quartic in $T=U^6$ is monic and has constant term 729. Its 24 distinct nonzero roots in the $U$ coordinate give the marks in Section 25. A rational mark would have $U$ in the Eisenstein quadratic field and $U=1/\overline U$. Equating $(T-1)(T-9)^3/T^3$ at $T$ and $1/T$ gives the four factors in Section 25. The quadratic discriminants $-800$ and $-2816$ are not $-3$ times rational squares, $T=1$ gives $y=0$, and $T=-1$ would give a square root of $-1$ in that field.

Use a common finite Galois splitting field containing the cube roots of unity. Apply ASH (3.8) separately to each constant nonrational mark, with the common determinant-one Gram square root, primitive rational flag bases, and weights $w_v=w\log p$. The six flag heights are $S_0,S_1>0$. The cap therefore leaves them unchanged. In particular the argument does not require irreducibility of the whole fibre, a trivial point stabilizer, or any stability check. The flag and weight at a given place may depend on the chosen mark.

Write $C(o)$ for the ASH difference form with a constant mark and use positive reflection $D_+(o)$ as authorized after ASH Theorem 2.1. Write $C_p^0(o)$ for the full scalar contact in ASH (2.2), in logarithmic units. The normalization is

$$
2R\Phi=C(o)+D_+(o)+\sum_p C_p^0(o),
\qquad R=\int o(z)\,dz/z^2.
$$

In reciprocal frequency the difference form counts each unordered pair of intervals once, the reflection form integrates over the entire square, and the scalar contact counts overlaps of intervals with their prime-power dilates at the higher frequency. For $L=4.999$ the prime powers are 2, 3 and 4. Thus ASH (3.8), after dividing by $R$ and adding the content correction, gives for a single mark

$$
\sum_{p,v\mid p} n_v\log p\, H_v(U)
\le h_L(P_U)+\sum_{p,v\mid p} n_v\log p\, \delta_v(U)+\Phi.
$$

The finite row minimum is $\min(0,\nu U)+\delta_v(U)$ since the determinant of the two defining rows has valuation $\nu(\zeta-\zeta^2)$. Each archimedean row has squared norm $\sqrt 3(1+|U|^2)$. After summation over the 24 roots the sum of the corrected heights is therefore

$$
6\log 3+\mathfrak m(F)+
\tfrac12\sum_U\log(1+\min(|T|,|T|^{-1})^{1/3}).
$$

Here the roots are algebraic integers and the polynomial is monic. This proves exactly the unit-gap instance of (25.1), with the 24 copies of $\Phi$ retained.

## Identification of the joint kernels

ASH (2.1)–(2.2), source lines 757–805, specify a single lattice for each orbit. In the chosen flag coordinates it is

$$
T_{-x/2}\{(T_x V,W): V,W\in A_{\mathrm{inf}}\},
\qquad x=uw ,
$$

in units $\nu(p)=1$. The slot $i$ uses $\theta_i=\theta\varphi^i$ and $\xi_i=\varphi^{-i}\xi$. Multiplying by the common bracket preserves all earlier zero conditions and subtracts $p^i x/2$ from every pivot. Transport by $\varphi^i$ respects the algebraic lift by uniqueness in ASH Section 2.2. A primitive row may be normalized to $(1,t)$ in this chart, up to a local unit. The unshifted first reading is $\theta_i(T_xV)+t\theta_i W$. On its kernel, the second reading is

$$
\theta\left((\varphi^i(T_xV)+\langle t\rangle\varphi^i W)/\xi\right)
       +(\partial t)\theta_iW.
$$

This is the expression of R18 Lemma 32.3. ASH Lemma 2.2 (source lines 938 onward) allows every proposed order of readings preserving order inside each slot and extends rational shifts to real shifts. ASH (2.7) and Lemma 2.4 (source lines 1098–1150) allow isolated lower bounds. The entire scalar subtraction has already been included in $\Phi$, even when replacing exact pivots by such lower bounds.

For the dyadic double slot put $y_i=2^i x\le c$, $r=\max(-y_i,-\nu(\partial t))$. The bracket of $t$ is divisible by $\varphi^i T_x$. Dividing out this factor of valuation $y_i$ before dividing by $\xi$ leaves an integral quotient, since its numerator evaluates to zero. Thus the double pivot sum is at least $-r$ after shifting. On its kernel one has $\nu(\theta_i W)\ge y_i+r$ and $\nu(\theta_i V)\ge c+r$, as in (32.1). This uses the common lattice throughout.

For pattern 22, after reading the lower slot first, the lower bound is

$$
-2r+\min(1,c+2r)+\min(2x,1-r,2x+r).
$$

It is concave in $r$ on $[-x,D]$. The endpoint values $c+x$ and $1-2D+\min(2x,1-D)$ give the printed three rows. For 121 the two first-kernel congruences force the last first reading to vanish modulo two. Indeed, evaluation at the next slot squares the previous evaluation modulo two, and $(t-t^2)\theta_1W=0$ modulo two implies $(t-t^2)\theta_2W=0$ modulo two. The two-digit estimate of Lemma 32.2 strengthens this using the next Witt digit. For a nearby rational target $t_*$ the element of $W(\mathbb F_2)=\mathbb Z_2$ is Frobenius fixed. Its use at all three slots is legitimate.

## Local estimates

* For $p\ge5$, the branch indices $1,3,2,6,18$ are prime to $p$. The simple targets on a prime of order $m\ge3$ in $A$ have contact $m$, the other branches at zero have depth $m/3\ge1$, and those at one have depth at least one since the neighbour is powerful. Away from these branch fibres the roots are unramified. Thus the unmeasured branches cost zero in the isolated lower bound. There are no poles at finite primes in the unit-gap problem.
* At two put $V=T-1$. For $m=v_2(A)\le6$ the total $\nu(V)+3\nu(V-8)=6+m$ forces both valuations to equal $t_0=(6+m)/4$, including the equality case $m=6$. For $3\le m\le6$ the logarithmic multiplier of $V$ has valuation $3-t_0$ since $V^2+20V-8$ has valuation three. The signed cube factor of higher valuation has depth $t_0-1$, producing $\nu(\partial U)\ge\min(0,2t_0-5)$. At $m=0$ use $P=V^2/8+5V/2-1$, with $P^2=(1-y)T^3$. A powerful even neighbour implies $\nu P\ge1$. The three terms in the multiplier of $\mathcal L(V)$ have valuations $1,1/2,1/2+\nu P$, forcing the multiplier valuation $1/2$. Thus $\nu(\partial V)\ge0$ and $\nu(\partial U)\ge-1$. At $m\ge7$ the simple root has contact $m-4$ on its six branches. The other eighteen have the two signed cube depths 1 and 2 and an integral first coefficient. The short flag and the closer flag agree projectively modulo two, so the latter has integral rational coordinate in the former chart.
* At three and positive $n=v_3(A)$ the simple branch has short and long contacts $n-3/2,n-1/2$ and gives a content credit $3/2$ in total. On the remaining eighteen branches, $T=9W$, $\nu(W-1)=n/3$, so $\nu(\partial U)\ge-5/3$. The target chart has multiplier valuation $1/2$, giving $D=7/6$. For $y\equiv-1$ modulo three the six unit-root branches use $D=1/2$, the others $D=7/6$. For $y\equiv1$ the powerful neighbour gives $\nu(1-y)\ge2$, forcing $\nu T=3/2$. The local ramification index of $T$ is even and at most four, hence tame at three. Dividing by $\sqrt{27}$ leaves a unit and preserves the ramification index over an unramified extension. The logarithmic bound $-3/4$ on this unit gives $\nu(\partial U)\ge-3/2$ and $D=1$ in the chart. The six weighted branches at positive $n$ and all other ternary branches therefore give the losses in Section 32.

## Numerical and finite conclusion

The independent script verify_degree24.py bounds the Euler constant by the harmonic sum with a rigorous tail, bounds $\pi$ using Machin's identity, encloses logarithms by rational intervals and evaluates the clipped gains exactly in interval arithmetic. It verifies the $P_m,Q_n$ tables and all 30 exceptional valuation combinations. Equation (32.3) yields $\log_2 A<87.351$ in general and $\log_2 A<82.985$ for noncubes. This proof needs neither the last-bit strengthening in Proposition 32.4 nor an external interval search.

For cubes it now suffices to test $2\le z<2^{30}$. The factorization in Proposition 26.6 leaves 92,269 candidates per sign. Exact trial division with square and cube tests returns precisely $z=2,23$, both with the plus sign. For noncubes Lemma 27.2 covers $1<A<2^{84}$ and hence the entire required interval. Both surviving pairs have the cube-full entry first. The conclusion is the negative answer to problem 366 by Corollary 32.5, using ASH as an external theorem and the indicated finite enumerations. Neither S nor either of the two open Campana signatures enters this argument.
