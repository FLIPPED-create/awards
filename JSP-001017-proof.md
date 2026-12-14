# Rays in the composite-restricted visible lattice in every positive direction

**JSP-001017 · Erdős problem 1212 · 14 December 2026**

**Answer to the original question.** Yes. A ray is an infinite sequence of distinct vertices, where at each step one coordinate changes by $\pm1$ and the other stays fixed. Call a lattice point $(x,y)$ safe if $x,y>1$, $\gcd(x,y)=1$, and at least one coordinate is composite. We use positive integer coordinates throughout.

**Attribution and scope.** Alex Chengyu Li [2] already answered the existence question, proving a ray theorem for almost every ratio in $(4/3,5/3)$. This note adapts his use of rough composite rows, supporting columns and modular interpolation. It uses five balanced semiprimes, quadratic interpolation, connected strips and nested intervals of directions to give a different proof with a prescribed limiting ratio. We make no priority claim. The argument below stands on its own given the cited prime estimates. The earlier Lean evidence for Li's theorem does not certify the extension below.

## Theorem

For every fixed real $\alpha>0$, there is a ray of safe points along which both coordinates tend to infinity and

$$
\left|\frac{x}{y}-\alpha\right|=O_\alpha(y^{-1/100}).
$$

In particular, taking $\alpha=1$ answers the strengthened question on p. 114 of [1]. The construction stays off the diagonal even in this case.

## 1. A choice of direction at each integer scale

Fix rational numbers $0<a<\alpha<b$. Let $H_n=\lceil n^{1/100}\rceil$. Height means the maximum absolute coefficient. In $[a,b]$ mark the endpoints and every real root there of every nonzero integer polynomial in one variable of degree at most two and height at most $H_n$. The endpoints are themselves such roots for large $n$. Use consecutive distinct marks as the endpoints of left-closed, right-open cells. Let $\beta_n$ be the midpoint of the cell containing $\alpha$. This convention includes the case that $\alpha$ is a mark.

The cells refine one another. Their lengths are $O_b(H_n^{-1})$, since for $m=\lfloor H_n/(b+1)\rfloor$ all multiples of $1/m$ in the interval occur as roots of $mT-k$. Thus $\beta_n=\alpha+O_b(H_n^{-1})$.

**Separation.** Distinct real roots of the whole family of height at most $H\ge 1$ differ by at least $1/(64H^7)$. Each root belongs to a primitive irreducible integer factor of height at most $H$. This follows by taking primitive parts for irreducible quadratics and by the rational root theorem for linear factors, first removing any power of $T$. Two real roots of the same irreducible quadratic differ by at least $1/H$ by its discriminant. For distinct irreducible factors $P,Q$ (up to sign), the absolute resultant is a positive integer. In its product formula

$$
|\operatorname{lc}(P)|^{\deg Q}|\operatorname{lc}(Q)|^{\deg P}
\prod_{P(u)=0,\ Q(v)=0}|u-v|
$$

the leading coefficient contribution is at most $H^4$ and each of the at most three other differences is at most $4H$, by the root bound $1+H$. This proves the estimate.

Let $L_n$ denote the closed segment between $\beta_n$ and $\beta_{n+1}$, in either order. Both endpoints lie in the interior of the same scale-$n$ cell. Each is at distance at least $1/(128H_{n+1}^7)$ from that cell's boundary, by separation at the finer level. The entire segment has this margin from every real root of the old family, including roots outside $[a,b]$.

**Exclusion of small equations.** Suppose $x,y\asymp_\alpha n$ and

$$
\operatorname{dist}(x/y,L_n)\le C_\alpha n^{-3/20}
$$

for a fixed constant. For all large $n$, no nonzero $F\in\mathbb Z[X,Y]$ of total degree at most two and height at most $H_n$ vanishes at $(x,y)$. Indeed, the distance perturbation is $o(H_n^{-7})$. For $s=\deg F\ge 1$ let $f(T)=F_s(T,1)$, where $F_s$ is the top homogeneous part. This is nonzero, since distinct monomials of degree $s$ give distinct powers of $T$. A zero of $F$ would give

$$
|f(x/y)|\ll_\alpha H_n/n
$$

after division by $y^s$. But each real root of $f$ is at distance $\gg H_n^{-7}$ from $x/y$. Any nonreal root has imaginary part of magnitude at least $1/(2H_n)$ by the quadratic formula. Factoring $f$ gives $|f(x/y)|\gg H_n^{-14}$, also valid for a nonzero constant $f$. This contradicts $H_n^{15}=o(n)$. A nonzero constant $F$ cannot vanish either.

## 2. Two ingredients for the strips

Unless marked otherwise, integer intervals include both endpoints. Length in sites means cardinality. All scale comparisons are uniform on fixed positive multiples of $n$. Constants may depend on $\alpha,a,b$.

**Short blocks of five semiprimes.** For any $T\asymp n$, the interval $(T,T+n^{17/20}]$ contains a block of at most $B_n=\lceil(\log n)^3\rceil$ consecutive integers with five distinct products of two primes, both prime factors $\asymp\sqrt n$. These five integers are pairwise coprime.

To see this, take primes $p$ between $\sqrt T/4$ and $\sqrt T/3$. The prime number theorem gives $\gg\sqrt n/\log n$ choices. For each $p$ count primes $q$ in

$$
(U,U+V],\qquad U=T/p,\qquad V=n^{17/20}/p.
$$

Here $U\asymp n^{1/2}$ and $V\asymp n^{7/20}$. In particular $U^{2/3}\le V\le U^{0.99}$ for large $n$. Guth and Maynard [3, Corollary 1.3] with $\varepsilon=1/10$ give $\gg V/\log U$ choices, uniformly. Since $q>p$, unique factorization gives $\gg n^{17/20}/(\log n)^2$ distinct products. Partition the interval's integer sites into blocks of at most $B_n$ sites, all but possibly the last of size $B_n$. The average count per block tends to infinity. In a block containing five products, a shared prime would divide a positive difference smaller than $B_n$, although it is $\gg\sqrt n$. This is impossible.

**Frequent supporting columns.** If $J$ is a block of $O((\log n)^3)$ integers of size $\asymp n$, then every interval of $D_n=\lceil n^{1/2000}\rceil$ consecutive sites of size $\asymp n$ contains a composite $v$ coprime to every member of $J$. Thus the whole column $\{v\}\times J$ is safe. The same argument gives supporting rows.

Let $Q$ consist of the primes dividing at least one member of $J$. Then $k=|Q|=O((\log n)^4)$, since each member has at most $O(\log n)$ prime factors. Choose a prime $r\notin Q$ with $r\le(\log n)^6$, possible by the prime number theorem. We seek $v=ru$. The possible integers $u$ form an interval of $M=D_n/r+O(1)$ sites and are all larger than one. We show at least one avoids all primes in $Q$.

In increasing order the primes are at least $2,3,\ldots,k+1$, so

$$
\prod_{p\in Q}(1-1/p)\ge (k+1)^{-1},
\qquad S=\sum_{p\in Q}1/p\le\log(k+1).
$$

Take the smallest odd $m\ge100\log\log n$. Odd-order inclusion-exclusion gives a lower bound on the surviving count of

$$
M\left(\frac1{k+1}-\frac{S^{m+1}}{(m+1)!}\right)-(k+1)^{m+1}.
$$

Indeed, each multiple count differs from its length-over-modulus estimate by at most one, and there are at most $(k+1)^{m+1}$ retained subsets. For the main coefficients, the odd and next even Bonferroni sums bracket the full product and differ by at most $S^{m+1}/(m+1)!$. This is at most $(eS/(m+1))^{m+1}=o((k+1)^{-1})$ since $S\le5\log\log n$ eventually. The rounding error is $\exp(O((\log\log n)^2))=n^{o(1)}$, whereas $M/(k+1)\gg n^{1/2000}/(\log n)^{10}$. The lower bound is positive.

## 3. The local obstruction and the connection rule

Work inside a rectangle satisfying the exclusion condition of Section 1 at every site. Suppose its vertical interval $J$ is a short block as above with five distinguished semiprime heights $c_i$. Every horizontal subinterval of at most $D_n+1$ sites has a distinguished row safe across the entire subinterval.

Otherwise pick one unsafe point on each of the five rows within the subinterval. The row number is composite and both coordinates exceed one, so each unsafe point has a common prime divisor $p_i\gg\sqrt n$ of its two coordinates. The five primes are different by pairwise coprimality. Write the points as $(x_0+a_i,y_0+b_i)$ relative to the lower left corner of this small rectangle. Both offsets have absolute value at most $D_n$ for large $n$.

Evaluate $1,A,B,A^2,AB,B^2$ on the five offset pairs. The resulting integer matrix has rank $t\le5$. Choose a nonsingular $t$ by $t$ minor and one more column on the same rows. The signed maximal minors of these $t+1$ columns give a nonzero kernel vector, extended by zeros on unused columns. All rows annihilate it since the chosen rows span the row space over the rationals. Its entries are bounded by

$$
t!D_n^{2t}\le120D_n^{10}\le H_n
$$

eventually. Hence there is a nonzero polynomial $P(A,B)$ of degree at most two and height at most $H_n$ vanishing on the offsets. Reduction modulo $p_i$ gives $P(-x_0,-y_0)\equiv P(a_i,b_i)=0\pmod{p_i}$. Therefore

$$
\prod_{i=1}^5p_i\mid P(-x_0,-y_0),\qquad
\prod_{i=1}^5p_i\gg n^{5/2},\qquad
|P(-x_0,-y_0)|\ll H_n n^2=o(n^{5/2}).
$$

The value must be zero. This contradicts Section 1 for $F(X,Y)=P(-X,-Y)$ at the corner. The vertical version follows by interchanging rows and columns in the argument, keeping the polynomial in the original coordinate order.

**Connection rule.** In a horizontal strip of height $J$, any two full safe columns are connected inside the strip. If both points are on the same full column, simply follow it. Otherwise list all full safe columns between them, endpoints included. Consecutive columns are at distance at most $D_n$, since otherwise the intervening sites would contain a supporting column by Section 2. Join each consecutive pair by a full safe horizontal segment from the preceding paragraph. The columns allow a change of row one unit at a time. The same rule holds with rows and columns exchanged. All segments refer to every integer site on them.

## 4. Joining strips and taking a ray

For each sufficiently large integer $n$ pick blocks $I_n,J_n$ as in Section 2 respectively in

$$
(\beta_n n,\beta_n n+n^{17/20}],\qquad (n,n+n^{17/20}].
$$

Use $\operatorname{hull}$ for the smallest integer interval containing both arguments. At stage $n$ take the two rectangles

$$
R_n=\operatorname{hull}(I_n,I_{n+1})\times J_n,\qquad
S_n=I_{n+1}\times\operatorname{hull}(J_n,J_{n+1}).
$$

Every site in either has $y=n+O(n^{17/20})$ and $x/n$ between the two midpoints up to $O_\alpha(n^{-3/20})$ at either end. Thus $x,y\asymp_\alpha n$ and $x/y$ satisfies Section 1. This estimate allows either ordering of overlapping or disjoint blocks. Blocks from scale $n+1$ also have length $O((\log n)^3)$ and distinguished prime factors $\asymp\sqrt n$ at scale $n$.

In each of the three small boxes

$$
I_n\times J_n,\qquad I_{n+1}\times J_n,\qquad I_{n+1}\times J_{n+1}
$$

there is a full safe row and a full safe column by Section 3, since the block lengths are $o(D_n)$. They meet. Pick one such intersection in each diagonal box $I_n\times J_n$ once and for all, and one in the intermediate box at each stage. In $R_n$ join the first two intersections by the column connection rule. In $S_n$ join the last two by the row rule. Thus the paths from successive stages share an actual vertex. No assumption about increasing block positions or monotonicity of the paths is needed.

Their union is an infinite connected graph of degree at most four. Root the tree of finite simple paths at its first chosen intersection. It has arbitrarily deep nodes since graph balls are finite, so König's infinity lemma gives a ray. Each initial finite collection of stages contains just finitely many vertices. On later stages $x,y\asymp_\alpha n$ and

$$
|x/y-\alpha|\ll_\alpha n^{-3/20}+H_n^{-1}\ll_\alpha y^{-1/100}.
$$

The ray visits any finite set only finitely often. Both coordinates therefore tend to infinity and the stated estimate follows. This proves the theorem.

## References and contribution record

1. P. Erdős, [A survey of problems in combinatorial number theory](https://www.renyi.hu/~p_erdos/1980-03.pdf#page=26), Annals of Discrete Mathematics 6 (1980), printed p. 114. See [Erdős problem 1212](https://www.erdosproblems.com/1212) and the [prize entry](https://github.com/TheJustinSunPrize/awards/blob/f6ef7124a8569d2549c2614c6cf64e8da9b32d5e/problems/catalog-1001-1022.md#JSP-001017).
2. Alex Chengyu Li, [Infinite paths in the composite-restricted visible lattice](https://doi.org/10.2139/ssrn.7425758), Theorem 1.1, first public 6 September 2026. [Source at a fixed revision](https://github.com/crabsatellite/erdos-1212-visible-lattice-path/blob/400001f0847afe36a26c588d34445210dbdc116e/paper/erdos1212_algebraic_corridors.tex), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [author's attribution update](https://crabresearch.com/research/erdos-1212-algebraic-corridors) credits rafalwrona for a local determinant observation and Duncan for earlier drift and finite-path observations.
3. L. Guth and J. Maynard, [New large value estimates for Dirichlet polynomials](https://arxiv.org/pdf/2405.20552#page=2), Corollary 1.3, pp. 2–3.

This adaptation was developed and written by OpenAI Codex at the submitting account holder's request. AI agents also checked the reasoning. No independent human verification of this version or full Lean verification of its theorem is asserted. No claim is made to Li's proof, his formalization or a prize payment. Text of this note is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
