# Independent adversarial review

Claude reviewed the mathematical record at commit `b386a6c1f4dd7b9caaa0618cbf706021c996e8db` on 12 December 2026. The full research review is pinned at commit `f8763bcf8f3504a7e37d435d75179049c0663c6a`. The SHA-256 of the original review file is `65d9ad16328d083b392ebf2f2246ca3ba2d603829b57045ec2e45fd984421b71`.

Sections 2–4 below reproduce the original review verbatim. Its terms “proven”, “verified” and “inherited” mean, respectively, that the reviewer checked the written argument, ran a finite computation, or used an earlier result. This was an independent AI-assisted research review. The review found no substantive mathematical gap within its scope. It recommended naming the separate order-eight dependency explicitly in the universal statement. The manuscript supplies that citation.

## 2. density.md (rational density at certified smooth labels)

| Step | Status | What held and why |
|---|---|---|
| Tangent-space spanning | proven | The annihilator reduces to $\det[F(U_i),G(U_i),B(U_i)]=0$ for all frames; the grid Nullstellensatz with degree $\le 6n$ is applied with enough grid points; averaging over determinant-one diagonal sign matrices on a quaternionic 4-plane kills every monomial except those whose odd-vertex set is the six endpoints or its complement. |
| Complementary matching at order 12 | proven | At $n=12$ the complement of the six endpoints is the three spare pairs. An even permutation swapping two spare pairs fixes the endpoint term and negates the complement term, so the complement cannot cancel it. I checked parity and the sign change. |
| Propagation | proven, verified locally | Condition (1) on the 8 local vertices plus deletion condition D gives $B\in\mathrm{span}(F,G)$ edge by edge; exterior edges use deletion. Replay passes all 28 deletions per block and propagation on 66 edges at order 12. |
| Stability box | proven | $\|X-N\|_{\max}<1/100$ moves each $f$ entry by at most $0.0201$ and each $2\times2$ determinant by less than 1, so integer-valued nonvanishing at $N$ persists. |
| Arithmetic at varying rational bases | proven | Frames $C=(I-pZ)\,\mathrm{adj}(I+pZ)\equiv I \pmod p$ with $p=1000000009$. Any rational base $Y\equiv N\pmod p$ gives the same reductions. No step divides by $n$, so the residue condition survives every move. |
| Elliptic step | proven, Mazur inherited | Plane cubic $f=q_0d_1-q_1d_0$, base point $O=[w]$, $T=O\ast O$. Good reduction via the rank-15 derivative test; $O,\dots,12T$ distinct mod $p$, so by Mazur $T$ has infinite order. Multiples of $2\#E(\mathbb F_p)T$ stay $\equiv N$ and are dense in the identity component. |
| First inverse-function step | proven | Individual moves are realized by the implicit function theorem on a pivot with a nonzero integer minor. |
| Second inverse-function step | proven | The closure $\mathcal C$ of reachable rational points is open (inverse function theorem on a composition of moves whose differentials span) and closed, hence all of $N$'s component of the smooth box. |

Scope: the conclusion holds in the smooth box around a certified representative. It says nothing about singular labels. I did not infer, and the directory does not claim, density at singular labels from density at smooth ones.

## 3. packing.md (Q3: one-third and one-quarter floors)

| Item | Status | Notes |
|---|---|---|
| Tile slopes, duplicate splitting | proven | Negative tiles repeat values in different rows; the active row's $\pm1$ splits duplicates by exactly one. |
| Marked half sums and auxiliary $(R,-R)$ | proven | Running-sum sign choice keeps $|{\rm sum}|\le2$; local choice cancels it; order 12 matching $(0,2,-1),(4,6,1),(8,10,1)$ gives zero (replayed). |
| Exact diagonal correction $\delta$ | proven | $\delta=-(3mS+R+3T/2)\in[0,3)$; for $k\ge4$ the two auxiliary signs give residues that are negatives mod 6, so one gives $\delta\le3/2$. |
| Signed-label availability | proven, verified | Brute force over all $M\le22$: every claimed target occurs for $l=2$, $l=3$ ($M\ge4$) and $M\ge l\ge4$. Zero failures (`labels.log`). |
| $k=3$ placement | proven | Needs $m\ge8$, i.e. $n\ge16$. Order 12 has $k=6$; order 8 is inherited. |
| Radius $U=6m^2-2$ | proven | Saving of at least 3 per tile ($k\ge4$) or 6 globally ($k=3$). Tangent efficiency $(n^2-1)/(3n^2-4)>1/3$. |
| Real path and Newton correction | proven | Constants 117, 128, $52t$, 400 recomputed; $117+128\cdot52/1024<128$. |
| Strict window margins | proven | Both inequalities hold on $\varepsilon\le1/(2000n^4)$ (one third) and $\varepsilon\le1/(1300n^2)$ (one quarter). |

## 4. optimality.md (Q4 for generalized doubles)

| Item | Status | Notes |
|---|---|---|
| All tiles positive, squares exactly $(1\pm ta_r)(1\pm t|b_c|)$ | proven | |
| Marked-sum cancellation between $r$ and $r\oplus1$ | proven | |
| $\lambda=\varepsilon/((n^2-1)(1+\varepsilon))$, gaps $2\lambda(1\mp\varepsilon)$, efficiency $>(1-\varepsilon)/(1+\varepsilon)$ | proven | Window $\varepsilon\le1/200$ is uniform in $n$. |
| `arrange(B,C)` for any halves of order $m\ge8$ | verified | Fresh random equivalents of Sylvester and Paley halves at $m=8,12,16,20,24,32$ ($n$ up to 64), 18 runs, exact rational `finite_window` passes every time (`spot_doubled.log`). |
| LP characterization $(q-1)g^\ast/2$ | proven | Necessity holds at any label, singular included. Sufficiency holds only at certified smooth density labels. |
