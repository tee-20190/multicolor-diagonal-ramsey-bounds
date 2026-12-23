# Multicolor Ramsey Bounds by Simultaneous Common Neighborhoods

Thomas Shanahan (Independent), ORCID [0009-0002-8914-5603](https://orcid.org/0009-0002-8914-5603)

December 2026

*This is a Markdown copy of `paper.pdf`, made from the LaTeX source in `src/`. If the two differ, the PDF is the reference. Copyright (c) 2026 Thomas Shanahan. All rights reserved.*

## Abstract

Let $R_r(k)$ denote the least integer $N$ such that every $r$-edge-coloring of $K_N$ contains a monochromatic $K_k$. We establish computer-assisted exponential upper bounds for $r \in \lbrace 3,4,5\rbrace$, analytic upper bounds for general fixed palettes, and a conditional obstruction for a scalar recursive proof model.

For $r \in \lbrace 3,4,5\rbrace$, we prove that $\log R_r(k) \le H_r k + O(1)$ for every positive integer $k$, and hence $R_r(k) \le e^{\gamma_r k} \lt b_r^k$ for all sufficiently large $k$, with exact rational constants
$(H_3,\gamma_3,b_3) = (2.9539,\thinspace 295391/100000,\thinspace 19.19)$,
$(H_4,\gamma_4,b_4) = (5.219339,\thinspace 521934/100000,\thinspace 184.82)$, and
$(H_5,\gamma_5,b_5) = (7.852,\thinspace 785201/100000,\thinspace 2571)$,
improving on the Erdős–Szekeres bases $27$, $256$, and $3125$. The proof combines one-column and simultaneous-column variational walk estimates, a bootstrapped piecewise-affine profile for one fixed target, a $95$-stage hierarchy of asymmetric column weights and page slopes, and pointwise certificates for symmetric nonnegative-coefficient polynomials of degrees $7$, $9$, and $18$.

For general fixed palettes, an explicit product polynomial with geometrically spaced roots yields $\limsup_{k \to \infty} k^{-1} \log R_r(k) \le r\log r - 2^{-27}/(\log r)^2$ for every fixed integer $r \ge 2^{36}$, while a self-contained elementary argument yields eventual saving $k/(40000000 r)$ for every fixed integer $r \ge 2$. Both general rates are asymptotically weaker in $r$ than the $ck\log r$ saving reported in the December 2026 revision of Yang and Mao.

Finally, we analyze a scalar recursive accounting model that charges each page separately at normalized degree proportions, allowing changing active sets, pooled or integral tilts, and arbitrary finite-Gram-positive remainders. Within this model, every valid diagonal rate satisfies $F(1,\dots,1) \ge r\log r - (2^{36}+2^{15})\log r$, precluding a saving proportional to $rk$. For a single balanced ordinary-entropy projection at $p_i = 1/r$ with $r \ge 2^{36}$, the optimal local saving lies between $2^{-36}/(r^2 \log^4 r)$ and $2^{48}/r^2$. This obstruction is conditional on the accounting model and yields no lower bound on Ramsey numbers. We assert no effective threshold for $k$, no optimality, and no uniform bound of the form $(cr)^{rk}$ with $c \lt 1$. All finite inequalities are checked in exact integer and rational arithmetic by two independent standard-library Python verifiers sharing no computational code.

## 1. Introduction

For positive integers $a_1, \dots, a_r$, let $R(a_1, \dots, a_r)$ denote the least positive integer $N$ such that every $r$-edge-coloring of the complete graph $K_N$ contains a monochromatic clique $K_{a_i}$ in color $i$ for some $i \in \lbrace 1, \dots, r\rbrace$. In the diagonal case $a_1 = \dots = a_r = k$, we write $R_r(k) = R(k, \dots, k)$. An $r$-edge-colored complete graph is said to *avoid* $(a_1, \dots, a_r)$ if it contains no monochromatic $K_{a_i}$ in color $i$ for any $i$. Thus $R(a_1, \dots, a_r)$ is one more than the maximum order of an avoiding graph. Because a single vertex already forms a monochromatic $K_1$ in every color, we have $R(1, a_2, \dots, a_r) = 1$, and because avoiding a $K_2$ in color $1$ forbids all edges of color $1$, we have $R(2, a_2, \dots, a_r) = R(a_2, \dots, a_r)$. Throughout this paper, all logarithms are natural.

The classical neighborhood recursion of Erdős and Szekeres [10] shows that

$$
R(a_1, \dots, a_r) \le \frac{\bigl(\sum_{i=1}^r (a_i - 1)\bigr)!}{\prod_{i=1}^r (a_i - 1)!}, \qquad R_r(k) \le r^{r(k-1)} \lt r^{rk}, \tag{1.1}
$$

giving baseline exponential bases $27$, $256$, and $3125$ for $r = 3, 4, 5$, and asymptotic logarithmic rate $r \log r$ per unit increase in $k$. On the lower-bound side, Erdős [8] proved $R_2(k) \gt 2^{k/2}$ probabilistically, Greenwood and Gleason [14] initiated explicit multicolor constructions, Abbott [1] and Lefmann [19] established recursive lower bounds, and exponential improvements for $r \ge 3$ were obtained more recently by Conlon and Ferber [6], Wigderson [25], and Sawin [22]. On the upper-bound side, Campos, Griffiths, Morris, and Sahasrabudhe [3] achieved the first exponential improvement over $4^k$ for $R_2(k)$, Gupta, Ndiaye, Norin, and Wei [16] simplified and optimized the two-color constant, and Balister, Bollobás, Campos, Griffiths, Hurley, Morris, Sahasrabudhe, and Tiba [2] proved the first exponential saving over $r^{rk}$ for every fixed $r \ge 3$.

In this paper, we establish three families of results for multicolor diagonal Ramsey numbers. First, we prove explicit computer-assisted exponential upper bounds for $r \in \lbrace 3, 4, 5\rbrace$ by combining simultaneous common-neighborhood walk estimates, a bootstrapped one-fixed-color profile, a $95$-stage hierarchy of asymmetric column weights and page slopes, and pointwise certificates for Schur-positive polynomials of degrees $7$, $9$, and $18$. Second, we give two self-contained analytic upper bounds for general fixed palettes, one for $r \ge 2^{36}$ and one for all $r \ge 2$. Third, we analyze a scalar recursive accounting model for page-by-page walk estimates and prove conditional lower bounds on the rates achievable within that model, clarifying what this proof architecture can and cannot deliver.

### 1.1. Main results

Our first main theorem gives explicit exponential upper bounds for three, four, and five colors. All terminating decimals appearing in the statement are exact rational numbers, and all finite inequalities underlying the proof are verified in exact integer and rational arithmetic as described in Section 8.

**Theorem 1.1.** For each $r \in \lbrace 3, 4, 5\rbrace$, define the exact rational constants $(H_r, \gamma_r, b_r)$ by

$$
\begin{aligned}(H_3, \gamma_3, b_3) &= \Bigl(\frac{29539}{10000},\thinspace \frac{295391}{100000},\thinspace \frac{1919}{100}\Bigr) = (2.9539,\thinspace 2.95391,\thinspace 19.19), \\ (H_4, \gamma_4, b_4) &= \Bigl(\frac{5219339}{1000000},\thinspace \frac{521934}{100000},\thinspace \frac{9241}{50}\Bigr) = (5.219339,\thinspace 5.21934,\thinspace 184.82), \\ (H_5, \gamma_5, b_5) &= \Bigl(\frac{1963}{250},\thinspace \frac{785201}{100000},\thinspace 2571\Bigr) = (7.852,\thinspace 7.85201,\thinspace 2571).\end{aligned}
$$

Then for every positive integer $k$,

$$
\log R_r(k) \le H_r k + O(1), \tag{1.2}
$$

where the implied additive constant depends only on $r$. Moreover, $H_r \lt \gamma_r \lt \log b_r$, and consequently

$$
R_r(k) \le e^{\gamma_r k} \lt b_r^k
$$

for all sufficiently large integers $k$ depending on $r$.

Theorem 1.1 is proved in Section 4 as a consequence of Theorem 4.5, using the walk estimates of Section 2, the lower-level profiles of Section 3, and the polynomial certificates of Section 5. The constants of Theorem 1.1 are summarized alongside the Erdős–Szekeres baseline $r^r$ and the lowest explicit comparison bases located in public December 2026 preprints in Table 1. For context within our own paper, the standalone three-color diagonal calculation summarized in Remark 4.6 yields base $197/10 = 19.7$, while the four-level retained profile hierarchy of Theorem 3.2 alone yields bases $2387/10 = 238.7$ for $r = 4$ and $3083$ for $r = 5$.

| $r$ | $H_r$ | $\gamma_r$ | $b_r$ | $r^r$ | Reported comparison |
| --- | --- | --- | --- | --- | --- |
| $3$ | $29539/10000$ | $295391/100000$ | $1919/100$ ($19.19$) | $27$ | $19.96$ [7] |
| $4$ | $5219339/1000000$ | $521934/100000$ | $9241/50$ ($184.82$) | $256$ | $229.25$ [7] |
| $5$ | $1963/250$ | $785201/100000$ | $2571$ | $3125$ | $3088.12$ [21] |

**Table 1.** Exact rational bounds of Theorem 1.1 for $r \in \lbrace 3, 4, 5\rbrace$, compared with the Erdős–Szekeres base $r^r$ and unrefereed reported December 2026 preprint bases. Every bound asserts $R_r(k) \le e^{\gamma_r k} \lt b_r^k$ for all sufficiently large $k$ depending on $r$.

Our second main theorem collects two self-contained analytic bounds for general fixed palette sizes $r$. Part (a) applies the simultaneous-column walk estimate of Section 2 to an explicit product polynomial with geometrically spaced roots on a minimal violating target vector; part (b) uses a self-contained factorial comparison and elementary moment test valid for every $r \ge 2$.

**Theorem 1.2.** The following upper bounds hold for fixed palette sizes.

- (a) For every fixed integer $r \ge 2^{36}$,

  $$
  \limsup_{k \to \infty} \frac{\log R_r(k)}{k} \le r \log r - \frac{2^{-27}}{(\log r)^2}. \tag{1.3}
  $$

  In particular, for all sufficiently large $k$ depending on $r$,

  $$
  R_r(k) \le \exp\left(\left(r \log r - \frac{2^{-28}}{(\log r)^2}\right) k\right).
  $$

  Moreover, setting $m = 2^{30} r^3$ and $L_r = \sum_{j=m}^{rm-1} 1/j$, the rational exponent $\gamma_r = r L_r - 2^{-28}/L_r^2 \in {\mathbb{Q}}$ satisfies

  $$
  r \log r - \frac{2^{-28}}{(\log r)^2} \lt \gamma_r \lt r \log r - \frac{2^{-29}}{(\log r)^2} \tag{1.4}
  $$

  and $R_r(k) \le e^{\gamma_r k}$ for all sufficiently large $k$ depending on $r$.

- (b) For every fixed integer $r \ge 2$ and all sufficiently large $k$ depending on $r$, writing $K = k - 1$,

  $$
  R_r(k) \le \frac{(rK)!}{(K!)^r} \exp\left(-\frac{K}{40000000 r}\right) \le \exp\left(\left(r \log r - \frac{1}{40000000 r}\right) k\right). \tag{1.5}
  $$

  Moreover, setting $n_r = 80000000 r^2$, the rational exponent $\tilde{\gamma}_r = r \sum_{j=n_r}^{r n_r - 1} 1/j - 1/(40000000 r) \in {\mathbb{Q}}$ satisfies $r \log r - 1/(40000000 r) \lt \tilde{\gamma}_r \lt r \log r - 1/(80000000 r)$ and $R_r(k) \le e^{\tilde{\gamma}_r k}$ for all sufficiently large $k$ depending on $r$.

Theorem 1.2 is proved in Section 6 (Theorems 6.2 and 6.4). Where more than one estimate applies, one takes the smaller exponent. Both general bounds are asymptotically weaker as $r \to \infty$ than the saving of order $c k \log r$, corresponding to $R_r(k) \le r^{(r-c)k}$ for an absolute constant $c \gt 0$, reported in the December 2026 revision of Yang and Mao [26]. In particular, neither part establishes a uniform bound $R_r(k) \le (cr)^{rk}$ with an absolute constant $c \lt 1$.

Our third main theorem examines the limits of the scalar recursive accounting framework behind our fixed-color and large-palette proofs. In Section 7 (Definition 7.1), we normalize clique targets by $k$ to form states $x \in [0,1]^r$, with surviving palette $S_+(x) = \lbrace i \in \lbrace 1, \dots, r\rbrace : x_i \gt 0\rbrace$, coordinate sum $n = \sum_{i \in S_+(x)} x_i$, proportions $p_i = x_i/n$, and ordinary entropy $E(x) = \sum_{i \in S_+(x)} x_i \log(1/p_i)$ (taking $E(0) = 0$). A lower semicontinuous function $F : [0,1]^r \to [0,\infty)$ is admissible in this model if at every state $x$ with $\lvert S_+(x) \rvert \ge 2$ one of three rules holds: $F(x) \ge E(x)$, a single-color neighborhood step bounds the directional drop of $F$ by $\log(1/p_i)$, or a scalar page-accounting step holds at the proportions $p_i$ using a price certificate from a broad class $\mathcal{C}_{B2}$. This class permits changing active subsets, pooled tilts or nonnegative Borel-measure integral responses, and arbitrary remainders $P$ with nonnegative expectation over every finite family of Gram matrices on a common index set. As shown in Section 7, the polynomial-remainder certificate class $\mathcal{C}_{\mathrm{multi}}$ used in Theorem 2.5 satisfies the strict inclusion $\mathcal{C}_{\mathrm{multi}} \subsetneq \mathcal{C}_{B2}$.

For a single application at the exact balanced diagonal input $x = (1, \dots, 1)$ with $p_i = 1/r$ and ordinary entropy $E$ on every residual page, we associate to any certificate $c$ with active weights $J_i \ge 0$ (sum $S = \sum_{i=1}^r J_i$) and pivot prices $u_i$ its local saving

$$
\mathop{\mathrm{Sav}}\nolimits (c) = r \log r - \frac{1}{1 + S} \sup_{d \in [0,1]^r} \sum_{i=1}^r \bigl(u_i d_i + J_i E(x - d_i e_i)\bigr), \tag{1.6}
$$

where $e_i$ denotes the $i$-th standard basis vector.

**Theorem 1.3.** The following conditional obstructions hold for the scalar recursive accounting model of Definition 7.1.

- (a) For every integer $r \ge 2$ and every admissible lower semicontinuous function $F : [0,1]^r \to [0,\infty)$,

  $$
  F(x) \ge E(x) - 2^{36} \log r - 2^{14} \log\Bigl(1 + \sum_{i=1}^r x_i\Bigr) \qquad (x \in [0,1]^r). \tag{1.7}
  $$

  In particular, at the diagonal $x = (1, \dots, 1)$,

  $$
  F(1, \dots, 1) \ge r \log r - (2^{36} + 2^{15}) \log r.
  $$

- (b) For every integer $r \ge 2^{36}$, the supremum local saving (1.6) at the balanced input $x = (1, \dots, 1)$ with $p_i = 1/r$ and ordinary entropy pages satisfies

  $$
  \frac{2^{-36}}{r^2 \log^4 r} \le \sup_{c \in \mathcal{C}_{\mathrm{multi}}} \mathop{\mathrm{Sav}}\nolimits (c) \le \sup_{c \in \mathcal{C}_{B2}} \mathop{\mathrm{Sav}}\nolimits (c) \le \frac{2^{48}}{r^2}. \tag{1.8}
  $$

Theorem 1.3 combines Proposition 6.3 (Section 6) with Theorems 7.6 and 7.7 (Section 7). Part (a) precludes a saving proportional to $rk$ inside this scalar accounting model; for $2 \le r \le 2^{36}$ the diagonal bound is nonpositive and hence vacuous, and the explicit constants are chosen for simplicity rather than sharpness. Part (b) brackets the single-projection balanced saving across both nested certificate classes $\mathcal{C}_{\mathrm{multi}} \subsetneq \mathcal{C}_{B2}$ up to logarithmic factors in $r$; in addition, a direct calculation in Section 7 shows $\mathop{\mathrm{Sav}}\nolimits (c) \lt 1$ for every $r \ge 2$ and every $c \in \mathcal{C}_{B2}$.

We emphasize that Theorem 1.3 is strictly conditional on the specified accounting rules and yields *no unconditional lower bound on Ramsey numbers*. Arguments that exploit which pivot counts are jointly attainable, track intersections across different color pages, stop on a changing boundary during a walk, or vary weights along a single walk fall outside Definition 7.1 and are not constrained by Theorem 1.3; see Remark 7.9.

As a direct counting consequence of Theorem 1.1, we record the induced asymptotic lower bound on three-color clique density. For integers $n \ge t \ge 2$, let $m_t(n)$ be the minimum fraction of monochromatic $t$-element subsets over all $3$-edge-colorings of $K_n$. Given any $3$-edge-coloring of $K_{n+1}$, a uniformly random $n$-element subset has expected monochromatic $t$-subset fraction equal to the fraction in $K_{n+1}$ by symmetry, while each $n$-element subset has fraction at least $m_t(n)$. Taking the minimum over all colorings yields $m_t(n+1) \ge m_t(n)$. Since $m_t(n) \le 1$, the limit $c_{t;3} = \lim_{n \to \infty} m_t(n) = \sup_{n \ge t} m_t(n)$ exists.

**Corollary 1.4.** For all sufficiently large integers $t$, the asymptotic three-color clique multiplicity constant $c_{t;3}$ satisfies

$$
c_{t;3} \ge t! \exp\left(-\frac{295391}{100000}\thinspace t^2\right) \gt t! \left(\frac{100}{1919}\right)^{t^2}. \tag{1.9}
$$

*Proof.* Set $M = R_3(t)$ and let $n \ge M$. Consider any $3$-edge-coloring of $K_n$, and let $m$ be its number of monochromatic $t$-element subsets. We count pairs $(S, W)$ with $S \subseteq W \subseteq V(K_n)$, $\lvert S \rvert = t$, $\lvert W \rvert = M$, and $S$ monochromatic. Each monochromatic $t$-subset lies in $\binom{n-t}{M-t}$ subsets of size $M$, whereas by the definition of $M = R_3(t)$ every $M$-subset contains at least one monochromatic $t$-subset. Double counting therefore yields

$$
m \binom{n-t}{M-t} \ge \binom{n}{M}.
$$

Dividing both sides by $\binom{n}{t} \binom{n-t}{M-t}$ and simplifying the factorials yields

$$
\frac{m}{\binom{n}{t}} \ge \binom{M}{t}^{-1} \ge t! M^{-t}, \tag{1.10}
$$

where the second inequality uses $\binom{M}{t} = M(M-1)\cdots(M-t+1)/t! \le M^t/t!$. Equivalently, exposing the first $M$ vertices of a uniformly random ordering of $V(K_n)$ without replacement gives probability $1$ to the union of the $\binom{M}{t}$ events that a given $t$-tuple of those positions is monochromatic, and a union bound recovers (1.10). Minimizing over all $3$-colorings of $K_n$ and letting $n \to \infty$ gives $c_{t;3} \ge t! R_3(t)^{-t}$. For all sufficiently large $t$, Theorem 1.1 supplies $R_3(t) \le \exp\bigl(\frac{295391}{100000} t\bigr) \lt (1919/100)^t$, and raising to the $-t$ power yields (1.9). ∎

Analogous density bounds follow directly from Theorem 1.1 for $r = 4$ and $r = 5$. We stress that Corollary 1.4 is the standard elementary consequence of an upper bound on $R_3(t)$ and makes no Ramsey multiplicity record or improvement over specialized multiplicity methods. In particular, its lower bound decays like $\exp(-2.95391\thinspace t^2)$, far below the uniform random $3$-coloring upper bound $3^{1 - \binom{t}{2}} = \exp(-(\frac{1}{2} \log 3 + o(1)) t^2)$ (where $\frac{1}{2}\log 3 \lt 0.55$), and the specialized theory of Ramsey multiplicity for cliques follows a distinct line of investigation [5, 9, 12, 13, 24].

### 1.2. Exact boundary faces and the one-vertex recurrence

Before describing our interior walk estimates, it is helpful to record why exact lower-dimensional face bounds alone cannot reduce the exponential base $r^r$ when combined only with the classical one-vertex neighborhood recursion. Fix an integer $r \ge 3$ and consider target vectors $a = (a_1, \dots, a_r) \in {\mathbb{Z}}_{\ge 2}^r$. In any $r$-coloring of $K_N$ avoiding $a$ with all $a_i \ge 3$, fixing a vertex $v$, each color neighborhood $N_i(v)$ avoids $a - e_i$ and therefore satisfies $\lvert N_i(v) \rvert \le R(a - e_i) - 1$. Summing over the $r$ colors gives $N = 1 + \sum_{i=1}^r \lvert N_i(v) \rvert \le \sum_{i=1}^r R(a - e_i) - (r - 1)$, so the Ramsey numbers obey the shifted additive inequality $R(a) \le \sum_{i=1}^r R(a - e_i) - (r - 2)$.

Define $U : {\mathbb{Z}}_{\ge 2}^r \to {\mathbb{Z}}$ by setting $U(a) = R(a)$ on the boundary faces $\min_i a_i = 2$ (where $R(2, a_2, \dots, a_r) = R(a_2, \dots, a_r)$ and symmetrically for the other coordinates) and applying the exact shifted recurrence

$$
U(a) = \sum_{i=1}^r U(a - e_i) - (r - 2) \qquad (a \in {\mathbb{Z}}_{\ge 3}^r) \tag{1.11}
$$

in the interior. By induction on $\sum_{i=1}^r a_i$, we have $R(a) \le U(a)$ throughout ${\mathbb{Z}}_{\ge 2}^r$. The next proposition shows that even with exact $(r-1)$-color Ramsey numbers supplied on every face, the diagonal exponential base of $U$ remains $r^r$.

**Proposition 1.5.** For every fixed integer $r \ge 3$, the function $U : {\mathbb{Z}}_{\ge 2}^r \to {\mathbb{Z}}$ defined by $U(a) = R(a)$ when $\min_i a_i = 2$ and by (1.11) for $a \in {\mathbb{Z}}_{\ge 3}^r$ satisfies

$$
\lim_{k \to \infty} U(k, \dots, k)^{1/k} = r^r.
$$

In particular, for $r = 3$, $\lim_{k \to \infty} U(k, k, k)^{1/k} = 27$.

*Proof.* We first prove the upper bound. For $a \in {\mathbb{Z}}_{\ge 2}^r$, define the multinomial

$$
M_r(a_1, \dots, a_r) = \frac{\bigl(\sum_{i=1}^r (a_i - 1)\bigr)!}{\prod_{i=1}^r (a_i - 1)!}.
$$

Setting $n_i = a_i - 1 \ge 1$ and $N = \sum_{i=1}^r n_i$, we have

$$
\sum_{i=1}^r M_r(a - e_i) = \frac{(N - 1)!}{\prod_{j=1}^r n_j!} \sum_{i=1}^r n_i = M_r(a),
$$

so $M_r$ obeys the pure additive recurrence without subtraction on ${\mathbb{Z}}_{\ge 3}^r$. On the boundary face $a_1 = 2$ (where $n_1 = 1$), the $(r-1)$-color Erdős–Szekeres bound (1.1) gives $R(a_2, \dots, a_r) \le M_{r-1}(a_2, \dots, a_r)$, and therefore

$$
\begin{aligned} M_r(2, a_2, \dots, a_r) &= \Bigl(1 + \sum_{j=2}^r (a_j - 1)\Bigr) M_{r-1}(a_2, \dots, a_r) \\ &\ge M_{r-1}(a_2, \dots, a_r) \ge R(a_2, \dots, a_r) = U(2, a_2, \dots, a_r). \end{aligned} \tag{1.12}
$$

By coordinate symmetry, $U(a) \le M_r(a)$ holds on every boundary face $\min_i a_i = 2$. Since $U(a) \le \sum_{i=1}^r U(a - e_i)$ on ${\mathbb{Z}}_{\ge 3}^r$ (as $r - 2 \ge 1$), induction on $\sum_{i=1}^r a_i$ shows that $U(a) \le M_r(a)$ for all $a \in {\mathbb{Z}}_{\ge 2}^r$. At the diagonal $a = (k, \dots, k)$, the balanced multinomial is a single term in the multinomial expansion of $(1 + \dots + 1)^{r(k-1)}$, so

$$
U(k, \dots, k) \le \frac{(r(k-1))!}{((k-1)!)^r} \le r^{r(k-1)},
$$

giving $\limsup_{k \to \infty} U(k, \dots, k)^{1/k} \le r^r$.

For the lower bound, define $Z(a) = U(a) - (r-2)/(r-1)$ for $a \in {\mathbb{Z}}_{\ge 2}^r$. For every interior point $a \in {\mathbb{Z}}_{\ge 3}^r$, substituting $U = Z + (r-2)/(r-1)$ into (1.11) cancels the constant shift and yields the pure sum recurrence

$$
Z(a) = \sum_{i=1}^r Z(a - e_i).
$$

On every boundary face (where all coordinates are at least $2$ and at least one equals $2$), a one-vertex graph has no edges and avoids every target of order at least $2$, so $U(a) = R(a) \ge 2 \gt (r-2)/(r-1)$ and thus $Z(a) \gt 1 \gt 0$. By induction on $\sum_{i=1}^r a_i$, we have $Z(a) \gt 0$ for all $a \in {\mathbb{Z}}_{\ge 2}^r$, and in particular $Z(3, \dots, 3) \gt 0$.

Fix an integer $k \ge 3$ and expand $Z(k, \dots, k)$ repeatedly by the pure sum recurrence, stopping each branch as soon as it reaches either a boundary face ($\min_i a_i = 2$) or the interior point $(3, \dots, 3)$. Every word of length $r(k-3)$ over $\lbrace 1, \dots, r\rbrace$ containing $k-3$ copies of each letter corresponds to a unique sequence of single-coordinate decrements from $(k, \dots, k)$ to $(3, \dots, 3)$. Along every proper prefix of such a balanced word, each coordinate has been decremented at most $k-3$ times, so every coordinate remains at least $3$ (avoiding all boundary faces) while the sum of coordinates stays strictly larger than $3r$ (avoiding early arrival at $(3, \dots, 3)$). Because every stopped leaf of the recursion tree has strictly positive $Z$-value, discarding all leaves except $(3, \dots, 3)$ yields

$$
U(k, \dots, k) \gt Z(k, \dots, k) \ge \frac{(r(k-3))!}{((k-3)!)^r} Z(3, \dots, 3).
$$

Put $N = r(k-3)$. Among all nonnegative integer $r$-tuples $(n_1, \dots, n_r)$ summing to $N$, the multinomial $N! / \prod_{i=1}^r n_i!$ attains its maximum at $(k-3, \dots, k-3)$: whenever $n_i \ge n_j + 2$, replacing $(n_i, n_j)$ by $(n_i - 1, n_j + 1)$ multiplies the multinomial by $n_i/(n_j + 1) \gt 1$. The sum of all multinomials of total order $N$ equals $r^N = r^{r(k-3)}$, while the number of nonnegative integer $r$-tuples summing to $N$ satisfies

$$
\binom{N + r - 1}{r - 1} = \prod_{j=1}^{r-1} \frac{N + j}{j} \le (N + 1)^{r-1} = (r(k-3) + 1)^{r-1} \lt (rk)^{r-1}, \tag{1.13}
$$

using $r \ge 3$ and $k \ge 3$. Since the maximum multinomial is at least the average $r^{r(k-3)}/\binom{N + r - 1}{r - 1}$, it follows that

$$
U(k, \dots, k) \gt \frac{r^{r(k-3)}}{(rk)^{r-1}} Z(3, \dots, 3).
$$

Taking $k$-th roots and letting $k \to \infty$ gives $\liminf_{k \to \infty} U(k, \dots, k)^{1/k} \ge r^r$, completing the proof. ∎

Proposition 1.5 applies strictly to the shifted additive recurrence $U$ and supplies no lower bound on the actual Ramsey numbers $R_r(k)$. It illustrates why improvements in the interior of the target lattice are necessary: stepping into a union of several colors certifies an edge outside color $1$ without specifying which target drops, whereas the variational walk estimates in Section 2 allocate pivot charges so that every accepted step decreases an individual color target, with simultaneous common neighborhoods controlling several colors at once.

### 1.3. Related work and attribution

Following the two-color book algorithm of Campos, Griffiths, Morris, and Sahasrabudhe [3] and its optimization by Gupta, Ndiaye, Norin, and Wei [16], Balister, Bollobás, Campos, Griffiths, Hurley, Morris, Sahasrabudhe, and Tiba [2] established the first exponential saving over $r^{rk}$ for every fixed $r \ge 3$. In 2026, several preprints and public notes sharpened multicolor and two-color upper bounds along closely related lines. We distinguish below between peer-reviewed publications and unrefereed 2026 preprints; all numerical claims quoted from unrefereed preprints are reported claims as of December 2026, and we do not formally replay or certify external manuscripts.

For general fixed palettes, Yang and Mao [26] posted an August 2026 preprint obtaining a saving of order $k/(r^2 \log^4(2r))$, and Jo [17] reported a saving of order $k/(r \log^2(2r))$ via off-diagonal estimates. In their December 2026 revision [26], Yang and Mao reported $R_r(k) \le r^{(r-c)k}$ for an absolute constant $c \gt 0$ and sufficiently large $k$ depending on $r$, giving a saving of order $c k \log r$. Both parts of Theorem 1.2 have weaker dependence on $r$ than that December 2026 revision, although part (a) improves in $r$-dependence over part (b) and over the August 2026 rate.

For explicit fixed-color bases and weighted descent methods, Kim and Liu [18] developed a weighted book induction reporting eventual bases $24.24$ for $r = 3$ and $249.23$ for $r = 4$. An unrefereed public note by luca43-codex [20] reported bases $24.10$, $244.5$, and $3115$ for $r = 3, 4, 5$. For three colors, an unrefereed Hexagon preprint and Lean 4 formalization by Tanaka [23] reported $R_3(k) \le \lfloor (118/5)^k \rfloor = \lfloor 23.6^k \rfloor$ using Hölder splitting of non-book colors, simultaneous neighborhoods, partial tilts, and a Schur-positive polynomial test. Another unrefereed Hexagon preprint and Lean 4 formalization by Fakhry [11] reported an eventual three-color base of $23.501$ via variable-weight descent and uniform unequal-target estimates. Two further unrefereed deposits are dated 22 and 23 December 2026. Mouhib [21] reported bases $23.0204$, $236.3960$, and $3088.12$ for $r = 3, 4, 5$ using simultaneous subset overlaps, and Demin [7] reported bases $19.96$ and $229.25$ for $r = 3, 4$ using a simultaneous weighted book argument. The proofs below do not rely on either deposit. In the adjacent two-color setting, Chen, Fan, and Wang [4] studied improved diagonal bounds and Grenfell [15] introduced pooled prices in the two-color descent together with a Lean 4 formalization; we make no new two-color claim in this paper.

Our proofs draw directly on ideas from these precedents. The weighted book induction framework follows [18, 20], while simultaneous common neighborhoods, variational support and price control, and pointwise Schur-positive polynomial certificates follow the line of work in [15, 23]. On top of those walk estimates, our fixed-color argument introduces a self-bounding bootstrapped one-fixed-color profile (Section 3), a $95$-stage acyclic hierarchy with asymmetric column weights, separate page slopes, and slope-changing stage joins (Section 4), and pointwise degree-$7$, degree-$9$, and degree-$18$ polynomial certificates covering up to five simultaneous columns (Section 5). Although our exploratory searches examined pooled tilts, no pooled-tilt improvement is relied upon in the fixed-color or general-palette upper bounds; every polynomial certificate uses single exponential responses with a common buffer, whereas the conditional obstruction in Section 7 allows pooled and integral responses. For general palettes, Section 6 adapts the minimal-counterexample and factorial-comparison viewpoint of [26], replacing conditional cumulant machinery by an explicit product polynomial (for $r \ge 2^{36}$) and an elementary moment test (for all $r \ge 2$). All mathematical ingredients required to prove Theorems 1.1–1.3 are established completely within this paper from elementary real analysis, finite-dimensional linear algebra, and counting. No claim is made of historical priority, peer-reviewed status, or external acceptance.

### 1.4. Scope, organization, and methodology

The remainder of the paper is organized as follows.

- Section 2 proves the elementary properties of the binary divergence $D(p,t)$ (Lemma 2.1), the one-column variational walk estimate (Theorem 2.2), and the simultaneous-column variational walk estimate (Theorem 2.5).

- Section 3 proves the elementary neighborhood entropy bound (Lemma 3.1), the four-level retained piecewise-affine profile hierarchy (Theorem 3.2), and the bootstrapped one-fixed-color profile via a uniform contraction on graphs of bounded order (Theorem 3.5).

- Section 4 constructs the $95$-stage stacked hierarchy ($59$ two-fixed-color supports, $25$ three-fixed-color supports, $8$ four-fixed-color supports, and $3$ diagonal stages, with $2576$ total leaves across the ordered-simplex density covers and $117$, $78$, and $34$ leaves on the three diagonal stages), proves Theorem 4.5, and completes the proof of Theorem 1.1. Remark 4.6 summarizes the retained standalone three-color calculation giving base $19.7$.

- Section 5 establishes the pointwise Schur-positive polynomial inequalities used in Section 4, covering two columns at degree $18$ (Proposition 5.3), the general symmetric-polynomial reduction to two dimensions (Lemma 5.4), three columns at degree $7$ (Proposition 5.6), four and five columns at degree $7$ (Proposition 5.7), and lower-tilt degree-$9$ profiles for four and five columns (Proposition 5.8).

- Section 6 proves Theorem 1.2 via Theorems 6.2 and 6.4, and proves the balanced single-projection lower bound (Proposition 6.3).

- Section 7 specifies the scalar recursive accounting model (Definition 7.1) and proves Theorems 7.6 and 7.7, completing Theorem 1.3.

- Section 8 proves the directed rational enclosures for transcendental functions (Propositions 8.1 and 8.2) and documents the two independent exact-arithmetic verification implementations, witness data, negative controls, and reproducibility protocol (Table 5).

To avoid misinterpretation, we summarize the exact boundaries of our claims:

- 1. None of our asymptotic theorems yields an effective starting threshold for $k$.

- 2. No global optimality is asserted for any constant, profile, polynomial, or obstruction bound.

- 3. No uniform bound $R_r(k) \le (cr)^{rk}$ with an absolute constant $c \lt 1$ is established here.

- 4. No claim of priority, peer review, or external acceptance is made.

- 5. The obstructions in Theorem 1.3 and Proposition 1.5 are conditional on their stated accounting rules and recurrences; neither implies any lower bound on Ramsey numbers.

- 6. Only the exact certified constants of Theorem 1.1 (and the retained baseline constants $19.7$, $238.7$, and $3083$ noted for context) are claimed for fixed palettes; no new two-color bound and no sharper fixed-color bases are asserted.

- 7. The verification software described in Section 8 certifies the finite exact rational inequalities entering our proofs; it does not formalize the analytic arguments in a proof assistant, and replay depends neither on the floating-point search that produced candidate witnesses nor on external references.

In the interest of methodological transparency, we note that large language models (GPT-6.3 Astra Pro, Gemini, and Claude) assisted in exploring candidate witness parameters, drafting proof exposition, and conducting independent checks of the analytic steps and exact-arithmetic verifiers. All mathematical claims remain the responsibility of the author. Section 8.5 gives the full statement; in particular, the analytic proofs have not yet been checked line by line by a human mathematician. Every analytic argument is presented in full in Sections 2–7, and every finite numerical inequality is independently certified in exact integer and rational arithmetic by two code-disjoint standard-library implementations as detailed in Section 8.

## 2. One-column and simultaneous-column walk estimates

This section establishes the two variational walk estimates that drive all upper bounds in the paper: a one-column estimate with an arbitrary number of alternative colors, and a simultaneous-column estimate governed by finite exponential sums and a nonnegative-coefficient polynomial. Throughout the section, all logarithms are natural, and we adopt the convention $0 \log 0 = 0$. For a positive integer $r$, we write $[r] = \lbrace 1,\dots,r\rbrace$. Given a finite simple complete graph on a vertex set $W$ with an $r$-coloring of its edges and any vertex $v \in W$, we write $N_c(v)$ for the open neighborhood of $v$ in color $c \in [r]$; in particular, $v \notin N_c(v)$. For a finite nonempty set $S$, we denote by $\Delta(S)$ the compact simplex of probability vectors on $S$, and we write $\mu(f) = {\mathbb{E}}_\mu[f] = \sum_{x \in S} \mu(x) f(x)$ for the expectation of a function $f$ under a probability measure $\mu$ on $S$.

We begin with the relative-entropy cost function associated with an affine tilt of a Bernoulli distribution. For $p \in (0,1)$ and a real tilt parameter $t$ in the admissible interval $[-p/(1-p), 1]$, we define

$$
D(p,t) := p\Bigl(1 - t + \frac{t}{p}\Bigr)\log\Bigl(1 - t + \frac{t}{p}\Bigr) + (1-p)(1-t)\log(1-t), \tag{2.1}
$$

and we extend $D$ to $p = 1$ by setting $D(1,t) := 0$ for all $t \le 1$. Note that $p(1 - t + t/p) = p + (1-p)t$, so setting $q_\ast := p + (1-p)t$ expresses $D(p,t)$ equivalently as the binary relative entropy

$$
D(p,t) = q_\ast \log\frac{q_\ast }{p} + (1-q_\ast )\log\frac{1-q_\ast }{1-p}. \tag{2.2}
$$

The following lemma collects the properties of $D(p,t)$ used in this section and later sections.

**Lemma 2.1.** Let $p \in (0,1]$ and let $t \in {\mathbb{R}}$ satisfy $-p/(1-p) \le t \le 1$ (understood as $t \le 1$ when $p = 1$). The function $D(p,t)$ defined in (2.1) has the following properties.

- 1. For $p \in (0,1)$, both tilt factors $1 - t + t/p$ and $1 - t$ are nonnegative with $p$-weighted mean $1$, and $D(p,t) \ge 0$, with equality if and only if $t = 0$. Moreover, for every fixed $t \le 1$, $\lim_{m \to 1^-} D(m,t) = 0 = D(1,t)$.

- 2. If $0 \lt p \le m \le 1$ and $-p/(1-p) \le t \le 1$, then $D(m,t) \le D(p,t)$.

- 3. For every fixed $t \le 1$, the map $p \mapsto D(p,t)$ is convex on the admissible domain $\lbrace p \in (0,1] : -p/(1-p) \le t\rbrace$.

- 4. For every $p \in (0,1)$ and $-p/(1-p) \le t \le 1$, we have the quadratic upper bound

  $$
  D(p,t) \le \frac{t^2(1-p)}{p}. \tag{2.3}
  $$

*Proof.* For (1), assume $p \in (0,1)$ and $-p/(1-p) \le t \le 1$. Then $1 - t \ge 0$ and $1 - t + t/p = 1 + t(1-p)/p \ge 0$, with $p(1-t+t/p) + (1-p)(1-t) = 1$. The function $\phi(x) = x\log x$ is continuous and strictly convex on $[0,\infty)$ under the convention $0\log 0 = 0$. Jensen's inequality therefore gives $D(p,t) = p\phi(1-t+t/p) + (1-p)\phi(1-t) \ge \phi(1) = 0$. Since $p, 1-p \gt 0$, equality holds if and only if $1-t+t/p = 1-t$, which is equivalent to $t = 0$. For fixed $t \le 1$ and $m \in (0,1)$ close enough to $1$ that $-m/(1-m) \le t$, we have $m(1-t+t/m) \to 1$, $1-t+t/m \to 1$, and $(1-m)(1-t)\log(1-t) \to 0$ as $m \to 1^-$ (including at $t = 1$, where $D(m,1) = -\log m \to 0$). Thus $\lim_{m \to 1^-} D(m,t) = 0 = D(1,t)$.

For (2), let $0 \lt p \le m \le 1$ and $-p/(1-p) \le t \le 1$. Notice that $-m/(1-m) \le -p/(1-p) \le t$ (when $m \lt 1$), so $D(m,t)$ is well defined. Let $U$ be uniformly distributed on $[0,1]$, set $W := p^{-1}{\mathbf{1}}_{[0,p]}(U)$, and let $\mathcal{F} := \sigma({\mathbf{1}}_{[0,m]}(U))$, which is the trivial $\sigma$-algebra when $m = 1$. Then ${\mathbb{E}}[W \mid \mathcal{F}] = m^{-1}{\mathbf{1}}_{[0,m]}(U)$. Consider the affine tilt map $\psi(w) := 1 - t + tw$. Because $W \in \lbrace 0, 1/p\rbrace$ and ${\mathbb{E}}[W \mid \mathcal{F}] \in \lbrace 0, 1/m\rbrace$ with $1/m \le 1/p$, both $\psi(W)$ and $\psi({\mathbb{E}}[W \mid \mathcal{F}])$ take values in $[0,\infty)$, and affinity gives $\psi({\mathbb{E}}[W \mid \mathcal{F}]) = {\mathbb{E}}[\psi(W) \mid \mathcal{F}]$. Applying conditional Jensen's inequality to the continuous convex function $\phi(x) = x\log x$ on $[0,\infty)$ yields

$$
D(m,t) = {\mathbb{E}}\bigl[\phi\bigl(\psi({\mathbb{E}}[W \mid \mathcal{F}])\bigr)\bigr] \le {\mathbb{E}}\bigl[\phi(\psi(W))\bigr] = D(p,t).
$$

This argument applies uniformly at $m = 1$ and at both endpoint tilts $t = 1$ and $t = -p/(1-p)$.

For (3), fix $t \le 1$. The admissible domain $I_t := \lbrace p \in (0,1] : -p/(1-p) \le t\rbrace$ equals $(0,1]$ when $t \ge 0$ and equals $[p_0, 1]$ with $p_0 := -t/(1-t) \in (0,1)$ when $t \lt 0$. If $t = 1$, then $D(p,1) = -\log p$ on $(0,1]$, which is convex because its second derivative is $1/p^2 \gt 0$. If $t \lt 1$, then on the interior of $I_t$ both $u(p) := p + (1-p)t$ and $1 - u(p) = (1-p)(1-t)$ are strictly positive, so $D(\cdot, t)$ is twice continuously differentiable there. Differentiating (2.2) using $u'(p) = 1 - t$ yields the first derivative

$$
\frac{\partial D}{\partial p}(p,t) = (1-t)\log\Bigl(1 + \frac{t}{p(1-t)}\Bigr) - \frac{t}{p},
$$

and differentiating once more yields

$$
\frac{\partial^2 D}{\partial p^2}(p,t) = \frac{t^2}{p^2\bigl(p + (1-p)t\bigr)} \ge 0.
$$

Because $D(\cdot, t)$ is continuous up to $p = 1$ by (1), and when $t \lt 0$ it is also continuous up to $p = p_0$ (where $1 - t + t/p \to 0^+$ and $0\log 0 = 0$), convexity holds on all of $I_t$.

For (4), let $p \in (0,1)$ and $-p/(1-p) \le t \le 1$, and set $x_1 := 1 - t + t/p = 1 + t(1-p)/p \ge 0$ and $x_2 := 1 - t \ge 0$. For every $x \ge 0$, we have $x\log x \le x(x-1)$ (trivially at $x = 0$, and from $\log x \le x - 1$ for $x \gt 0$). Applying this bound to $x_1$ and $x_2$ and using $p(x_1 - 1) + (1-p)(x_2 - 1) = 0$ gives

$$
D(p,t) \le p x_1(x_1 - 1) + (1-p) x_2(x_2 - 1) = p(x_1 - 1)^2 + (1-p)(x_2 - 1)^2.
$$

Substituting $x_1 - 1 = t(1-p)/p$ and $x_2 - 1 = -t$ yields

$$
p(x_1 - 1)^2 + (1-p)(x_2 - 1)^2 = t^2\frac{(1-p)^2}{p} + t^2(1-p) = \frac{t^2(1-p)}{p},
$$

which proves (2.3). ∎

### 2.1. One-column walk estimate

The one-column walk theorem below uses the weighted book idea of Kim and Liu [18]; we derive the estimates directly in a form that allows arbitrary overlapping row and page sets and an arbitrary split into alternative colors.

**Theorem 2.2.** Let $r \ge 2$ be an integer, with color $1$ designated. Fix parameters $p, y, z \in (0,1)$, $J \gt 0$, and real prices $a$ and $b_2,\dots,b_r$ satisfying

$$
\begin{aligned} a &\gt -\log p + \frac{-\log(1-y) + y(1-z)/z}{J},\\ \mu &= \sum_{c=2}^r e^{-b_c} \lt e^{-B},\\ B &= -\log y - (1-z)(1-y) + J D(p,z). \end{aligned} \tag{2.4}
$$

Equality in either of the two strict inequalities in (2.4) is also permitted provided the other inequality remains strict. Fix $f, d \gt 0$. Then there exists a constant $C_1 \gt 0$, depending only on $r, p, y, z, J, a, (b_c)_{c=2}^r, f, d$, with the following property.

Let $X$ and $Y$ be nonempty subsets (possibly overlapping) of the vertex set of a finite $r$-edge-colored complete simple graph, and assume that at least $f\lvert X \rvert$ vertices $i \in X$ satisfy $\lvert N_1(i) \cap Y \rvert \ge (p+d)\lvert Y \rvert$. Consider finite walks starting from $(X,Y)$ in which each step chooses a pivot $v$ in the current row set and either

- in color $1$, replaces the current pair $(X_\ast , Y_\ast )$ by $(X_\ast \cap N_1(v),\thinspace Y_\ast \cap N_1(v))$; or

- in some color $c \in \lbrace 2,\dots,r\rbrace$, replaces $(X_\ast , Y_\ast )$ by $(X_\ast \cap N_c(v),\thinspace Y_\ast )$,

allowing only moves that leave both sets nonempty. Then there exists such a walk (possibly empty) with color step counts $h_1,\dots,h_r \ge 0$ and terminal page set $Y'$ satisfying

$$
\log\lvert X \rvert + J\log\lvert Y \rvert \le J a h_1 + \sum_{c=2}^r b_c h_c + J\log\lvert Y' \rvert + C_1. \tag{2.5}
$$

Before proving Theorem 2.2, we record three immediate consequences of its hypotheses. First, because $y, z \in (0,1)$, we have $-\log y \gt 1 - y \gt (1-z)(1-y)$, and Lemma 2.1 gives $D(p,z) \gt 0$; hence $B \gt z(1-y) \gt 0$, so $0 \lt \mu \le e^{-B} \lt 1$ and every alternative price satisfies $b_c \gt 0$. Likewise, $L_0 := -\log(1-y) + y(1-z)/z \gt 0$, so $a + \log p \ge L_0/J \gt 0$. Second, if the average color-$1$ edge density from $X$ to $Y$ is at least $p + 2d$, then writing $\gamma$ for the fraction of vertices $i \in X$ with $\lvert N_1(i) \cap Y \rvert \ge (p+d)\lvert Y \rvert$ and bounding all degrees above by $\lvert Y \rvert$ yields $p + 2d \le \gamma + (1-\gamma)(p+d) \le p + d + \gamma$, so $\gamma \ge d$; thus the initial degree hypothesis holds with $f = d$. Third, if the initial row set $X$ avoids monochromatic cliques of orders $k_1,\dots,k_r$, then along any walk the pivots of color $c$ form a monochromatic clique of color $c$ in $X$, forcing $h_c \le k_c - 1$. If in addition $X \cup Y$ avoids a $K_{k_1}$ in color $1$ and $Y$ avoids monochromatic cliques of orders $(k_1, \ell_2, \dots, \ell_r)$, then all $h_1$ pivots of color $1$ are distinct from $Y'$ and joined in color $1$ to every vertex of $Y'$; therefore $Y'$ avoids monochromatic cliques of orders $(k_1 - h_1, \ell_2, \dots, \ell_r)$, and nonemptiness of $Y'$ implies $k_1 - h_1 \ge 2$. Combining any bound of the form $\log\lvert Y' \rvert \le a(k_1 - h_1) + H + O(1)$ with (2.5) and $b_c \gt 0$ gives

$$
\log\lvert X \rvert + J\log\lvert Y \rvert \le J(a k_1 + H) + \sum_{c=2}^r b_c k_c + O(1).
$$

*Proof of Theorem 2.2.* We proceed in four steps: reduction to a scalar inequality, variational identities for a scale-invariant score, a pivot-and-split estimate, and a uniform large-power contradiction.

Set $w := 1/J \gt 0$ and define for $u \in (0,1)$ the quantity

$$
A_p(u) := \frac{1-u}{u}\bigl(a + w\log(1-u) + \log p\bigr).
$$

We first show that (2.4) implies the scalar criterion

$$
p e^{A_p(u)} + (1-p) e^{-p A_p(u)/(1-p)} \gt \Bigl(\frac{\mu}{u}\Bigr)^w \qquad (0 \lt u \le \mu). \tag{2.6}
$$

Let $q_\ast := p + (1-p)z \in (0,1)$, so $1 - q_\ast = (1-p)(1-z) \in (0,1)$. For every real number $A$, we divide the two summands inside the logarithm by $q_\ast$ and $1 - q_\ast$ and apply concavity of $\log$ with weights $q_\ast , 1 - q_\ast$ to obtain

$$
\log\bigl(p e^A + (1-p) e^{-pA/(1-p)}\bigr) \ge \Bigl(q_\ast - (1-q_\ast )\frac{p}{1-p}\Bigr)A - D(p,z) = z A - D(p,z),
$$

where we used (2.2) and $q_\ast - (1-q_\ast )\frac{p}{1-p} = p + (1-p)z - p(1-z) = z$. With $L_0 := -\log(1-y) + y(1-z)/z \gt 0$, define for $u \in (0,1)$ the auxiliary function

$$
g(u) := \log u + z\frac{1-u}{u}\bigl(L_0 + \log(1-u)\bigr).
$$

Differentiating gives

$$
g'(u) = \frac{(1-z)u - z\bigl(L_0 + \log(1-u)\bigr)}{u^2}.
$$

The numerator $N(u) := (1-z)u - z(L_0 + \log(1-u))$ satisfies $N'(u) = (1-z) + z/(1-u) \gt 0$ on $(0,1)$, so $N$ is strictly increasing and vanishes uniquely at $u = y$:

$$
N(y) = (1-z)y - z\Bigl(-\log(1-y) + \frac{y(1-z)}{z} + \log(1-y)\Bigr) = 0.
$$

Hence $g$ attains its unique global minimum on $(0,1)$ at $u = y$, with minimum value $g(y) = \log y + (1-z)(1-y) = -B + J D(p,z)$. By (2.4) (with at least one of the two inequalities strict), we have $J(a + \log p) \ge L_0$ and $-B \ge \log\mu$, with at least one strict. Therefore, for every $u \in (0,1)$, the lower bound on $g$ yields

$$
\log u + J z A_p(u) - J D(p,z) \ge g(u) - J D(p,z) \ge g(y) - J D(p,z) = -B \ge \log\mu,
$$

with strict inequality overall. Dividing by $J = 1/w$ yields $z A_p(u) - D(p,z) \gt w\log(\mu/u)$, and combining this with the concavity bound gives (2.6). Because $a + \log p \gt 0$, we have $A_p(u) \gt 0$ for small $u \gt 0$. If $A_p(u_\ast ) = 0$ held for some $u_\ast \in (0,\mu]$, then (2.6) at $u_\ast$ would give $1 \gt (\mu/u_\ast )^w \ge 1$, which is impossible. By continuity, $A_p(u) \gt 0$ for all $u \in (0,\mu]$. In particular, evaluating at $u = \mu$ yields the positive constant

$$
c_0 := a + w\log(1-\mu) + \log p = \frac{\mu}{1-\mu} A_p(\mu) \gt 0.
$$

Next we define the score functional and derive its variational properties. Take an integer $m \gt \max(1, w)$ (so $m \ge 2$), and put $\tau := m/w = m J \gt 1$ and $q := m/(m-1) \in (1,2]$, so that $1/m + 1/q = 1$. For finite nonempty subsets $X, Y$ of vertices, write $A_{ij} := {\mathbf{1}}_{j \in N_1(i)}$ for $i \in X$ and $j \in Y$. For $\nu \in \Delta(Y)$, set

$$
x_i(\nu) := \sum_{j \in Y} \nu_j (A_{ij} - p), \qquad T(\nu) := \sum_{i \in X} (x_i(\nu))_+^\tau, \qquad \Psi(X,Y) := \max_{\nu \in \Delta(Y)} T(\nu)\lVert \nu \rVert_q^{-\tau},
$$

where $\lVert \nu \rVert_q := (\sum_{j \in Y} \nu_j^q)^{1/q}$ is the counting-measure $\ell^q$-norm; if either $X$ or $Y$ is empty, set $\Psi(X,Y) := 0$. On the compact simplex $\Delta(Y)$, Hölder's inequality gives $\lVert \nu \rVert_q \ge \lvert Y \rvert^{-1/m} \gt 0$, so $T(\nu)\lVert \nu \rVert_q^{-\tau}$ is continuous and attains a maximum. Because $p$ is paired with $\nu_j$ inside $x_i(\nu)$, the quotient $T(\nu)\lVert \nu \rVert_q^{-\tau}$ is $0$-homogeneous on ${\mathbb{R}}_{\ge 0}^Y \setminus \lbrace 0\rbrace$: scaling a nonzero nonnegative vector $\tilde\nu$ by any positive constant multiplies both $T(\tilde\nu)$ and $\lVert \tilde\nu \rVert_q^\tau$ by the same power, so normalizing $\tilde\nu$ to $\tilde\nu/\lVert \tilde\nu \rVert_1 \in \Delta(Y)$ leaves the objective unchanged. Furthermore, for fixed $Y$ and any finite family of row sets $X_1,\dots,X_k$, every $\nu \in \Delta(Y)$ satisfies $T_{\bigcup_l X_l}(\nu) \le \sum_l T_{X_l}(\nu)$; dividing by $\lVert \nu \rVert_q^\tau$ and maximizing gives row subadditivity:

$$
\Psi\Bigl(\bigcup_{l=1}^k X_l,\thinspace Y\Bigr) \le \sum_{l=1}^k \Psi(X_l, Y).
$$

Suppose now that $\Psi(X,Y) \gt 0$, and fix a maximizer $\nu \in \Delta(Y)$, so $T = T(\nu) \gt 0$. Define the induced row weights and column quantities

$$
\alpha_i := \frac{(x_i)_+^\tau}{T} \quad (i \in X), \qquad y_j := \frac{\nu_j^{q-1}}{\sum_{l \in Y} \nu_l^q}, \qquad \rho_j := \nu_j y_j = \frac{\nu_j^q}{\sum_{l \in Y} \nu_l^q} \quad (j \in Y).
$$

Then $\alpha$ and $\rho$ are probability distributions on $X$ and $Y$, respectively, with $\mathop{\mathrm{supp}}\nolimits (\rho) = \mathop{\mathrm{supp}}\nolimits (\nu)$. For each $j \in \mathop{\mathrm{supp}}\nolimits (\nu)$, we have $\nu_j \gt 0$, so $\nu + \varepsilon e_j \in {\mathbb{R}}_{\ge 0}^Y \setminus \lbrace 0\rbrace$ for all sufficiently small $\lvert \varepsilon \rvert$ of both signs. Since $\tau \gt 1$, the map $t \mapsto (t_+)^\tau$ is continuously differentiable on ${\mathbb{R}}$ with derivative $\tau (t_+)^{\tau-1}$ (in particular, rows with $x_i \le 0$ have zero derivative). Differentiating $\log(T(\nu)\lVert \nu \rVert_q^{-\tau})$ with respect to $\nu_j$ at the maximum and dividing by $\tau \gt 0$ yields the first-order optimality identity

$$
y_j = \sum_{i : \alpha_i \gt 0} \alpha_i \frac{A_{ij} - p}{x_i} \qquad (j \in \mathop{\mathrm{supp}}\nolimits (\nu)). \tag{2.7}
$$

For any subset $C \subseteq X$ with row mass $u_C := \sum_{i \in C} \alpha_i \gt 0$, we define the normalized discrepancy on $\mathop{\mathrm{supp}}\nolimits (\nu)$ (where $y_j \gt 0$) by

$$
D_C(j) := \frac{1}{u_C y_j} \sum_{i \in C : \alpha_i \gt 0} \alpha_i \frac{A_{ij} - p}{x_i} \qquad (j \in \mathop{\mathrm{supp}}\nolimits (\nu)).
$$

Its $\rho$-expectation equals $1$, since

$$
{\mathbb{E}}_\rho[D_C] = \sum_{j \in \mathop{\mathrm{supp}}\nolimits (\nu)} \nu_j y_j D_C(j) = \frac{1}{u_C}\sum_{i \in C : \alpha_i \gt 0} \alpha_i \frac{x_i}{x_i} = 1.
$$

We claim that for every subset $V \subseteq Y$,

$$
\frac{\Psi(C,V)}{\Psi(X,Y)} \ge u_C \biggl(\int_V (D_C)_+^m \thinspace d\rho\biggr)^{\tau/m}. \tag{2.8}
$$

To verify (2.8), put $I_m := \int_V (D_C)_+^m \thinspace d\rho$. If $I_m = 0$ (including when $V = \emptyset$), then (2.8) holds trivially since $\Psi(C,V) \ge 0$. Assume $I_m \gt 0$. Because $m \ge 2$, we have $m - 1 \ge 1$, so $g_j := {\mathbf{1}}_{j \in V}(D_C(j))_+^{m-1}$ equals $0$ whenever $D_C(j) \le 0$ without any $0^0$ ambiguity, and $\tilde\nu_j := \nu_j g_j$ defines a nonzero nonnegative vector supported in $V \cap \mathop{\mathrm{supp}}\nolimits (\nu)$. By $0$-homogeneity, normalizing $\tilde\nu$ cancels identically. Write $\tilde x_i := \sum_{j \in V} \tilde\nu_j(A_{ij} - p)$ for $i \in C$. Omitting rows in $C$ with $\alpha_i = 0$ (which contribute nonnegative terms) and applying Jensen's inequality to the convex function $t \mapsto (t_+)^\tau$ under the probability weights $\alpha_i / u_C$ on $\lbrace i \in C : \alpha_i \gt 0\rbrace$ gives

$$
T_C(\tilde\nu) \ge T u_C \sum_{i \in C : \alpha_i \gt 0} \frac{\alpha_i}{u_C}\Bigl(\frac{\tilde x_i}{x_i}\Bigr)_+^\tau \ge T u_C \biggl(\sum_{i \in C : \alpha_i \gt 0} \frac{\alpha_i}{u_C}\frac{\tilde x_i}{x_i}\biggr)_+^\tau = T u_C \biggl(\int g D_C \thinspace d\rho\biggr)_+^\tau.
$$

Meanwhile, $\nu_j^q = \lVert \nu \rVert_q^q \rho_j$ implies $\lVert \tilde\nu \rVert_q^q = \lVert \nu \rVert_q^q \int g^q \thinspace d\rho$, so $\lVert \tilde\nu \rVert_q^{-\tau}/\lVert \nu \rVert_q^{-\tau} = (\int g^q \thinspace d\rho)^{-\tau/q}$. Because $m - 1 \ge 1$ and $(m-1)q = m$, both $\int g D_C \thinspace d\rho$ and $\int g^q \thinspace d\rho$ equal $I_m \gt 0$. Since $1 - 1/q = 1/m$, we obtain

$$
\frac{\Psi(C,V)}{\Psi(X,Y)} \ge u_C I_m^\tau I_m^{-\tau/q} = u_C I_m^{\tau/m},
$$

which establishes (2.8). Taking $V = Y$ and using $\int_Y (D_C)_+^m \thinspace d\rho \ge ({\mathbb{E}}_\rho[D_C])_+^m = 1$ by Jensen's inequality gives $\Psi(C,Y)/\Psi(X,Y) \ge u_C$.

We now select a suitable pivot and bound the alternative-color moment. Multiplying (2.7) by $\rho_j$ and summing over $j \in \mathop{\mathrm{supp}}\nolimits (\rho)$ gives

$$
\sum_{i : \alpha_i \gt 0} \frac{\alpha_i}{x_i}\bigl(\rho(N_1(i) \cap Y) - p\bigr) = \sum_{j \in \mathop{\mathrm{supp}}\nolimits (\rho)} \rho_j y_j \gt 0.
$$

Since every coefficient $\alpha_i / x_i$ is positive, there exists a vertex $v \in X$ with $\alpha_v \gt 0$ and $h := \rho(N_1(v) \cap Y) \gt p$ (in particular $h \ge p$). We need only the existence of such a pivot, without assuming that every positive row has this property. Set $U := X \cap N_1(v)$, $V := Y \cap N_1(v)$, $C_c := X \cap N_c(v)$ for $c \in \lbrace 2,\dots,r\rbrace$, and $C := \bigcup_{c=2}^r C_c$. Because the graph is simple and complete, $X$ is the disjoint union $\lbrace v\rbrace \sqcup U \sqcup \bigsqcup_{c=2}^r C_c$. Define the corresponding $\alpha$-masses and alternative discounts

$$
u_c := \alpha(C_c), \qquad u := \sum_{c=2}^r u_c = \alpha(C), \qquad s := \alpha_v \gt 0, \qquad t := \alpha(U) = 1 - u - s, \qquad \mu_c := e^{-b_c}.
$$

Suppose that every allowed alternative-color move fails to retain the fraction $\mu_c$ of $\Psi(X,Y)$, meaning $\Psi(C_c, Y) \lt \mu_c \Psi(X,Y)$ whenever $C_c \ne \emptyset$. For any empty part $C_c = \emptyset$, the inequality $\Psi(\emptyset, Y) = 0 \lt \mu_c \Psi(X,Y)$ holds automatically since $\mu_c \gt 0$ and $\Psi(X,Y) \gt 0$. For each $c \gt 1$, if $u_c \gt 0$ then (2.8) at $V = Y$ gives $u_c \le \Psi(C_c,Y)/\Psi(X,Y) \lt \mu_c$, and if $u_c = 0$ then $0 \lt \mu_c$ trivially; summing over $c \gt 1$ yields $u \lt \mu$. When $u \gt 0$, we claim that

$$
\int_Y (D_C)_+^m \thinspace d\rho \lt \Bigl(\frac{\mu}{u}\Bigr)^w. \tag{2.9}
$$

We note two equivalent derivations of (2.9). Directly by row subadditivity of $\Psi(\cdot, Y)$, we have $\Psi(C, Y) \le \sum_{c=2}^r \Psi(C_c, Y) \lt (\sum_{c=2}^r \mu_c)\Psi(X,Y) = \mu \Psi(X,Y)$, and applying (2.8) to $(C, Y)$ gives $u(\int_Y (D_C)_+^m \thinspace d\rho)^{\tau/m} \lt \mu$; since $\tau/m = 1/w$, dividing by $u$ and raising to the power $w$ yields (2.9). Alternatively, writing $I_+ := \lbrace c \gt 1 : u_c \gt 0\rbrace$ (nonempty since $u \gt 0$) and $\lambda_c := u_c / u$, we have $\sum_{c \in I_+} \lambda_c = 1$ and $D_C = \sum_{c \in I_+} \lambda_c D_{C_c}$ on $\mathop{\mathrm{supp}}\nolimits (\rho)$. From the pointwise inequality $(D_C)_+ \le \sum_{c \in I_+} \lambda_c (D_{C_c})_+$, multiplying by $(D_C)_+^{m-1}$, integrating against $\rho$, applying Hölder's inequality with exponents $(m, q)$ to each term, and dividing by $\lVert (D_C)_+ \rVert_{L^m(\rho)}^{m-1} \gt 0$ (since $\lVert (D_C)_+ \rVert_{L^m(\rho)} \ge {\mathbb{E}}_\rho[D_C] = 1$) gives Minkowski's inequality $\lVert (D_C)_+ \rVert_{L^m(\rho)} \le \sum_{c \in I_+} \lambda_c \lVert (D_{C_c})_+ \rVert_{L^m(\rho)}$. By (2.8) on each $(C_c, Y)$ with $c \in I_+$, we have $\lVert (D_{C_c})_+ \rVert_{L^m(\rho)} \lt (\mu_c / u_c)^{1/\tau} = u^{-1/\tau}\lambda_c^{-1/\tau}\mu_c^{1/\tau}$. Applying Hölder's inequality with conjugate exponents $(\tau/(\tau-1), \tau)$ (valid since $\tau \gt 1$) and using $\sum_{c \in I_+} \mu_c \le \mu$ yields

$$
\lVert (D_C)_+ \rVert_{L^m(\rho)} \lt u^{-1/\tau}\sum_{c \in I_+} \lambda_c^{1-1/\tau}\mu_c^{1/\tau} \le u^{-1/\tau}\Bigl(\sum_{c \in I_+} \lambda_c\Bigr)^{1-1/\tau}\Bigl(\sum_{c \in I_+} \mu_c\Bigr)^{1/\tau} \le \Bigl(\frac{\mu}{u}\Bigr)^{1/\tau}.
$$

Raising both sides to the power $m$ uses $m/\tau = w$ and again produces (2.9).

We pause to record why the exponent relation $m = w\tau$ is forced by normalization. For any $0$-homogeneous functional of the form $\max_\nu (\lVert (x_i)_+ \rVert_\tau / \lVert \nu \rVert_q)^\gamma$ with $1/q + 1/m = 1$, uniform page weights yield $\lVert \nu \rVert_q^{-1} = \lvert Y \rvert^{1/m}$ while positive rows of uniform excess $d$ yield $\lVert (x_i)_+ \rVert_\tau = d\lvert X \rvert^{1/\tau}$, so achieving a column-to-row weight ratio $J = 1/w$ uniquely fixes $J = \tau/m$, that is, $m = w\tau$. If one instead wrote the column moment exponent as $\beta\tau$ with an independent parameter $\beta$, then raising an $L^{\beta\tau}(\rho)$-norm bound of the form $(\mu/u)^{w/\tau}$ to the power $\beta\tau$ would produce $(\mu/u)^{\beta w}$, which disagrees with (2.9) whenever $\beta \ne 1$; the pre-power exponent needed for (2.9) is $w/(\beta\tau) = w/m$, and scale invariance with column weight $J = 1/w$ fixes $m = w\tau$ directly.

In the final step, we prove that there exists an integer $m_0$, depending only on the fixed data in (2.4), such that for every integer $m \ge m_0$, whenever $T \ge m^2$ at a maximizer $\nu$ of $\Psi(X,Y)$, at least one allowed move retains the fraction $e^{-Ja}$ (in color $1$) or $\mu_c = e^{-b_c}$ (in color $c \gt 1$) of $\Psi(X,Y)$. Suppose to the contrary that counterexamples exist along a sequence $m \to \infty$, where the finite colored graph, nonempty sets $X$ and $Y$, maximizer $\nu$ with $T \ge m^2$, and suitable pivot $v$ (with $\alpha_v \gt 0$ and $h = \rho(V) \ge p$) may vary arbitrarily with $m$. Because $0 \lt x_v \le 1 - p \lt 1$ and $\tau = m/w \gt 1$, we obtain the pivot-mass bounds

$$
0 \lt s = \frac{x_v^\tau}{T} \le \frac{1}{T} \le \frac{1}{m^2}, \qquad 0 \lt \frac{s}{x_v} = \frac{x_v^{\tau-1}}{T} \le \frac{1}{T} \le \frac{1}{m^2}.
$$

Since $u \lt \mu$, it follows that $t = 1 - u - s \gt 1 - \mu - m^{-2} \ge (1-\mu)/2 \gt 0$ for all sufficiently large $m$. In particular, $U \ne \emptyset$; together with $h \ge p \gt 0$ (which implies $V \ne \emptyset$), this ensures that the color-$1$ move to $(U, V)$ is always an allowed move. Failure of this move gives $\Psi(U,V) \lt e^{-Ja}\Psi(X,Y)$, so (2.8) yields $\int_V (D_U)_+^m \thinspace d\rho \lt e^{-a} t^{-w}$ (since $\tau/m = J = 1/w$). Applying Hölder's inequality on $V$ with exponents $(m, q)$ gives

$$
\int_V D_U \thinspace d\rho \le \biggl(\int_V (D_U)_+^m \thinspace d\rho\biggr)^{1/m} h^{1-1/m} \lt h \exp(-L_m / m), \qquad L_m := a + w\log t + \log h.
$$

Since $t \ge 1 - \mu - m^{-2}$ and $h \in [p, 1]$, we have $c_0/2 \le L_m \le a$ uniformly for all large $m$. On $\mathop{\mathrm{supp}}\nolimits (\rho)$, identity (2.7) decomposes as $1 = s D_{\lbrace v\rbrace } + t D_U + u D_C$, with the convention $u D_C := 0$ when $u = 0$. Integrating over $V$, the pivot term satisfies

$$
s \int_V D_{\lbrace v\rbrace } \thinspace d\rho = \frac{s}{x_v}\sum_{j \in V} \nu_j(A_{vj} - p) = \frac{s}{x_v}(1-p)\nu(V) \in \Bigl[0,\thinspace \frac{s}{x_v}\Bigr] \subseteq \Bigl[0,\thinspace \frac{1}{T}\Bigr].
$$

Using $1 - t = u + s \ge u$ and $sh \ge 0$, we obtain

$$
u \int_V D_C \thinspace d\rho \ge h - t h e^{-L_m/m} - \frac{1}{T} \ge u h + h t\bigl(1 - e^{-L_m/m}\bigr) - \frac{1}{T}. \tag{2.10}
$$

Because $L_m \in [c_0/2, a]$, we have $m(1 - e^{-L_m/m}) = L_m + O(1/m) \ge c_0/4$ uniformly for large $m$. Together with $h \ge p$, $t \ge (1-\mu)/2$, and $T \ge m^2$, this implies

$$
h t\bigl(1 - e^{-L_m/m}\bigr) - \frac{1}{T} \ge \frac{p(1-\mu)c_0}{8m} - \frac{1}{m^2} \ge \frac{c_1}{m}
$$

for all large $m$, where $c_1 := p(1-\mu)c_0/16 \gt 0$ is fixed. Thus (2.10) gives $u \int_V D_C \thinspace d\rho \ge u h + c_1/m$. This rules out both $u = 0$ (which yields $0 \ge c_1/m$) and $h = 1$ (since $\int_V D_C \thinspace d\rho = \int_Y D_C \thinspace d\rho = 1$ would yield $u \ge u + c_1/m$).

Pass to a subsequence along which $u \to u_0 \in [0,\mu]$ and $h \to h_0 \in [p,1]$. Suppose first that $u_0 = 0$. From (2.10), the average of $D_C$ on $V$ is at least $1 + c_1/(hmu) \ge 1 + c_1/(mu)$. Applying Jensen's inequality on $(V, \rho/h)$ to $x \mapsto (x_+)^m$ gives

$$
\int_Y (D_C)_+^m \thinspace d\rho \ge h\Bigl(1 + \frac{c_1}{mu}\Bigr)^m \ge p\Bigl(1 + \frac{c_1}{mu}\Bigr)^m.
$$

Fix an integer $\ell \gt w$. For all $m \ge 2\ell$, every factor in $\binom{m}{\ell}/m^\ell = \frac{1}{\ell!}\prod_{j=0}^{\ell-1}(1 - j/m)$ is at least $1/2$, so retaining only the degree-$\ell$ binomial term yields $\int_Y (D_C)_+^m \thinspace d\rho \ge p(c_1/2)^\ell / (\ell!\thinspace u^\ell)$. Comparing with (2.9) gives $u^{\ell - w} \gt p(c_1/2)^\ell / (\ell!\thinspace \mu^w) \gt 0$, contradicting $u \to 0$.

Suppose now that $u_0 \in (0, \mu]$. Define the discrepancy increment and its limiting constant

$$
d_m := \frac{t}{u}\bigl(1 - e^{-L_m/m}\bigr) - \frac{1}{h u T}, \qquad A := \frac{1-u_0}{u_0}\bigl(a + w\log(1-u_0) + \log h_0\bigr).
$$

Since $h_0 \ge p$, we have $A \ge A_p(u_0) \gt 0$. Because $u \to u_0 \gt 0$, $t \to 1 - u_0 \gt 0$, $h \to h_0 \in [p,1]$, and $m/(huT) \le 1/(pum) \to 0$, it follows that $m d_m \to A \gt 0$, so $d_m \gt 0$ eventually. By (2.10), $\frac{1}{h}\int_V D_C \thinspace d\rho = 1 + \delta$ for some $\delta \ge d_m \gt 0$. Since $h \lt 1$ and ${\mathbb{E}}_\rho[D_C] = 1$, the average of $D_C$ on $Y \setminus V$ equals $1 - h\delta/(1-h)$. Applying Jensen's inequality to $x \mapsto (x_+)^m$ separately on $V$ and on $Y \setminus V$ gives

$$
\int_Y (D_C)_+^m \thinspace d\rho \ge \varphi(\delta) := h(1+\delta)^m + (1-h)\Bigl(1 - \frac{h\delta}{1-h}\Bigr)_+^m.
$$

For $\delta \ge 0$ and $m \ge 2$, the derivative $\varphi'(\delta) = mh[(1+\delta)^{m-1} - (1 - h\delta/(1-h))_+^{m-1}]$ is nonnegative, so $\varphi(\delta) \ge \varphi(d_m)$. Define $F(h,A) := h e^A + (1-h)e^{-hA/(1-h)}$ for $h \in (0,1)$ and $A \gt 0$, extended continuously to $F(1,A) := e^A$. If $h_0 \lt 1$, then $\varphi(d_m) \to F(h_0, A)$ by the logarithm expansion at $1$. If $h_0 = 1$, then the second term satisfies $0 \le (1-h)(1 - h d_m/(1-h))_+^m \le 1 - h \to 0$ regardless of the relative rates of $1-h \to 0$ and $d_m \to 0$, while the first term satisfies $h(1+d_m)^m \to e^A = F(1,A)$. For $h \in (0,1)$ and $A \gt 0$, $F$ increases strictly in both variables:

$$
\frac{\partial F}{\partial A} = h\bigl(e^A - e^{-hA/(1-h)}\bigr) \gt 0, \qquad \frac{\partial F}{\partial h} = e^{-hA/(1-h)}\biggl[e^{A/(1-h)} - \Bigl(1 + \frac{A}{1-h}\Bigr)\biggr] \gt 0.
$$

Therefore, applying (2.6) at $u_0$ yields the limiting lower bound

$$
\liminf_{m \to \infty} \int_Y (D_C)_+^m \thinspace d\rho \ge F(h_0, A) \ge F(p, A_p(u_0)) \gt \Bigl(\frac{\mu}{u_0}\Bigr)^w = \lim_{m \to \infty} \Bigl(\frac{\mu}{u}\Bigr)^w,
$$

contradicting (2.9). This proves the existence of the uniform cutoff $m_0$.

Fix an integer $m \ge m_0$. Whenever nonempty sets $(X, Y)$ satisfy the initial degree hypothesis, we automatically have $f \le 1$ and $d \le 1 - p \lt 1$, so $C_1 := \log(m^2/(f d^\tau)) \gt 0$ (if $f \gt 1$ or $d \gt 1 - p$, the statement is vacuous and any $C_1 \gt 0$ suffices). At the initial state $(X,Y)$, testing the uniform probability vector on $Y$ gives $x_i \ge d$ on at least $f\lvert X \rvert$ rows and $\lVert \nu \rVert_q^{-\tau} = \lvert Y \rvert^{\tau/m} = \lvert Y \rvert^J$, hence $\Psi(X,Y) \ge f\lvert X \rvert d^\tau \lvert Y \rvert^J \gt 0$. Starting from $(X,Y)$, as long as the current maximizer satisfies $T \ge m^2$, we perform an accepted move retaining at least $e^{-Ja}$ (in color $1$) or $e^{-b_c}$ (in color $c \gt 1$) of the score. Every accepted move keeps the score positive, leaves both sets nonempty, and strictly decreases the size of the row set because the pivot is removed. Thus the walk terminates at some state $(X', Y')$ with $T' \lt m^2$ at its maximizer $\nu' \in \Delta(Y')$. By Hölder's inequality on $Y'$, $1 = \sum_{j \in Y'} \nu'_j \le \lVert \nu' \rVert_q \lvert Y' \rvert^{1/m}$, so $\lVert \nu' \rVert_q^{-\tau} \le \lvert Y' \rvert^J$ and $\Psi(X', Y') \le m^2 \lvert Y' \rvert^J$. Combining the initial lower bound, the terminal upper bound, and the step discounts yields (2.5) with $C_1 = \log(m^2 / (f d^\tau))$. ∎

We conclude this subsection with two remarks contrasting the unpenalized suitable-pivot argument of Theorem 2.2 with a support-penalized variant and with an adaptive weight-increase recursion.

**Remark 2.3 (Every-positive-row eligibility via a support penalty).** The proof of Theorem 2.2 guarantees only the existence of a suitable positive row $v$ with $h = \rho(N_1(v) \cap Y) \ge p$. To make every positive row ($\alpha_v \gt 0$) eligible as a pivot above the stopping threshold $T \ge m^2$, one replaces $\Psi$ by the support-penalized functional

$$
\widetilde\Psi(X,Y) := \max_{\nu \in \Delta(Y)} T(\nu)\lVert \nu \rVert_q^{-\tau}\lvert \mathop{\mathrm{supp}}\nolimits (\nu) \rvert^{-\eta},
$$

taking $\eta := m^{-1/2}$, $J_m := J + \eta$, $\tau := m J_m$, $w_m := 1/J_m$, $q := m/(m-1)$, and keeping the discounts $e^{-Ja}$ and $\mu_c = e^{-b_c}$ unchanged. Because support size can only drop in a limit on $\Delta(Y)$, the factor $\lvert \mathop{\mathrm{supp}}\nolimits (\nu) \rvert^{-\eta}$ is upper semicontinuous and a maximizer exists. Small variations on $\mathop{\mathrm{supp}}\nolimits (\nu)$ preserve the support size $s_0 := \lvert \mathop{\mathrm{supp}}\nolimits (\nu) \rvert$, so (2.7) holds unchanged; restricting a support of size $s_0$ to a nonempty subset of size $b \le s_0$ introduces the favorable factor $(s_0/b)^\eta \ge 1$ in (2.8). Since $D_X \equiv 1$ on $\mathop{\mathrm{supp}}\nolimits (\nu)$ by (2.7) and $\tau/m = J_m$, testing $g = {\mathbf{1}}_V$ for any nonempty $V \subseteq \mathop{\mathrm{supp}}\nolimits (\nu)$ of size $b = \lvert V \rvert$ in the penalized version of (2.8) at $C = X$ gives $1 \ge \widetilde\Psi(X,V)/\widetilde\Psi(X,Y) \ge (s_0/b)^\eta \rho(V)^{J_m}$. For $Z := \log(s_0 \rho_j)$ under $\rho$ and any $x \ge 0$, the set $\lbrace Z \gt x\rbrace$ has size at most $s_0 e^{-x}$, while $\lbrace Z \lt -x\rbrace$ has at most $s_0$ atoms, yielding ${\mathbb{P}}_\rho(Z \gt x) \le e^{-\eta x / J_m}$ and ${\mathbb{P}}_\rho(Z \lt -x) \le e^{-x}$. From $\nu/\rho = e^{-Z/m} / {\mathbb{E}}_\rho[e^{-Z/m}]$, integrating the two tails (using $1 - e^{-Z/m} \le Z/m$ for $Z \gt 0$ and $e^{-Z/m} - 1 = \frac{1}{m}\int_0^{-Z} e^{x/m}\thinspace dx$ for $Z \lt 0$) gives

$$
{\mathbb{E}}_\rho\lvert e^{-Z/m} - 1 \rvert \le \frac{1}{m}\int_0^\infty e^{-\eta x / J_m}\thinspace dx + \frac{1}{m}\int_0^\infty e^{x/m - x}\thinspace dx = \frac{J_m}{m\eta} + \frac{1}{m-1} = o(1),
$$

whence $\sum_j \lvert \nu_j - \rho_j \rvert = o(1)$ uniformly. Consequently, every row $v$ with $\alpha_v \gt 0$ satisfies $\nu(N_1(v) \cap Y) \gt p$ and therefore $h = \rho(N_1(v) \cap Y) \ge p - o(1)$. Along a failing sequence $m \to \infty$ with $T \ge m^2$ at an arbitrary positive row, (2.9) holds with exponent $w_m \lt w$ (and for $u_0 = 0$, $u \lt \mu$ implies $\mu/u \gt 1$ and $(\mu/u)^{w_m} \lt (\mu/u)^w$, so any fixed integer $\ell \gt w$ still yields a contradiction once $h \ge p/2$), while (2.10) holds with $L_m = Ja/J_m + w_m\log t + \log h \to a + w\log(1-u_0) + \log h_0$, giving the same contradiction. Finally, initial uniform weights on $Y$ contribute $\lvert Y \rvert^{J_m - \eta} = \lvert Y \rvert^J$, and at a terminal state $(X', Y')$ with $T' \lt m^2$ and maximizer $\nu'$ of support size $s' := \lvert \mathop{\mathrm{supp}}\nolimits (\nu') \rvert \le \lvert Y' \rvert$, applying Hölder's inequality on $\mathop{\mathrm{supp}}\nolimits (\nu')$ (rather than on all of $Y'$) gives $1 = \sum_{j \in \mathop{\mathrm{supp}}\nolimits (\nu')} \nu'_j \le \lVert \nu' \rVert_q (s')^{1/m}$ and hence

$$
\lVert \nu' \rVert_q^{-\tau}(s')^{-\eta} \le (s')^{J_m - \eta} = (s')^J \le \lvert Y' \rvert^J,
$$

recovering (2.5) with every positive row eligible above $T \ge m^2$.

**Remark 2.4 (Adaptive weight increases and unpenalized monotonicity).** The separation between the unpenalized score $\Psi$ and the support-penalized score $\widetilde\Psi$ matters when changing weights during descent. Consider a finite menu of parameter tuples satisfying (2.4), indexed by $j$, with weights $w_j = 1/J_j$ and thresholds $p_j$, and fix one integer $m$ at least the maximum of their finitely many cutoffs $m_0$ (so $\tau_j = m/w_j \gt 1$ and $q = m/(m-1)$). Using the unpenalized score $\Psi_j$ with row excesses $x_i^{(j)}(\nu) := \sum_{y \in Y} \nu_y(A_{iy} - p_j)$, define the rescaled score

$$
\Phi_j(X,Y) := \Psi_j(X,Y)^{w_j} = \max_{\nu \in \Delta(Y)} \biggl(\frac{\lVert (x_i^{(j)}(\nu))_+ \rVert_{\tau_j}}{\lVert \nu \rVert_q}\biggr)^m.
$$

Whenever $w_l \ge w_j$ and $p_l \le p_j$, we have $\tau_l \le \tau_j$ and $x_i^{(l)}(\nu) \ge x_i^{(j)}(\nu)$ pointwise; since counting-measure $\ell^\tau$-norms decrease as $\tau$ increases (after scaling a nonzero nonnegative vector to $\lVert v \rVert_{\tau_l} = 1$, every entry lies in $[0,1]$ and satisfies $v_i^{\tau_j} \le v_i^{\tau_l}$), it follows that $\Phi_j(X,Y) \le \Phi_l(X,Y)$. By contrast, adding the support penalty of Remark 2.3 multiplies $\Phi_j$ by $\lvert \mathop{\mathrm{supp}}\nolimits (\nu) \rvert^{-\eta w_{j,m}}$ with $w_{j,m} = (J_j + \eta)^{-1}$, which decreases as $w_j$ increases and breaks monotonicity in $w_j$.

Using the unpenalized score, consider states $(X,Y)$ with residual target vectors $s = (s_1,\dots,s_r) \in {\mathbb{Z}}_{\ge 1}^r$ such that $X$ avoids monochromatic cliques of orders $s$, $Y$ avoids orders $(s_1, \ell_2, \dots, \ell_r)$, $X \cup Y$ avoids $K_{s_1}$ in color $1$, and $\log\lvert Y \rvert \le P(s_1)$ for a known page bound $P$. Define $U_j(s) := -\infty$ if $\min_c s_c = 1$, and otherwise define recursively in increasing order of $\sum_{c=1}^r s_c$

$$
U_j(s) := \min_{l :\thinspace w_l \ge w_j,\thinspace p_l \le p_j} \max\biggl\lbrace P(s_1) + 2 w_l \log m,\thickspace \max_{1 \le c \le r}\bigl(\pi_{l,c} + U_l(s - e_c)\bigr)\biggr\rbrace ,
$$

where $\pi_{l,1} := a_l$ and $\pi_{l,c} := w_l b_{l,c}$ for $c \gt 1$. Strong induction on $\sum_{c=1}^r s_c$ gives $\log\Phi_j(X,Y) \le U_j(s)$ whenever $\Phi_j(X,Y) \gt 0$. Indeed, a nonempty set cannot avoid $K_1$, covering the base case $\min_c s_c = 1$. For any candidate $l$ with $w_l \ge w_j$ and $p_l \le p_j$, monotonicity gives $\Phi_j(X,Y) \le \Phi_l(X,Y)$; at a maximizer for $\Psi_l$, either $T_l \lt m^2$ yields $\log\Phi_l \le P(s_1) + 2 w_l\log m$, or the suitable-pivot step of Theorem 2.2 yields an allowed color-$c$ move to nonempty $(X', Y')$ with $\log\Phi_l(X,Y) \le \pi_{l,c} + \log\Phi_l(X', Y')$. Because $X' = X \cap N_c(v)$ is nonempty and avoids $K_{s_c - 1}$ in color $c$, we must have $s_c - 1 \ge 2$. When $c = 1$, the identity $(X \cap N_1(v)) \cup (Y \cap N_1(v)) = (X \cup Y) \cap N_1(v)$ shows that $X' \cup Y'$ avoids $K_{s_1 - 1}$ in color $1$ (since $v \in X \subseteq X \cup Y$ is distinct from and joined in color $1$ to this set); when $c \gt 1$, $Y' = Y$ and $X' \cup Y' \subseteq X \cup Y$ preserve all avoidances. Together with the initial lower bound $\log\Phi_j(X,Y) \ge w_j\log(f\lvert X \rvert) + \log\lvert Y \rvert + m\log d$ when at least $f\lvert X \rvert$ rows have color-$1$ density at least $p_j + d$ in $Y$, this recursion certifies finite adaptive menus (in particular, when all menu entries share a common $p$, the restriction $p_l \le p_j$ is automatic), without claiming optimality over continuous stopping rules.

### 2.2. Simultaneous-column walk estimate

We now prove the simultaneous-column walk theorem, which tracks a nonempty set $I \subseteq [r]$ of active page sets in parallel. The weighted-column functional, support penalty, and shift maximization are motivated by the simultaneous-neighborhood and pooled-price arguments in the preprints of Tanaka [23] and Grenfell [15], respectively. We control the discrepancy between the two column measures via a second-derivative variation bound and complete the restriction estimate by a large-power limiting argument.

**Theorem 2.5.** Let $r \ge 1$ be an integer, let $I \subseteq [r]$ be a nonempty set of active colors, and fix parameters $p_j \in (0,1)$ and $J_j \gt 0$ for each $j \in I$, together with real prices $u_a \in {\mathbb{R}}$ for each $a \in [r]$. Define the compact tilt box $\mathcal{T} := \prod_{j \in I} [-p_j/(1-p_j),\thinspace 1]$ and the total relative-entropy cost

$$
K(t) := \sum_{j \in I} J_j D(p_j, t_j) \qquad (t = (t_j)_{j \in I} \in \mathcal{T}).
$$

Suppose there exist finite sums

$$
F_a(x) := \sum_{t \in \mathcal{T}_a} w_{a,t} e^{t \cdot x} \quad (a \in [r]), \qquad B(x) := \sum_{t \in \mathcal{T}_B} b_t e^{t \cdot x}
$$

with finite subsets $\mathcal{T}_a, \mathcal{T}_B \subseteq \mathcal{T}$, nonnegative coefficients $w_{a,t}, b_t \ge 0$, and the restriction that every $t \in \mathcal{T}_a$ satisfies $t_a = 1$ whenever $a \in I$ (with no extra constraint for $a \notin I$ or in $B$, and allowing any of the finite sums to be empty). Suppose further that there exist a real constant $C$ and a polynomial $P \in {\mathbb{R}}[(x_j)_{j \in I}]$ with zero constant term and nonnegative monomial coefficients such that

$$
\begin{aligned} F_a(x) + B(x) &\ge C + P(x) \qquad \text{for all } x \in {\mathbb{R}}^I \text{ and all } a \in [r],\\ C &\gt \sum_{a=1}^r \sum_{t \in \mathcal{T}_a} w_{a,t} e^{K(t) - u_a} + \sum_{t \in \mathcal{T}_B} b_t e^{K(t)}. \end{aligned} \tag{2.11}
$$

Fix $f, d \gt 0$. Then there exists a constant $C_0 \gt 0$, depending only on the fixed data $r, I, (p_j, J_j)_{j \in I}, (u_a)_{a \in [r]}, (F_a)_{a \in [r]}, B, C, P, f, d$, with the following property.

Let $W$ be a finite nonempty vertex set equipped with an $r$-edge-coloring of the complete simple graph on $W$, and let $X_0 \subseteq W$ satisfy $\lvert X_0 \rvert \ge f\lvert W \rvert$ and $\lvert N_j(v) \cap W \rvert \ge (p_j + 2d)\lvert W \rvert$ for every $v \in X_0$ and every $j \in I$. Consider all finite walks starting from $X = X_0$ and $Y_j = W$ ($j \in I$) in which each step selects a pivot $v \in X$ and a color $a \in [r]$, updates $X$ to $X \cap N_a(v)$ and (if $a \in I$) updates $Y_a$ to $Y_a \cap N_a(v)$ while keeping $Y_j$ unchanged for $j \in I \setminus \lbrace a\rbrace$, and allows only states with $X \ne \emptyset$ (which automatically implies $Y_j \ne \emptyset$ for all $j \in I$). Let $h_a$ count the steps of color $a$. If a real number $D_\ast$ satisfies

$$
\sum_{j \in I} J_j \log\lvert Y_j \rvert + \sum_{a=1}^r u_a h_a \le D_\ast
$$

for every such nonempty walk (including the empty walk), then the vertex set satisfies the upper bound

$$
\biggl(1 + \sum_{j \in I} J_j\biggr)\log\lvert W \rvert \le D_\ast + C_0. \tag{2.12}
$$

*Proof.* Because the sums in (2.11) are finite and the second inequality in (2.11) is strict, continuity in $\eta$ provides a fixed $\eta \gt 0$, depending only on the fixed data in the theorem, such that with $L_j := J_j + \eta$ and $K_L(t) := \sum_{j \in I} L_j D(p_j, t_j)$, the modified total price satisfies

$$
R_L := \sum_{a=1}^r \sum_{t \in \mathcal{T}_a} w_{a,t} e^{K_L(t) - u_a} + \sum_{t \in \mathcal{T}_B} b_t e^{K_L(t)} \lt C.
$$

Note that $C \gt R_L \ge 0$. Take an integer $n \gt 2\max_{j \in I} L_j + 2$ (in particular $n \ge 3$), and set $q_j := n / (n - L_j)$ for $j \in I$. Because $n - L_j \gt L_j + 2 \gt n/2 \gt 0$, we have $1 \lt q_j \lt 2 \lt n$ and $n(q_j - 1)/q_j = n(1 - 1/q_j) = L_j$.

Observe first the structure of the set of nonempty walks. Initially $X_0 \subseteq W = Y_j$ for every $j \in I$, and the inclusions $X \subseteq Y_j$ ($j \in I$) are preserved at every step (since $X \cap N_a(v) \subseteq Y_a \cap N_a(v)$ when $a \in I$ and $X \cap N_a(v) \subseteq X \subseteq Y_j$ when $j \ne a$). Thus a walk has all sets nonempty if and only if $X \ne \emptyset$. Because the graph is simple, each step removes the pivot $v \in X$ and strictly reduces $\lvert X \rvert$; hence there are only finitely many nonempty walks (including the empty walk, since $\lvert X_0 \rvert \ge f\lvert W \rvert \gt 0$).

At any nonempty walk with state $(X, (Y_j)_{j \in I})$ and step counts $(h_a)_{a=1}^r$, choose probability vectors $\nu_j \in \Delta(Y_j)$ and shifts $\beta_j \in [0,1]$ for $j \in I$. Write $A_{ij}(y) := {\mathbf{1}}_{y \in N_j(i)}$ on $Y_j$, $m_{ij} := \nu_j(A_{ij})$, $z_{ij} := m_{ij} - p_j - \beta_j$, and $s_j := \lvert \mathop{\mathrm{supp}}\nolimits (\nu_j) \rvert \ge 1$. Define the row-excess sum and the penalized objective

$$
V := \sum_{i \in X} \prod_{j \in I} \bigl[\beta_j (z_{ij})_+\bigr]^n, \qquad M := e^{\sum_{a=1}^r u_a h_a} V \prod_{j \in I} \lVert \nu_j \rVert_{q_j}^{-n} s_j^{-\eta}.
$$

We maximize $M$ over all nonempty walks and all choices $(\nu_j, \beta_j)_{j \in I} \in \prod_{j \in I}(\Delta(Y_j) \times [0,1])$. For each fixed nonempty walk, the parameter domain is compact and nonempty, and $\lVert \nu_j \rVert_{q_j} \ge \lvert Y_j \rvert^{-L_j/n} \gt 0$, so $e^{\sum_a u_a h_a} V \prod_{j \in I} \lVert \nu_j \rVert_{q_j}^{-n}$ is nonnegative and continuous. If $\nu_j^{(k)} \to \nu_j$ in $\Delta(Y_j)$, then every $y \in \mathop{\mathrm{supp}}\nolimits (\nu_j)$ eventually satisfies $\nu_j^{(k)}(y) \gt 0$, so $s_j(\nu_j) \le \liminf_{k \to \infty} s_j(\nu_j^{(k)})$, making $s_j^{-\eta} \in (0,1]$ upper semicontinuous. As a product of nonnegative upper semicontinuous functions on a finite union of compact sets, $M$ attains a global maximum.

To bound this maximum from below, pick any vertex $v \in X_0$ (which exists because $\lvert X_0 \rvert \ge f\lvert W \rvert \gt 0$). In the simple complete graph on $W$, the degree hypothesis gives $(p_j + 2d)\lvert W \rvert \le \lvert N_j(v) \cap W \rvert \le \lvert W \rvert - 1 \lt \lvert W \rvert$, which forces $0 \lt d \lt (1 - p_j)/2 \lt 1/2 \lt 1$ for every $j \in I$. Hence the initial shifts $\beta_j = d \in (0,1)$ are admissible. Evaluating $M$ at the empty walk with uniform probability $\nu_j$ on $W$ (so $s_j = \lvert W \rvert$ and $\lVert \nu_j \rVert_{q_j}^{-n} = \lvert W \rvert^{L_j}$) gives $z_{ij} \ge d$ for every $i \in X_0$ and therefore $V \ge f\lvert W \rvert d^{2n\lvert I \rvert}$, yielding

$$
M \ge f d^{2n\lvert I \rvert} \lvert W \rvert^{1 + \sum_{j \in I} J_j} \gt 0.
$$

Consequently, at any global maximizer we have $V \gt 0$, and therefore $0 \lt \beta_j \lt 1 - p_j \lt 1$ for every $j \in I$ (since $\beta_j = 0$ makes $V = 0$ and $\beta_j \ge 1 - p_j$ makes $z_{ij} \le 0$ everywhere). Applying Hölder's inequality on $\mathop{\mathrm{supp}}\nolimits (\nu_j)$ gives $1 = \sum_{y \in \mathop{\mathrm{supp}}\nolimits (\nu_j)} \nu_j(y) \le \lVert \nu_j \rVert_{q_j} s_j^{1 - 1/q_j} = \lVert \nu_j \rVert_{q_j} s_j^{L_j/n}$, so $\lVert \nu_j \rVert_{q_j}^{-n} s_j^{-\eta} \le s_j^{L_j - \eta} = s_j^{J_j} \le \lvert Y_j \rvert^{J_j}$. Hence the objective is bounded above in terms of $D_\ast$ and $V$ by

$$
\log M \le \sum_{a=1}^r u_a h_a + \sum_{j \in I} J_j \log\lvert Y_j \rvert + \log V \le D_\ast + \log V.
$$

Thus, to prove (2.12), it suffices to show that there exists a fixed integer $n_0$ (depending only on the fixed data) such that every global maximizer at $n = n_0$ satisfies $V \lt 1$; indeed, comparing the initial lower bound with $\log M \lt D_\ast$ then yields (2.12) with $C_0 = \log(1/f) + 2 n_0 \lvert I \rvert\log(1/d)$ (which is positive whenever a valid pair $(W, X_0)$ exists, since then $f \le 1$ and $d \lt 1/2$).

Assume for contradiction that there exists a sequence of global maxima with $n \to \infty$ and $V \ge 1$, allowing the finite colored graph, vertex set $W$, subset $X_0$, and maximizing walk to vary arbitrarily with $n$. Normalize the summands of $V$ to a probability measure $\mu$ on $X$:

$$
\mu_i := \frac{1}{V}\prod_{j \in I} \bigl[\beta_j (z_{ij})_+\bigr]^n \qquad (i \in X).
$$

For every $i \in X$ and $j \in I$, since $m_{ij} \le 1$ and $p_j \gt 0$, we have $\beta_j (z_{ij})_+ \le \beta_j(1 - \beta_j) \le 1/4$. Because $I$ is nonempty and $V \ge 1$, every row atom satisfies

$$
\mu_i \le \frac{4^{-n\lvert I \rvert}}{V} \le 4^{-n} \qquad (i \in X).
$$

In each single column $j \in I$, replacing $z_{ij}$ by the homogeneous linear form $\sum_{y \in Y_j} \tilde\nu_j(y)(A_{ij}(y) - p_j - \beta_j)$ makes $M$ invariant under scaling a nonzero nonnegative vector $\tilde\nu_j$ on $Y_j$ by any positive constant, because the scaling factor cancels between $V$ and $\lVert \tilde\nu_j \rVert_{q_j}^{-n}$ while $s_j$ is unchanged. We may therefore test unnormalized nonzero nonnegative column weights directly.

We now perform single-column variations, temporarily fixing a column $j \in I$ and dropping the subscript $j$ (holding the walk, shifts, and all other columns fixed). Define the probability measure $\lambda(y) := \nu(y)^q / \sum_{y' \in Y} \nu(y')^q$ on $\mathop{\mathrm{supp}}\nolimits (\nu)$, so $\mathop{\mathrm{supp}}\nolimits (\lambda) = \mathop{\mathrm{supp}}\nolimits (\nu)$. For any real function $g$ on $\mathop{\mathrm{supp}}\nolimits (\nu)$ and any row $i \in \mathop{\mathrm{supp}}\nolimits (\mu)$ (where $z_i \gt 0$), define the linearized column response

$$
R_i(g) := \frac{\nu\bigl(g(A_i - p - \beta)\bigr)}{z_i}.
$$

Perturb $\nu$ to $\tilde\nu_\theta := \nu(1 + \theta g)$ on $\mathop{\mathrm{supp}}\nolimits (\nu)$ (and $0$ outside) for real $\theta$ near $0$. Because $\mathop{\mathrm{supp}}\nolimits (\nu)$ is finite, $1 + \theta g \gt 0$ everywhere on $\mathop{\mathrm{supp}}\nolimits (\nu)$ for small $\lvert \theta \rvert$, leaving the support and $s$ unchanged. Rows with $\mu_i = 0$ contribute $0$ to $V(\nu)$ and nonnegative terms to $V(\tilde\nu_\theta)$; dropping them before differentiating preserves equality at $\theta = 0$, and maximality $M(\tilde\nu_\theta) \le M(\nu)$ implies

$$
f(\theta) := {\mathbb{E}}_\mu\bigl[(1 + \theta R_i(g))_+^n\bigr] \le \frac{V(\tilde\nu_\theta)}{V(\nu)} \le \frac{\lVert \tilde\nu_\theta \rVert_q^n}{\lVert \nu \rVert_q^n} = \bigl({\mathbb{E}}_\lambda[(1 + \theta g)^q]\bigr)^{n/q} =: h(\theta).
$$

Because $\mathop{\mathrm{supp}}\nolimits (\mu)$ is finite, $1 + \theta R_i(g) \gt 0$ on $\mathop{\mathrm{supp}}\nolimits (\mu)$ for all sufficiently small $\lvert \theta \rvert$, so the positive-part operator drops out and both $f$ and $h$ are smooth in a two-sided neighborhood of $\theta = 0$, with $f(0) = h(0) = 1$ and $f(\theta) \le h(\theta)$. Hence $f'(0) = h'(0)$ and $f''(0) \le h''(0)$. Computing $f'(0) = n{\mathbb{E}}_\mu[R_i(g)]$, $f''(0) = n(n-1){\mathbb{E}}_\mu[R_i(g)^2]$, $h'(0) = n\lambda(g)$, and

$$
h''(0) = \frac{n}{q}\Bigl(\frac{n}{q} - 1\Bigr)(q\lambda(g))^2 + \frac{n}{q}\thinspace q(q-1)\lambda(g^2) = n(n-q)\lambda(g)^2 + n(q-1)\lambda(g^2),
$$

and dividing by $n \gt 0$ and $n(n-1) \gt 0$ (since $n \ge 3$), we obtain the two variation inequalities

$$
{\mathbb{E}}_\mu[R_i(g)] = \lambda(g), \qquad {\mathbb{E}}_\mu[R_i(g)^2] \le \frac{q-1}{n-1}\lambda(g^2) + \frac{n-q}{n-1}\lambda(g)^2. \tag{2.13}
$$

Next we derive the support cardinality inequality. Let $T \subseteq \mathop{\mathrm{supp}}\nolimits (\nu)$ be nonempty; then $\lambda(T) \gt 0$. Applying the first identity of (2.13) to $g = {\mathbf{1}}_T$, bounding $R_i({\mathbf{1}}_T) \le R_i({\mathbf{1}}_T)_+$, and applying Hölder's inequality gives $\lambda(T) \le ({\mathbb{E}}_\mu[R_i({\mathbf{1}}_T)_+^n])^{1/n}$. Testing the nonzero restriction $\tilde\nu = \nu{\mathbf{1}}_T$ (which has support $T$ of size $\lvert T \rvert \le s$ and $\lVert \tilde\nu \rVert_q^n / \lVert \nu \rVert_q^n = \lambda(T)^{n/q}$) yields by maximality $M(\tilde\nu) \le M(\nu)$ that ${\mathbb{E}}_\mu[R_i({\mathbf{1}}_T)_+^n] \le (\lvert T \rvert/s)^\eta \lambda(T)^{n/q}$. Taking $n$-th roots and dividing by $\lambda(T)^{1/q} \gt 0$, using $1 - 1/q = L/n$, gives $\lambda(T)^{L/n} \le (\lvert T \rvert/s)^{\eta/n}$, which yields the support cardinality inequality

$$
\lambda(T) \le \Bigl(\frac{\lvert T \rvert}{s}\Bigr)^{\eta/L}.
$$

Set $Z(y) := \log(s\lambda(y))$ on $\mathop{\mathrm{supp}}\nolimits (\nu)$. For any $\xi \ge 0$, let $T_\xi := \lbrace y \in \mathop{\mathrm{supp}}\nolimits (\nu) : Z(y) \gt \xi\rbrace = \lbrace \lambda \gt e^\xi / s\rbrace$. If $T_\xi = \emptyset$, then $\lambda(Z \gt \xi) = 0 \le e^{-\xi\eta/L}$ trivially; if $T_\xi \ne \emptyset$, then $\lvert T_\xi \rvert e^\xi / s \lt \lambda(T_\xi) \le 1$, so $\lvert T_\xi \rvert \lt s e^{-\xi}$ and the support inequality gives $\lambda(Z \gt \xi) \le (\lvert T_\xi \rvert/s)^{\eta/L} \le e^{-\xi\eta/L}$. On the negative side, the set $\lbrace Z \lt -\xi\rbrace = \lbrace \lambda \lt e^{-\xi}/s\rbrace$ has at most $s$ elements, so $\lambda(Z \lt -\xi) \le e^{-\xi}$. Partitioning $[0,\infty)$ into unit intervals $[k, k+1)$ shows that for every fixed $c_\ast \in (0, \eta/L)$ (note $\eta/L = \eta/(J+\eta) \lt 1$), the exponential moment ${\mathbb{E}}_\lambda[e^{c_\ast \lvert Z \rvert}]$ is bounded uniformly by a finite constant depending only on $c_\ast , \eta, L$.

From $\lambda \propto \nu^q$ and $1/q - 1 = -L/n$, we have $\nu/\lambda \propto \lambda^{-L/n} \propto e^{-LZ/n}$; normalizing via ${\mathbb{E}}_\lambda[\nu/\lambda] = 1$ gives

$$
\frac{\nu}{\lambda} = \frac{e^{-LZ/n}}{\sigma_-}, \qquad \frac{\lambda}{\nu} = \sigma_- e^{LZ/n}, \qquad \sigma_- := {\mathbb{E}}_\lambda[e^{-LZ/n}], \qquad \sigma_+ := {\mathbb{E}}_\lambda[e^{LZ/n}].
$$

Put $c_0 := \eta/(2L) \gt 0$, and consider $n \ge 8L^2/\eta$, so that $4L/n \le c_0$. Then $2L/n \le c_0/2$, and hence ${\mathbb{E}}_\lambda[\lvert Z \rvert^k e^{2L\lvert Z \rvert/n}] = O(1)$ uniformly for $k \in \lbrace 1,2\rbrace$. Setting $U := LZ/n$ and $\bar u := {\mathbb{E}}_\lambda[U] = O(1/n)$, the elementary inequalities $\lvert e^u - 1 \rvert \le \lvert u \rvert e^{\lvert u \rvert}$ and $\lvert e^u - 1 - u \rvert \le \frac{1}{2} u^2 e^{\lvert u \rvert}$ (for all $u \in {\mathbb{R}}$) yield $\lvert \sigma_- - 1 \rvert \le {\mathbb{E}}_\lambda[\lvert U \rvert e^{\lvert U \rvert}] = O(1/n)$ (so $\sigma_- \in [1/2, 2]$ for large $n$) and $\lVert e^{\pm U} - 1 \rVert_{L^2(\lambda)} \le ({\mathbb{E}}_\lambda[U^2 e^{2\lvert U \rvert}])^{1/2} = O(1/n)$. By Minkowski's inequality in $L^2(\lambda)$, both ratios stay close to $1$:

$$
\begin{aligned} \Bigl\lVert\frac{\nu}{\lambda} - 1\Bigr\rVert_{L^2(\lambda)} &\le \frac{\lVert e^{-U} - 1 \rVert_{L^2(\lambda)} + \lvert \sigma_- - 1 \rvert}{\sigma_-} = O(1/n), \\ \Bigl\lVert\frac{\lambda}{\nu} - 1\Bigr\rVert_{L^2(\lambda)} &\le \sigma_- \lVert e^U - 1 \rVert_{L^2(\lambda)} + \lvert \sigma_- - 1 \rvert = O(1/n). \end{aligned}
$$

In particular, the total variation distance satisfies $\sum_{y \in \mathop{\mathrm{supp}}\nolimits (\nu)} \lvert \lambda(y) - \nu(y) \rvert = {\mathbb{E}}_\lambda[\lvert 1 - \nu/\lambda \rvert] \le \lVert \nu/\lambda - 1 \rVert_{L^2(\lambda)} = O(1/n)$. Moreover, writing $\sigma_+ = 1 + \bar u + r_+$ and $\sigma_- = 1 - \bar u + r_-$ with $\lvert r_\pm \rvert \le \frac{1}{2}{\mathbb{E}}_\lambda[U^2 e^{\lvert U \rvert}] = O(n^{-2})$, the linear terms cancel:

$$
{\mathbb{E}}_\lambda\Bigl[\frac{\lambda}{\nu}\Bigr] = \sigma_+ \sigma_- = (1 + \bar u + r_+)(1 - \bar u + r_-) = 1 - \bar u^2 + O(n^{-2}) = 1 + O(n^{-2}).
$$

Applying the second inequality in (2.13) to $g := n(\lambda/\nu - 1)$ on $\mathop{\mathrm{supp}}\nolimits (\nu)$ (which satisfies $\lambda(g^2) = n^2\lVert \lambda/\nu - 1 \rVert_{L^2(\lambda)}^2 = O(1)$ and $\lambda(g) = n({\mathbb{E}}_\lambda[\lambda/\nu] - 1) = O(1/n)$), and noting that the constant $-(p+\beta)$ cancels in $R_i(g) = n(\lambda(A_i) - m_i)/z_i$, we find using $(q-1)/(n-1) = L/((n-L)(n-1)) = O(n^{-2})$ that

$$
{\mathbb{E}}_\mu\biggl[\biggl(\frac{n(\lambda(A_i) - m_i)}{z_i}\biggr)^2\biggr] \le \frac{q-1}{n-1}\lambda(g^2) + \frac{n-q}{n-1}\lambda(g)^2 = O(n^{-2}).
$$

Because $0 \lt z_i = m_i - p - \beta \lt 1$ for every $i \in \mathop{\mathrm{supp}}\nolimits (\mu)$, we have ${\mathbb{E}}_\mu[(n(\lambda(A_i) - m_i))^2] = O(n^{-2})$, so $n(\lambda(A_i) - m_i) \to 0$ in $\mu$-probability.

Next we perturb the shift $\beta$ to $\beta' := (1+\theta)\beta \gt 0$ for any $\theta \in (-1,1)$, keeping the walk, measures, and all other columns fixed. We claim that

$$
{\mathbb{E}}_\mu\Bigl[\Bigl((1+\theta)\Bigl(1 - \theta\frac{\beta}{z_i}\Bigr)_+\Bigr)^n\Bigr] \le 1 \qquad (\theta \in (-1,1)).
$$

Indeed, if $(1+\theta)\beta \le 1$, then $\beta' \in (0,1]$ is an admissible shift; for every $i \in \mathop{\mathrm{supp}}\nolimits (\mu)$, $z'_i = m_i - p - (1+\theta)\beta = z_i(1 - \theta\beta/z_i)$, so $\beta'(z'_i)_+/(\beta z_i) = (1+\theta)(1 - \theta\beta/z_i)_+$, and maximality (dropping rows with $\mu_i = 0$) gives the claim. On the other hand, if $(1+\theta)\beta \gt 1$, then for every $i \in \mathop{\mathrm{supp}}\nolimits (\mu)$ we have $m_i \le 1$ and hence $z_i - \theta\beta = m_i - p - (1+\theta)\beta \lt 1 - p - 1 = -p \lt 0$, so $(1 - \theta\beta/z_i)_+ = 0$ identically and the left-hand side equals $0 \le 1$. Now fix $\varepsilon \in (0,1)$ and choose $\theta \in (0, \varepsilon/(1+\varepsilon))$ (so $\theta \lt 1/2$ and $\pm\theta \in (-1,1)$). On $\lbrace \beta/z_i \le 1-\varepsilon\rbrace$, we have $(1+\theta)(1 - \theta\beta/z_i)_+ \ge (1+\theta)(1 - \theta(1-\varepsilon)) = 1 + \theta(\varepsilon - \theta(1-\varepsilon)) =: 1 + \delta_- \gt 1$, yielding $\mu(\beta/z_i \le 1-\varepsilon) \le (1 + \delta_-)^{-n} \to 0$. Applying the claim with $-\theta$ in place of $\theta$, on $\lbrace \beta/z_i \ge 1+\varepsilon\rbrace$ we have $(1-\theta)(1 + \theta\beta/z_i)_+ \ge (1-\theta)(1 + \theta(1+\varepsilon)) = 1 + \theta(\varepsilon - \theta(1+\varepsilon)) =: 1 + \delta_+ \gt 1$, yielding $\mu(\beta/z_i \ge 1+\varepsilon) \le (1 + \delta_+)^{-n} \to 0$. Since $\delta_\pm \gt 0$ depend only on $(\varepsilon, \theta)$ and not on $\beta$, it follows that $\beta/z_i \to 1$ in $\mu$-probability uniformly in $\beta \in (0,1)$. Define $\rho_i := (m_i/z_i)/(2 + p/\beta)$ on $\mathop{\mathrm{supp}}\nolimits (\mu)$. From $m_i = z_i + p + \beta$, we have $m_i/z_i = 1 + (1 + p/\beta)(\beta/z_i)$, and hence

$$
\lvert \rho_i - 1 \rvert = \frac{1 + p/\beta}{2 + p/\beta}\Bigl\lvert\frac{\beta}{z_i} - 1\Bigr\rvert \le \Bigl\lvert\frac{\beta}{z_i} - 1\Bigr\rvert,
$$

because $(1 + p/\beta)/(2 + p/\beta) \in (1/2, 1)$ for all $\beta \gt 0$ and $p \gt 0$. Thus $\rho_i \to 1$ in $\mu$-probability uniformly even as $\beta \to 0^+$.

Restoring the column index $j \in I$ (which ranges over a finite set), for each integer $\ell \ge 1$ there exists an index $N_\ell$ (with $N_1 \lt N_2 \lt \cdots$) such that for all $n \ge N_\ell$ in our sequence, the set of rows $i \in \mathop{\mathrm{supp}}\nolimits (\mu)$ satisfying $\lvert n(\lambda_j(A_{ij}) - m_{ij}) \rvert \le 1/\ell$ and $\lvert \rho_{ij} - 1 \rvert \le 1/\ell$ for all $j \in I$ has $\mu$-measure at least $1 - 1/\ell$. Taking $\ell(n) := \max\lbrace \ell : N_\ell \le n\rbrace \to \infty$ produces good row sets $G = G_n \subseteq \mathop{\mathrm{supp}}\nolimits (\mu)$ with $\mu(G) \to 1$ and

$$
\varepsilon_n := \sup_{i \in G,\thinspace j \in I} \max\bigl\lbrace \lvert n(\lambda_j(A_{ij}) - m_{ij}) \rvert,\thinspace \lvert \rho_{ij} - 1 \rvert\bigr\rbrace \longrightarrow 0.
$$

We now construct tilted test measures and Gram matrices on $G$. Fix a good pivot $v \in G$ and an admissible tilt vector $t = (t_j)_{j \in I} \in \mathcal{T}$. For each $j \in I$, since $v \in \mathop{\mathrm{supp}}\nolimits (\mu)$, we have $z_{vj} = m_{vj} - p_j - \beta_j \gt 0$, so $p_j \lt p_j + \beta_j \lt m_{vj} \le 1$. Define on $\mathop{\mathrm{supp}}\nolimits (\nu_j)$ the tilt factor

$$
g_{v,j}(y) := 1 + t_j\Bigl(\frac{A_{vj}(y)}{m_{vj}} - 1\Bigr).
$$

We check that $g_{v,j}$ is nonnegative and uniformly bounded. When $A_{vj}(y) = 0$, we have $g_{v,j}(y) = 1 - t_j \in [0,\thinspace 1/(1-p_j)]$, vanishing precisely when $t_j = 1$. When $A_{vj}(y) = 1$, we have $g_{v,j}(y) = 1 + t_j(1/m_{vj} - 1)$; because $m_{vj} \gt p_j$, we have $0 \le 1/m_{vj} - 1 \lt (1-p_j)/p_j$, so even at the extreme negative tilt $t_j = -p_j/(1-p_j)$ we obtain $g_{v,j}(y) \gt 1 - \frac{p_j}{1-p_j}\cdot\frac{1-p_j}{p_j} = 0$, while for $t_j \ge 0$ we have $g_{v,j}(y) \le 1/m_{vj} \lt 1/p_j$. Hence $0 \le g_{v,j}(y) \le \Gamma_j := \max\lbrace 1/p_j,\thinspace 1/(1-p_j)\rbrace$ uniformly over all $v \in G$ and $t \in \mathcal{T}$ (note $\Gamma_j \ge 2$). Furthermore, $\nu_j(g_{v,j}) = 1 + t_j(m_{vj}/m_{vj} - 1) = 1$, so $\tilde\nu_j := \nu_j g_{v,j}$ is a probability vector on $Y_j$ with $\mathop{\mathrm{supp}}\nolimits (\tilde\nu_j) \subseteq \mathop{\mathrm{supp}}\nolimits (\nu_j)$. Note also that if $m_{vj} = 1$, then $A_{vj} \equiv 1$ on $\mathop{\mathrm{supp}}\nolimits (\nu_j)$ and therefore $g_{v,j} \equiv 1$ on $\mathop{\mathrm{supp}}\nolimits (\nu_j)$.

We next bound the $\ell^{q_j}$-norm ratio of $\tilde\nu_j$ to $\nu_j$, raised to the power $n$, which equals $[\lambda_j(g_{v,j}^{q_j})]^{n/q_j}$. For each $j \in I$, recall that $q_j \in (1,2)$ since $n \gt 2\max_{j'} L_{j'} + 2$. For every $x \in (0, \Gamma_j]$, Taylor's formula in the exponent around $1$ gives

$$
x^{q_j} - x - (q_j - 1)x\log x = \int_1^{q_j} (q_j - \sigma) x^\sigma (\log x)^2 \thinspace d\sigma.
$$

On $(0, 1] \times [1,2]$, $0 \le x^\sigma (\log x)^2 \le x(\log x)^2 \le 4e^{-2}$, and on $[1, \Gamma_j] \times [1,2]$, $0 \le x^\sigma (\log x)^2 \le \Gamma_j^2 (\log \Gamma_j)^2$. Since both sides vanish at $x = 0$ under $0\log 0 = 0$, setting $\Lambda_j := \max\lbrace 4e^{-2},\thinspace \Gamma_j^2(\log \Gamma_j)^2\rbrace$ gives

$$
0 \le x^{q_j} - x - (q_j - 1)x\log x \le \frac{\Lambda_j}{2}(q_j - 1)^2 = O(n^{-2}) \qquad (x \in [0, \Gamma_j]).
$$

Taking the $\lambda_j$-expectation at $x = g_{v,j}$, we observe three estimates uniform over $v \in G$ and $t \in \mathcal{T}$. First, since $m_{vj} \gt p_j$ and $n(\lambda_j(A_{vj}) - m_{vj}) = o(1)$ uniformly on $G$, we have $\lambda_j(g_{v,j}) = 1 + (t_j/m_{vj})(\lambda_j(A_{vj}) - m_{vj}) = 1 + o(1/n)$. Second, $\nu_j(g_{v,j}\log g_{v,j}) = D(m_{vj}, t_j)$ for all $m_{vj} \in (p_j, 1]$ (directly from the two values of $g_{v,j}$ when $m_{vj} \lt 1$, and because $g_{v,j} \equiv 1$ on $\mathop{\mathrm{supp}}\nolimits (\nu_j)$ gives $0 = D(1, t_j)$ when $m_{vj} = 1$). Third, since $\lvert x\log x \rvert \le \max\lbrace e^{-1},\thinspace \Gamma_j\log \Gamma_j\rbrace$ on $[0, \Gamma_j]$ and $\sum \lvert \lambda_j - \nu_j \rvert = O(1/n)$, we have $\lambda_j(g_{v,j}\log g_{v,j}) = D(m_{vj}, t_j) + O(1/n)$. Because $q_j - 1 = O(1/n)$, it follows that $\lambda_j(g_{v,j}^{q_j}) = 1 + (q_j - 1)D(m_{vj}, t_j) + o(1/n)$ uniformly. Using $1 + u \le e^u$, $n(q_j - 1)/q_j = L_j$, and the monotonicity $D(m_{vj}, t_j) \le D(p_j, t_j)$ of Lemma 2.1 (covering $m_{vj} = 1$ as well as boundary tilts), we conclude that

$$
[\lambda_j(g_{v,j}^{q_j})]^{n/q_j} \le \exp\bigl(L_j D(m_{vj}, t_j) + o(1)\bigr) \le \exp\bigl(L_j D(p_j, t_j) + o(1)\bigr),
$$

uniformly over $v \in G$ and $t \in \mathcal{T}$.

On $G \times G$, define for each $j \in I$ the matrix

$$
x_j(v,i) := n\Bigl(2 + \frac{p_j}{\beta_j}\Bigr)\nu_j\biggl[\Bigl(\frac{A_{vj}}{m_{vj}} - 1\Bigr)\Bigl(\frac{A_{ij}}{m_{ij}} - 1\Bigr)\biggr].
$$

Each $x_j$ is a positive semidefinite Gram matrix on $G$: setting $H_j := {\mathbb{R}}^{\mathop{\mathrm{supp}}\nolimits (\nu_j)}$ and defining $\phi_j(v) \in H_j$ by $\phi_j(v)_y := \sqrt{n(2 + p_j/\beta_j)\nu_j(y)}\thinspace (A_{vj}(y)/m_{vj} - 1)$, we have $x_j(v,i) = \langle \phi_j(v), \phi_j(i) \rangle$ because the positive factor $n(2 + p_j/\beta_j)$ does not depend on $v$ or $i$. For any $v, i \in G$ and column $j \in I$ (dropping $j$ briefly), using $\nu(A_v/m_v - 1) = 0$ and $\nu(A_i - p - \beta) = z_i$ gives

$$
\begin{aligned} \tilde z_i &= \nu\bigl(g_v(A_i - p - \beta)\bigr) = z_i + t\thinspace \nu\biggl[\Bigl(\frac{A_v}{m_v} - 1\Bigr)(A_i - m_i)\biggr]\\ &= z_i + t m_i\thinspace \nu\biggl[\Bigl(\frac{A_v}{m_v} - 1\Bigr)\Bigl(\frac{A_i}{m_i} - 1\Bigr)\biggr]. \end{aligned}
$$

Dividing by $z_i \gt 0$ and recalling $\rho_{ij} = (m_{ij}/z_{ij})/(2 + p_j/\beta_j)$, the factor $n(2 + p_j/\beta_j)$ cancels identically to yield $\tilde z_{ij}/z_{ij} = 1 + t_j x_j(v,i)\rho_{ij}/n$. Holding the shifts $\beta_j$ fixed, the row-product ratio at $(v,i)$ is therefore exactly

$$
H_t(v,i) := \prod_{j \in I}\biggl(1 + \frac{t_j x_j(v,i)\rho_{ij}}{n}\biggr)_+^n.
$$

Let $\tilde s_j := \lvert \mathop{\mathrm{supp}}\nolimits (\tilde\nu_j) \rvert$. Since $\mathop{\mathrm{supp}}\nolimits (\tilde\nu_j) \subseteq \mathop{\mathrm{supp}}\nolimits (\nu_j)$, we have $1 \le \tilde s_j \le s_j$ and thus $(\tilde s_j / s_j)^\eta \le 1$. For any unrestricted test $t \in \mathcal{T}$ (at the same walk), dropping rows outside $G$ and applying maximality $M(\tilde\nu) \le M(\nu)$ gives

$$
\sum_{i \in G} \mu_i H_t(v,i) \le \frac{V(\tilde\nu)}{V(\nu)} \le \prod_{j \in I}[\lambda_j(g_{v,j}^{q_j})]^{n/q_j}\Bigl(\frac{\tilde s_j}{s_j}\Bigr)^\eta \le e^{K_L(t) + o(1)}. \tag{2.14}
$$

For any color $a \in [r]$ and any response test $t \in \mathcal{T}_a$, we similarly obtain

$$
\sum_{i \in G \cap N_a(v)} \mu_i H_t(v,i) \le e^{K_L(t) - u_a + o(1)}. \tag{2.15}
$$

To verify (2.15), note that if $X \cap N_a(v) = \emptyset$, then $G \cap N_a(v) = \emptyset$ and the left-hand side is $0$. Otherwise $X' := X \cap N_a(v)$ is nonempty. When $a \in I$, we have $m_{va} \gt p_a \gt 0$, which ensures that $Y'_a := Y_a \cap N_a(v)$ is nonempty (as also follows from $X' \subseteq Y'_a$), and the requirement $t_a = 1$ forces $g_{v,a} = m_{va}^{-1}{\mathbf{1}}_{N_a(v) \cap Y_a}$, so $\tilde\nu_a$ is a valid probability vector supported in $Y'_a$; for $j \in I \setminus \lbrace a\rbrace$, $Y'_j = Y_j$ is unchanged. Appending step $(v,a)$ therefore yields a valid nonempty walk with $h'_a = h_a + 1$, multiplying $e^{\sum_c u_c h_c}$ by $e^{u_a}$. Maximality $M(\text{new}) \le M(\text{old})$, together with $(\tilde s_j / s_j)^\eta \le 1$, establishes (2.15). All $o(1)$ errors in (2.14) and (2.15) are uniform over $v \in G$ and over any fixed finite family of tilts $t \in \mathcal{T}$.

We next establish uniform moment bounds for $x_j(v,i)$ using auxiliary coordinate tests. Fix $c := \frac{1}{2}\min\lbrace 1,\thinspace \min_{j \in I} p_j/(1-p_j)\rbrace \gt 0$, and let $e_j \in {\mathbb{R}}^I$ be the $j$-th standard basis vector. The $2\lvert I \rvert$ vectors $\pm c e_j$ belong to $\mathcal{T}$ and are used solely as auxiliary unrestricted tests in (2.14) to derive moment bounds; they are not added to $B(x)$ or to (2.11). For all sufficiently large $n$, we have $\rho_{ij} \ge 1/2$ uniformly for all $i \in G$ and $j \in I$. Fix any integer $k \ge 1$. For every $n \ge k$ and every $(v,i) \in G \times G$, choosing the sign matching $\mathop{\mathrm{sgn}}\nolimits (x_j(v,i))$ and applying Bernoulli's inequality $(1 + w)^\alpha \ge 1 + \alpha w$ with real exponent $\alpha = n/k \ge 1$ and $w = c\lvert x_j(v,i) \rvert/(2n) \ge 0$ before raising to the power $k$ gives

$$
H_{c e_j}(v,i) + H_{-c e_j}(v,i) \ge \biggl(1 + \frac{c\lvert x_j(v,i) \rvert}{2n}\biggr)^n \ge \biggl(1 + \frac{c\lvert x_j(v,i) \rvert}{2k}\biggr)^k \ge \Bigl(\frac{c}{2k}\Bigr)^k \lvert x_j(v,i) \rvert^k.
$$

Multiplying by $\mu_i$, summing over $i \in G$, and applying (2.14) to $\pm c e_j$ produces a constant $M_k \lt \infty$ (depending only on $k$ and the fixed data, independent of $n, W, \beta$) such that for all sufficiently large $n$ (depending on $k$),

$$
\sup_{v \in G} \sum_{i \in G} \mu_i \lvert x_j(v,i) \rvert^k \le M_k \qquad (j \in I). \tag{2.16}
$$

We now bound both the tail outside a box and the diagonal. Write $P(x) = \sum_{\alpha \ne 0} c_\alpha x^\alpha$ with $c_\alpha \ge 0$, where $\lvert \alpha \rvert := \sum_{j \in I} \alpha_j$, and let $d_P := \deg(P)$ (taking $d_P = 0$ if $P \equiv 0$). Although every $c_\alpha \ge 0$, the variables $x_j(v,i)$ are signed, so $C + P(x(v,i))$ can take negative values; we therefore dominate $\lvert C + P(x(v,i)) \rvert$. For any $T \ge 1$, define the bounded box and its complement

$$
B_T := \bigl\lbrace (v,i) \in G \times G : \max_{j \in I} \lvert x_j(v,i) \rvert \le T\bigr\rbrace , \qquad B_T^c := (G \times G) \setminus B_T.
$$

On $B_T^c$, we have $\max_{j \in I}\lvert x_j(v,i) \rvert \gt T \ge 1$, so every monomial $x^\alpha$ with $\lvert \alpha \rvert \le d_P$ (including the degree-$0$ constant term $C$) obeys

$$
\lvert x(v,i)^\alpha \rvert \le \Bigl(\max_{j \in I} \lvert x_j(v,i) \rvert\Bigr)^{\lvert \alpha \rvert} \le \frac{1}{T}\Bigl(\max_{j \in I} \lvert x_j(v,i) \rvert\Bigr)^{\lvert \alpha \rvert+1} \le \frac{1}{T}\sum_{j \in I} \lvert x_j(v,i) \rvert^{\lvert \alpha \rvert+1}.
$$

Summing against $\mu_v \mu_i$ over $B_T^c$, enlarging the sum to $G \times G$, and applying (2.16) for $1 \le k \le d_P + 1$ yields a constant $C_P \lt \infty$, independent of both $n$ and $T$, such that for all sufficiently large $n$ (independent of $T$),

$$
\sum_{(v,i) \in B_T^c} \mu_v \mu_i \lvert C + P(x(v,i)) \rvert \le \frac{C_P}{T}.
$$

Next, let $\Delta := \lbrace (v,v) : v \in G\rbrace$ denote the diagonal. Because $x_j(v,v) = n(2 + p_j/\beta_j)(1 - m_{vj})/m_{vj}$ could grow arbitrarily if $\beta_j \to 0$, we do not bound $x_j(v,v)$ pointwise. Instead, applying the Cauchy–Schwarz inequality on $(G \times G, \mu \otimes \mu)$ against ${\mathbf{1}}_\Delta$ gives

$$
\sum_{v \in G} \mu_v^2 \lvert C + P(x(v,v)) \rvert \le \biggl(\sum_{v \in G} \mu_v^2\biggr)^{1/2} \biggl(\sum_{(v,i) \in G \times G} \mu_v \mu_i \bigl(C + P(x(v,i))\bigr)^2\biggr)^{1/2}.
$$

Because $\max_{v \in G} \mu_v \le 4^{-n}$, the first factor is at most $(4^{-n}\mu(G))^{1/2} \le 2^{-n}$. For the second factor, every monomial $x^\alpha$ with $1 \le \lvert \alpha \rvert \le d_P$ satisfies $\lvert x(v,i)^\alpha \rvert^2 \le \sum_{j \in I} \lvert x_j(v,i) \rvert^{2\lvert \alpha \rvert}$, so expanding $(C + P(x))^2$ and applying (2.16) up to order $2 d_P$ (or directly $C$ if $d_P = 0$) shows that the second factor is $O(1)$ uniformly in $n$ and $\beta$. Therefore the diagonal contribution vanishes exponentially in $n$:

$$
\sum_{v \in G} \mu_v^2 \lvert C + P(x(v,v)) \rvert = O(2^{-n}) \longrightarrow 0 \qquad (n \to \infty).
$$

On the other hand, on all of $G \times G$ (including the diagonal), tensor-product Gram positivity yields a lower bound. For each nonzero multi-index $\alpha = (\alpha_j)_{j \in I}$, set $\Phi_\alpha(v) := \bigotimes_{j \in I} \phi_j(v)^{\otimes \alpha_j}$ in the tensor-product inner-product space $\mathcal{H}_\alpha := \bigotimes_{j \in I} H_j^{\otimes \alpha_j}$. Then $x(v,i)^\alpha = \langle \Phi_\alpha(v), \Phi_\alpha(i) \rangle_{\mathcal{H}_\alpha}$, so weighting against the symmetric product weights $\mu_v \mu_i$ gives

$$
\sum_{(v,i) \in G \times G} \mu_v \mu_i P(x(v,i)) = \sum_{\alpha \ne 0} c_\alpha \biggl\lVert\sum_{v \in G} \mu_v \Phi_\alpha(v)\biggr\rVert_{\mathcal{H}_\alpha}^2 \ge 0,
$$

since every $c_\alpha \ge 0$. Adding the constant $C$ gives

$$
\sum_{(v,i) \in G \times G} \mu_v \mu_i \bigl(C + P(x(v,i))\bigr) \ge C \mu(G)^2.
$$

Finally, we combine the bounds and take the limits in the order $n \to \infty$ at fixed $T$, followed by $T \to \infty$. Define the combined weighted response and buffer sum

$$
S_n := \sum_{v \in G} \mu_v \biggl[\sum_{a=1}^r \sum_{t \in \mathcal{T}_a} w_{a,t} \sum_{i \in G \cap N_a(v)} \mu_i H_t(v,i) + \sum_{t \in \mathcal{T}_B} b_t \sum_{i \in G} \mu_i H_t(v,i)\biggr].
$$

Applying (2.15) and (2.14) together with $\mu(G) \le 1$ yields the upper bound

$$
S_n \le \mu(G)\bigl(R_L + o(1)\bigr) \le R_L + o(1) \qquad (n \to \infty),
$$

uniformly and independently of $T$. For a lower bound, fix $T \ge 1$. Because all coefficients $w_{a,t}, b_t$ and factors $H_t(v,i)$ are nonnegative, restricting the double sum over $G \times G$ to $B_T \setminus \Delta$ drops only nonnegative terms. Every distinct pair $(v,i) \in B_T \setminus \Delta$ has a unique edge color $c(v,i) \in [r]$ (so $i \in G \cap N_{c(v,i)}(v)$), giving

$$
S_n \ge \sum_{(v,i) \in B_T \setminus \Delta} \mu_v \mu_i \biggl(\sum_{t \in \mathcal{T}_{c(v,i)}} w_{c(v,i), t} H_t(v,i) + \sum_{t \in \mathcal{T}_B} b_t H_t(v,i)\biggr).
$$

Let $\mathcal{T}_{\mathrm{fin}} := \mathcal{T}_B \cup \bigcup_{a=1}^r \mathcal{T}_a$ (a fixed finite set), and put $M_{\mathcal{T}} := \max_{t \in \mathcal{T}_{\mathrm{fin}},\thinspace j \in I} \lvert t_j \rvert$. On $B_T$, we have $\lvert x_j(v,i) \rvert \le T$ and $\lvert \rho_{ij} - 1 \rvert \le \varepsilon_n \to 0$. Thus, for fixed $T$ and all sufficiently large $n$ (depending on $T$), every $u_{ij} := t_j x_j(v,i)\rho_{ij}/n$ satisfies $\lvert u_{ij} \rvert \le 2 M_{\mathcal{T}} T / n \le 1/2$, so the positive part drops out and $\lvert \log(1 + u_{ij}) - u_{ij} \rvert \le u_{ij}^2$ gives $\log H_t(v,i) = t \cdot x(v,i) + o_T(1)$ uniformly on $B_T$ across $t \in \mathcal{T}_{\mathrm{fin}}$. Exponentiating gives $\sup_{(v,i) \in B_T} \lvert H_t(v,i) - e^{t \cdot x(v,i)} \rvert \to 0$ as $n \to \infty$ at fixed $T$. By the first inequality in (2.11), $F_{c(v,i)}(x) + B(x) \ge C + P(x)$, which yields the lower bound on $B_T \setminus \Delta$

$$
S_n \ge \sum_{(v,i) \in B_T \setminus \Delta} \mu_v \mu_i \bigl(C + P(x(v,i))\bigr) - \gamma_n(T),
$$

where $\gamma_n(T) \to 0$ as $n \to \infty$ for fixed $T$. Using the disjoint partition $G \times G = (B_T \setminus \Delta) \sqcup B_T^c \sqcup (B_T \cap \Delta)$ together with $B_T \cap \Delta \subseteq \Delta$, we combine the Gram, tail, and diagonal estimates to obtain

$$
\begin{aligned} \sum_{(v,i) \in B_T \setminus \Delta} \mu_v \mu_i \bigl(C + P(x(v,i))\bigr) &\ge \sum_{(v,i) \in G \times G} \mu_v \mu_i \bigl(C + P(x(v,i))\bigr) - \sum_{(v,i) \in B_T^c} \mu_v \mu_i \lvert C + P(x(v,i)) \rvert\\ &\quad - \sum_{v \in G} \mu_v^2 \lvert C + P(x(v,v)) \rvert\\ &\ge C\mu(G)^2 - \frac{C_P}{T} - O(2^{-n}). \end{aligned}
$$

Putting the upper and lower bounds on $S_n$ together gives

$$
R_L + o(1) \ge S_n \ge C\mu(G)^2 - \frac{C_P}{T} - O(2^{-n}) - \gamma_n(T).
$$

Fix $T \ge 1$ first and take $\liminf_{n \to \infty}$; since $\mu(G) \to 1$, $O(2^{-n}) \to 0$, and $\gamma_n(T) \to 0$, we obtain

$$
R_L \ge C - \frac{C_P}{T}.
$$

Now let $T \to \infty$ to deduce $R_L \ge C$, contradicting $R_L \lt C$. This contradiction proves that $V \lt 1$ holds at every global maximum for some fixed $n_0$ depending only on the fixed data, completing the proof of (2.12). ∎

**Remark 2.6 (Clique avoidance along simultaneous walks).** If the $r$-edge-coloring on $W$ in Theorem 2.5 contains no monochromatic clique of order $k_a$ in color $a$ for each $a \in [r]$, then at any walk state $(X, (Y_j)_{j \in I})$ with step counts $(h_a)_{a=1}^r$, the $h_j$ pivots chosen in an active color $j \in I$ form a monochromatic clique of color $j$ disjoint from $Y_j$ and joined in color $j$ to every vertex of $Y_j$ (because the active row set always satisfies $X \subseteq Y_j$). Hence $Y_j$ avoids a clique of order $k_j - h_j$ in color $j$ and orders $k_a$ in all other colors $a \ne j$. This is why an upper bound on $\log\lvert Y_j \rvert$ that is linear in the remaining order $k_j - h_j$ in color $j$ matches the step price $u_j h_j$ directly.

## 3. Elementary bounds, retained profiles, and the bootstrapped profile

In this section we derive the base-level asymmetric profile estimates that feed the stacked hierarchy of Section 4. All logarithms are natural. Throughout, for an integer $r \ge 2$ and positive integer targets $a_1, \dots, a_r$, an avoiding $r$-coloring (or avoiding graph) of order $n \ge 0$ is an $r$-edge-coloring of the complete graph $K_n$ that contains no monochromatic clique $K_{a_c}$ in color $c$ for any $1 \le c \le r$. We adopt the convention that a single vertex forms a monochromatic clique $K_1$ in every color. Under this convention, whenever any target $a_c$ equals $1$, no nonempty avoiding graph exists, and every nonempty avoiding graph necessarily satisfies $a_c \ge 2$ for every color $c$.

### 3.1. Elementary neighborhood induction

We begin with the elementary entropy bound obtained by iterating single-vertex neighborhood partitions, together with its specializations to the initial segments and unbounded tails needed below.

**Lemma 3.1.** Let $r \ge 2$ be an integer, let $\beta_1, \dots, \beta_r$ be positive real numbers with $\sum_{c=1}^r \beta_c \le 1$, and let $a_1, \dots, a_r$ be positive integers.

- 1. Every avoiding $r$-coloring of order $m \ge 0$ with targets $(a_1, \dots, a_r)$ satisfies

  $$
  m + 1 \le \prod_{c=1}^r \beta_c^{-a_c}. \tag{3.1}
  $$

  In particular, if $m \ge 1$, then $\log m \lt \sum_{c=1}^r a_c \log(1/\beta_c)$.

- 2. Let $1 \le h \lt r$, assign target $k \ge 1$ to $h$ fixed colors and positive integer targets $\ell_i$ to the remaining $r - h$ free colors, and fix positive real weights $\lambda_i$ on the free colors with $\sum_i \lambda_i \le 1$. Write $t = \sum_i \ell_i / k$ and $W = \sum_i \ell_i \log(1/\lambda_i)$. If $P, K \gt 0$ satisfy $h e^{-P/h} + e^{-K} \le 1$, then every nonempty avoiding $r$-coloring of order $m$ satisfies

  $$
  \log m \lt P k + K \sum_i \ell_i + W = k(P + K t) + W. \tag{3.2}
  $$

  In particular, for $h = 1$ and $e^{-P} + e^{-K} \lt 1$, the bound (3.2) holds for all $t \gt 0$, including the initial segment $t \le 1/50$.

- 3. When $h = 1$ in the setting of item (2), if $P, K \gt 0$ satisfy $K \gt \log(11/10)$ and $P + 10K \gt \log 11 + 10\log(11/10)$, then every nonempty avoiding $r$-coloring of order $m$ with $t \ge 10$ satisfies (3.2).

*Proof.* We prove (3.1) by induction on $\sum_{c=1}^r a_c$. Since $r \ge 2$, the condition $\sum_{c=1}^r \beta_c \le 1$ with $\beta_c \gt 0$ implies $\beta_c \lt 1$ for every $c$. If $m = 0$, which includes every case in which some $a_c = 1$ by the $K_1$ convention, then $m + 1 = 1 \lt \prod_{c=1}^r \beta_c^{-a_c}$. Now assume $m \ge 1$, so that $a_c \ge 2$ for every $c$. Fix a vertex $v$ and let $N_c(v)$ be its open neighborhood in color $c$. The sets $N_1(v), \dots, N_r(v)$ partition the remaining $m - 1$ vertices. Because any monochromatic clique $K_{a_c - 1}$ of color $c$ inside $N_c(v)$ extends with $v$ to a monochromatic $K_{a_c}$, the induced coloring on $N_c(v)$ avoids the target vector obtained by decreasing $a_c$ to $a_c - 1 \ge 1$. Applying the induction hypothesis to each $N_c(v)$ and using $r \ge 2$, we obtain the sum estimate

$$
m + 1 \le m - 1 + r = \sum_{c=1}^r \bigl(\lvert N_c(v) \rvert + 1\bigr) \le \Bigl(\sum_{c=1}^r \beta_c\Bigr) \prod_{j=1}^r \beta_j^{-a_j} \le \prod_{j=1}^r \beta_j^{-a_j}.
$$

Taking natural logarithms when $m \ge 1$ gives $\log m \lt \log(m + 1) \le \sum_{c=1}^r a_c \log(1/\beta_c)$, establishing item (1).

For item (2), assign weight $\beta = e^{-P/h}$ to each of the $h$ fixed colors and weight $\beta_i = \lambda_i e^{-K}$ to each free color $i$. These weights are positive and satisfy

$$
h e^{-P/h} + \sum_i \lambda_i e^{-K} \le h e^{-P/h} + e^{-K} \le 1.
$$

Applying item (1) yields $\log m \lt h k (P/h) + \sum_i \ell_i (K + \log(1/\lambda_i)) = P k + K \sum_i \ell_i + W$, which is (3.2).

For item (3), set $L = \sum_i \ell_i \ge 10 k$, and apply item (1) with weight $1/11$ on the single fixed color and weights $(10/11)\lambda_i$ on the free colors. These weights are positive and sum to at most $1/11 + 10/11 = 1$, so we obtain

$$
\log m \lt k \log 11 + L \log(11/10) + W.
$$

Comparing the right-hand side with (3.2) gives the identity

$$
\begin{aligned} (P k + K L) - \bigl(k \log 11 + L \log(11/10)\bigr) &= k\bigl(P + 10K - \log 11 - 10\log(11/10)\bigr) \\ &\quad + (L - 10k)\bigl(K - \log(11/10)\bigr). \end{aligned}
$$

Since $k \ge 1$ and $L - 10k \ge 0$, both hypotheses on $P$ and $K$ ensure that this difference is strictly positive, proving (3.2). ∎

### 3.2. The retained four-level piecewise-affine hierarchy

We next construct a four-level family of continuous piecewise-affine profiles $F_1, F_2, F_3, F_4$ by iterating the one-column walk estimate of Theorem 2.2. This construction builds on the weighted book induction of Kim and Liu [18] and the scalar descent in the unrefereed note [20], while our proof below is self-contained.

Set $N = 180$ and $M = 10^{15}$. For each level $h \in \lbrace 1, 2, 3, 4\rbrace$, we specify a continuous piecewise-affine function $F_h : [0, 5 - h] \to (0, \infty)$ using integer multiples of $1/M$ lying in $[0, 12]$. An initial pair $(A_h, T_h)$ defines $F_h(t) = A_h + T_h t$ on the initial segment $[0, 9/N]$, and $(5 - h)N - 9$ cell rows continue $F_h$ across the cells $[(j - 1)/N, j/N]$ for $j = 10, 11, \dots, (5 - h)N$. Across the four levels $h = 1, 2, 3, 4$, there are $711$, $531$, $351$, and $171$ cell rows respectively, totaling $1{,}764$ cell rows in addition to the four initial pairs.

The finite certificate inequalities verified at level $h$ are as follows. On the initial segment $[0, 9/N]$, the parameters $(A_h, T_h)$ satisfy

$$
h e^{-A_h / h} + e^{-T_h} \lt 1. \tag{3.3}
$$

Each cell row $(s, x, P, L, p, y, z, K, W, Q)$ for the cell $[(j - 1)/N, j/N]$ prescribes the slope $s$ of $F_h$ on that cell together with local parameters satisfying

$$
0 \lt x, p, y, z \lt 1, \qquad h p + e^{-s} \lt 1, \qquad e^{-P} + e^{-K} \lt e^{-L}, \tag{3.4}
$$

together with $W = L = 0$ when $h = 1$. Setting $J = x/(1 - x) \gt 0$ and letting $D(p, z)$ be the divergence of Lemma 2.1, each cell row also satisfies the strict one-column price inequalities

$$
P \gt -\log p + \frac{-\log(1 - y) + y(1 - z)/z}{J}, \qquad (h - 1)e^{-W} + e^{-Q} \lt e^{-B}, \tag{3.5}
$$

where $B = -\log y - (1 - y)(1 - z) + J D(p, z)$. Define the prior support intercept $H = 0$ when $h = 1$, and for $h \in \lbrace 2, 3, 4\rbrace$ define

$$
H = \max_{0 \le u \le 6 - h} \lbrace F_{h - 1}(u) - L u\rbrace . \tag{3.6}
$$

Because $F_{h - 1}$ is affine on $[0, 9/N]$ and on each cell $[(i - 1)/N, i/N]$ for $10 \le i \le (6 - h)N$, the function $u \mapsto F_{h - 1}(u) - L u$ attains its maximum over $[0, 6 - h]$ at one of the tabulated nodes $\lbrace 0, 9/N, 10/N, \dots, (6 - h)N/N\rbrace$. Finally, at both endpoints $t \in \lbrace (j - 1)/N, j/N\rbrace$ of the cell, each row satisfies

$$
F_h(t) \gt x(H + P + K t) + (1 - x)\bigl((h - 1)W + Q t\bigr). \tag{3.7}
$$

Since both sides of (3.7) are affine in $t$ on $[(j - 1)/N, j/N]$, the strict inequality holds throughout the closed cell.

Observe three elementary consequences of (3.3)–(3.5). First, (3.3) forces $A_h \gt 0$ and $T_h \gt 0$, while $h p + e^{-s} \lt 1$ with $p \gt 0$ in (3.4) forces $s \gt 0$; combined with the table cap $12$, every slope of $F_h$ on $[0, 5 - h]$ lies in $(0, 12]$, so $F_h$ is positive and strictly increasing on $[0, 5 - h]$. Second, since $y, z \in (0, 1)$, we have $-\log y \gt 1 - y \gt (1 - y)(1 - z)$, and $D(p, z) \ge 0$ by Lemma 2.1, so $B \gt 0$. Consequently (3.5) forces $Q \gt B \gt 0$ at all levels $h \in \lbrace 1, 2, 3, 4\rbrace$, and $W \gt B \gt 0$ whenever $h \gt 1$. Third, (3.4) implies $P \gt L \ge 0$ and $K \gt L \ge 0$.

By a finite exact computation described in Section 8, there exists a four-level table of $1{,}764$ cell rows (together with four initial pairs) satisfying (3.3)–(3.7) for all $h \in \lbrace 1, 2, 3, 4\rbrace$ and $10 \le j \le (5 - h)N$, whose exact values at $t = 1$ for $h = 3$ and $h = 4$ satisfy

$$
\begin{aligned} F_3(1) &= \frac{985502622919100188}{180 \cdot 10^{15}} \lt \frac{54751}{10000} \lt \log\Bigl(\frac{2387}{10}\Bigr), \\ F_4(1) &= \frac{1446030039856607826}{180 \cdot 10^{15}} \lt \frac{80336}{10000} \lt \log 3083. \end{aligned} \tag{3.8}
$$

**Theorem 3.2.** Let $r \in \lbrace 3, 4, 5\rbrace$ and let $h$ be an integer satisfying $1 \le h \le 4$ and $h \lt r$. Designate $h$ colors as fixed colors and the remaining $r - h$ colors as free colors, and fix positive real weights $\lambda_i$ on the free colors with $\sum_i \lambda_i \le 1$. Let $F_h : [0, 5 - h] \to (0, \infty)$ be the verified continuous piecewise-affine profile described above. Then there exists a constant $C = C(h, r, (\lambda_i)) \ge 0$, independent of all targets, such that for every integer $k \ge 1$ and all positive integer targets $\ell_i$ on the free colors satisfying $t = \sum_i \ell_i / k \le 5 - h$, every nonempty avoiding $r$-coloring of order $m$ (avoiding $K_k$ in each fixed color and $K_{\ell_i}$ in each free color $i$) satisfies

$$
\log m \le E_h + C, \qquad E_h = k F_h(t) + \sum_i \ell_i \log(1/\lambda_i). \tag{3.9}
$$

*Proof.* We proceed by induction on $h$ for $1 \le h \le \min(4, r - 1)$. Fix $h$, $r \gt h$, and positive free-color weights $\lambda_i$ with $\sum_i \lambda_i \le 1$. (Notice that the proof uses only $r \gt h$ and $1 \le h \le 4$.) For positive integer targets, the ratio $t = \sum_i \ell_i / k$ is strictly positive.

If $t \le 9/N$, then (3.3) and Lemma 3.1(2) with $P = A_h$ and $K = T_h$ yield $\log m \lt k(A_h + T_h t) + \sum_i \ell_i \log(1/\lambda_i) = E_h$, so (3.9) holds on $(0, 9/N]$ with constant $0$.

Before considering cells with $t \gt 9/N$, we fix uniform parameters across the $(5 - h)N - 9$ cells $[(j - 1)/N, j/N]$ ($10 \le j \le (5 - h)N$). For each cell, by the strict inequality $h p + e^{-s} \lt 1$ in (3.4), choose $d \gt p$ such that $h d + e^{-s} \lt 1$, and set $c = (d - p)/4 \gt 0$. Notice that $p + 2c = (p + d)/2 \lt d \lt 1/h \le 1$ and $p + 3c = d - c$. Choose a uniform integer threshold $m_0 \ge 2$ over the finite table at level $h$ such that every cell satisfies

$$
m_0 \gt \max\Bigl\lbrace \frac{d}{c},\thickspace \frac{1 - h d}{1 - h d - e^{-s}}\Bigr\rbrace .
$$

For every nonempty avoiding graph of order $1 \le m \lt m_0$, since $F_h(t) \ge A_h \gt 0$ and $\sum_i \ell_i \log(1/\lambda_i) \ge 0$, we have $\log m - E_h \lt \log m_0$, uniformly in all targets. Because $m_0 \ge 2$, every graph with $m \ge m_0$ has $m - 1 \ge 1$, so dividing by $m - 1$ is well-defined in the density analysis below.

Next we establish a uniform page bound for every cell $((j - 1)/N, j/N]$ ($10 \le j \le (5 - h)N$) and every choice of one of the $h$ fixed colors, which we call red. Let $1 \le a \le k$ be an integer, and let $Y$ be a nonempty avoiding $r$-coloring avoiding $K_a$ in red, $K_k$ in each of the other $h - 1$ fixed colors, and $K_{\ell_i}$ in each free color $i$. We claim that there is a constant $C_{\mathrm{page}} \ge 0$, depending only on $h$, $r$, and $(\lambda_i)$ (and uniform over all cells, choices of red, and targets), such that

$$
\log\lvert Y \rvert \le H k + P a + K t k + \sum_i \ell_i \log(1/\lambda_i) + C_{\mathrm{page}}. \tag{3.10}
$$

To prove (3.10), consider the two cases $h = 1$ and $h \gt 1$. When $h = 1$, we have $W = L = 0$, $H = 0$, and $e^{-P} + e^{-K} \lt 1$ by (3.4). Applying Lemma 3.1(2) with red as the single fixed color of target $a$ and free weights $\lambda_i$ gives $\log\lvert Y \rvert \lt P a + K \sum_i \ell_i + \sum_i \ell_i \log(1/\lambda_i)$, which is (3.10) with constant $0$. When $h \gt 1$, regard red as an additional free color with weight $e^{L - P} \gt 0$, and assign each original free color $i$ the rescaled weight $\lambda_i e^{L - K} \gt 0$. By (3.4), these $r - (h - 1)$ positive weights sum to

$$
e^{L - P} + \sum_i \lambda_i e^{L - K} \le e^L(e^{-P} + e^{-K}) \lt 1.
$$

The new free-target ratio is $u = (a + \sum_i \ell_i)/k = t + a/k$, which satisfies $0 \lt u \le (5 - h) + 1 = 6 - h = 5 - (h - 1)$. Applying the induction hypothesis (3.9) at level $h - 1$ to $Y$ gives a constant $C'$ (depending on $h - 1$, $r$, and the rescaled weights) such that

$$
\log\lvert Y \rvert \le k F_{h - 1}(u) + a(P - L) + \sum_i \ell_i \bigl(K - L + \log(1/\lambda_i)\bigr) + C'.
$$

By (3.6), we have $F_{h - 1}(u) \le H + L u = H + L(t + a/k)$, so all terms involving $L$ cancel identically and yield

$$
k F_{h - 1}(u) - L a - L \sum_i \ell_i \le k(H + L u) - L k u = H k.
$$

Since there are finitely many cells at level $h$ and $h$ choices of red, only finitely many rescaled weight tuples arise for fixed $(\lambda_i)$. Taking $C_{\mathrm{page}}$ to be the maximum of $0$ and the resulting level-$(h - 1)$ constants proves (3.10).

Now take a nonempty avoiding graph $G$ of order $m \ge m_0$ with $t \in (9/N, 5 - h]$, and select the unique left-open, right-closed cell $((j - 1)/N, j/N]$ containing $t$ (at a shared endpoint $j/N$, we choose the cell to its left). Suppose first that some fixed color, called red, has average red degree divided by $m - 1$ at least $d$. Let $X = \lbrace v \in V(G) : d_{\mathrm{red}}(v) \ge (p + 2c)m\rbrace$, where $d_{\mathrm{red}}(v)$ is the red degree of $v$. If $\lvert X \rvert \lt c m$, then bounding $d_{\mathrm{red}}(v) \le m$ on $X$ and $d_{\mathrm{red}}(v) \lt (p + 2c)m$ outside $X$, and using $1 - p - 2c \gt 0$, we obtain the degree-sum bound

$$
\sum_{v \in V(G)} d_{\mathrm{red}}(v) \le \lvert X \rvert m + (m - \lvert X \rvert)(p + 2c)m = (p + 2c)m^2 + (1 - p - 2c)\lvert X \rvert m \lt (p + 3c)m^2.
$$

Because $m \ge m_0 \gt d/c$, we have $(p + 3c)m = (d - c)m \lt d(m - 1)$, contradicting that the average red degree is at least $d(m - 1)$. Hence $\lvert X \rvert \ge c m \gt 0$, so $X$ is nonempty and $\log\lvert X \rvert \ge \log m + \log c$.

Set $Y = V(G)$, so every vertex in $X$ has at least $(p + 2c)\lvert Y \rvert$ red neighbors in $Y$. We invoke Theorem 2.2 with designated color red, threshold $p$, density margins $f = 1$ and $2c \gt 0$, column weight $J = x/(1 - x)$, designated price $P$, and alternative prices $W$ for the remaining $h - 1$ fixed colors (empty when $h = 1$) and $Q + \log(1/\lambda_i)$ for each free color $i$. As observed above, $Q + \log(1/\lambda_i) \ge Q \gt B \gt 0$ (since $\lambda_i \le 1$) and $W \gt B \gt 0$ when $h \gt 1$. The inverse-exponential sum of all alternative prices is at most $(h - 1)e^{-W} + e^{-Q} \lt e^{-B}$ by (3.5) (at $h = 1$, the term $(h - 1)e^{-W}$ is absent). Thus all hypotheses (2.4) of Theorem 2.2 hold, and (2.5) yields a walk with $b \ge 0$ red pivots, $h_c \ge 0$ pivots in the remaining fixed colors, $h_i \ge 0$ pivots in the free colors, and a nonempty terminal page set $Y' \subseteq V(G)$ such that

$$
\log\lvert X \rvert + J \log\lvert Y \rvert \le J P b + W \sum_{c} h_c + \sum_i \bigl(Q + \log(1/\lambda_i)\bigr) h_i + J \log\lvert Y' \rvert + C_{\mathrm{walk}},
$$

where $C_{\mathrm{walk}}$ depends only on the cell data, $r$, and $(\lambda_i)$. Because the $b$ red pivots form a red clique completely joined in red to the nonempty set $Y'$, the set $Y'$ avoids $K_a$ in red with $a = k - b \ge 2 \ge 1$ (by the $K_1$ convention) while preserving all other targets. Likewise, the pivots of each alternative color form a monochromatic clique, so $h_c \le k - 1 \lt k$ and $h_i \le \ell_i - 1 \lt \ell_i$. Since all alternative prices are positive, the alternative pivot charges total at most

$$
k\bigl((h - 1)W + Q t\bigr) + \sum_i \ell_i \log(1/\lambda_i).
$$

Substituting (3.10) with $a = k - b$ cancels $+J P b$ and $-J P b$ identically. Using $\log\lvert X \rvert \ge \log m + \log c$ and $\log\lvert Y \rvert = \log m$, we obtain

$$
\begin{aligned} (1 + J)\log m &\le J\Bigl(H k + P k + K t k + \sum_i \ell_i \log(1/\lambda_i) + C_{\mathrm{page}}\Bigr) \\ &\quad + k\bigl((h - 1)W + Q t\bigr) + \sum_i \ell_i \log(1/\lambda_i) + C_{\mathrm{walk}} - \log c. \end{aligned}
$$

Since $J/(1 + J) = x$ and $1/(1 + J) = 1 - x$, dividing by $1 + J$ gives

$$
\log m \le k\Bigl(x(H + P + K t) + (1 - x)\bigl((h - 1)W + Q t\bigr)\Bigr) + \sum_i \ell_i \log(1/\lambda_i) + C_{\mathrm{exit}},
$$

where $C_{\mathrm{exit}} = \max_{\mathrm{cells}}\bigl(x C_{\mathrm{page}} + (1 - x)(C_{\mathrm{walk}} - \log c)\bigr)$ is uniform across all cells and targets. By (3.7) on $[(j - 1)/N, j/N]$, the first term is strictly less than $k F_h(t)$, so $\log m - E_h \le C_{\mathrm{exit}}$.

It remains to treat the low-density case in which $m \ge m_0$, $t \in ((j - 1)/N, j/N] \subseteq (9/N, 5 - h]$, and all $h$ fixed colors have average degree divided by $m - 1$ strictly less than $d$. Then the average number of free-color neighbors per vertex strictly exceeds $(1 - h d)(m - 1)$. By our choice $m \ge m_0 \gt (1 - h d)/(1 - h d - e^{-s})$, we have $(1 - h d)(m - 1) \gt e^{-s} m$. Hence some vertex $v \in V(G)$ has strictly more than $e^{-s} m \ge (\sum_i \lambda_i) e^{-s} m$ free-color neighbors, so some free color $i$ has open neighborhood $N_i(v)$ of integer order

$$
m' = \lvert N_i(v) \rvert \gt \lambda_i e^{-s} m \gt 0.
$$

Thus $1 \le m' \lt m$ with no rounding loss. Replacing $G$ by $G' = G[N_i(v)]$ reduces the target $\ell_i$ to $\ell_i - 1$ while keeping all other targets fixed. Because $G'$ is nonempty, the $K_1$ convention forces $\ell_i - 1 \ge 2 \ge 1$, so all targets remain positive integers. Setting $t' = t - 1/k \in (0, t)$ and writing $\Delta(G) = \log m - E_h$, we have $\log m - \log m' \lt s + \log(1/\lambda_i)$ and $E_h - E_h' = k(F_h(t) - F_h(t')) + \log(1/\lambda_i)$, so the excess difference satisfies

$$
\Delta(G) - \Delta(G') \lt s - k\bigl(F_h(t) - F_h(t')\bigr).
$$

If $t' \ge (j - 1)/N$, then both $t'$ and $t$ lie in the closed cell $[(j - 1)/N, j/N]$, where $F_h$ has exact slope $s$; thus $k(F_h(t) - F_h(t')) = s$ and $\Delta(G) - \Delta(G') \lt 0$. In particular, landing on the left endpoint $(j - 1)/N$ of the current cell without strictly crossing an interior node introduces no loss. If instead $t' \lt (j - 1)/N$, then the open interval $(t', t)$ strictly contains the interior node $(j - 1)/N$ (and possibly additional interior nodes when $1/k \gt 1/N$ spans multiple cells). Since every slope of $F_h$ on $[0, 5 - h]$ lies in $(0, 12]$, the function $F_h$ is strictly increasing, so $F_h(t) - F_h(t') \gt 0$ and $\Delta(G) - \Delta(G') \lt s \le 12$.

Iterating this low-density step as long as $m \ge m_0$, $t \gt 9/N$, and all $h$ fixed densities stay below $d$ produces a sequence of nonempty avoiding graphs $G = G_0, G_1, \dots, G_q$ with strictly decreasing free-target sums and strictly decreasing ratios $t = t_0 \gt t_1 \gt \dots \gt t_q \gt 0$. Because the sum of free targets drops by $1$ at each step, the chain terminates at a graph $G_q$ with either $m_q \lt m_0$ (excess $\lt \log m_0$), $t_q \le 9/N$ (excess $\lt 0$), or a high-density exit (excess $\le C_{\mathrm{exit}}$). The open intervals $(t_{u + 1}, t_u)$ ($0 \le u \lt q$) are pairwise disjoint, and every step incurring a positive loss strictly contains at least one of the $(5 - h)N - 9$ interior nodes $\lbrace 9/N, 10/N, \dots, ((5 - h)N - 1)/N\rbrace$ in $(0, 5 - h)$. Hence at most $(5 - h)N - 9$ steps incur any loss, even when individual steps cross multiple cells. Summing the excess differences yields

$$
\Delta(G) \le \max(0, \log m_0, C_{\mathrm{exit}}) + 12\bigl((5 - h)N - 9\bigr),
$$

completing the induction and proving (3.9). ∎

**Remark 3.3.** For $r \in \lbrace 4, 5\rbrace$, applying Theorem 3.2 at $h = r - 1$ with a single free color of target $k$ and weight $\lambda = 1$ (so $t = 1$) to an avoiding $r$-coloring of order $m = R_r(k) - 1 \ge 1$ ($k \ge 2$) yields

$$
\log R_r(k) \le \log\bigl(R_r(k) - 1\bigr) + \log 2 \le k F_{r - 1}(1) + C + \log 2.
$$

By (3.8), absorbing the additive constant for sufficiently large $k$ gives the baseline bounds $R_4(k) \le e^{(54751/10000)k} \lt (2387/10)^k$ and $R_5(k) \le e^{(80336/10000)k} \lt 3083^k$ (with no effective threshold for $k$). Both bounds are improved by the stacked hierarchy of Section 4, which uses the full four-level family $F_1, F_2, F_3, F_4$ for $r \in \lbrace 3, 4, 5\rbrace$ as part of its page catalog.

### 3.3. The bootstrapped one-column profile

At level $h = 1$, a stronger profile on $[0, 10]$ can be established by allowing a piecewise-affine function $F$ to bound its own residual pages. Because the residual page of a one-column walk retains the exact same designated color, free colors, free targets, and free weights, no weight drift occurs, and truncating at bounded graph order $N$ yields a uniform contraction even when a walk makes zero designated progress and leaves the entire graph as its terminal page.

**Lemma 3.4.** Fix an integer $r \ge 2$ and positive real weights $\lambda_2, \dots, \lambda_r$ with $\sum_{i=2}^r \lambda_i \le 1$. Let $F : [0, 10] \to (0, \infty)$ be a continuous piecewise-affine function given by $F(t) = A + S t$ on $[0, 1/50]$ with $A, S \gt 0$, and continued with positive slopes $s_j \gt 0$ on $R \ge 1$ cells $[u_{j - 1}, u_j]$ ($1 \le j \le R$) whose endpoints satisfy $1/50 = u_0 \lt u_1 \lt \dots \lt u_R = 10$. Suppose that:

- 1. $e^{-A} + e^{-S} \lt 1$;

- 2. for every row $j \in \lbrace 1, \dots, R\rbrace$, there exist positive real parameters $(J_j, P_j, K_j, y_j, z_j)$ with $y_j, z_j \in (0, 1)$ such that, setting $p_j = 1 - e^{-s_j} \in (0, 1)$ and $B_j = -\log y_j - (1 - y_j)(1 - z_j) + J_j D(p_j, z_j)$, we have the strict price inequality

  $$
  J_j(P_j + \log p_j) \gt -\log(1 - y_j) + \frac{y_j(1 - z_j)}{z_j}, \tag{3.11}
  $$

  the strict cell inequality at both endpoints $u \in \lbrace u_{j - 1}, u_j\rbrace$,

  $$
  (1 + J_j)F(u) \gt J_j(P_j + K_j u) + B_j u, \tag{3.12}
  $$

  and either $e^{-P_j} + e^{-K_j} \lt 1$ or all three conditions

  $$
  \begin{aligned} F(u) &\le P_j + K_j u \qquad \text{for every node } u \in \lbrace 0, 1/50, u_1, \dots, u_R\rbrace , \\ K_j &\gt \log(11/10), \qquad P_j + 10 K_j \gt \log 11 + 10\log(11/10). \end{aligned} \tag{3.13}
  $$

For each integer $N \ge 1$, let $\mathcal{G}_N$ denote the family of pairs $(G, (k, \ell_2, \dots, \ell_r))$ where $k, \ell_2, \dots, \ell_r$ are positive integers satisfying $t = \sum_{i=2}^r \ell_i / k \le 10$ and $G$ is a nonempty avoiding $r$-coloring of order $n \in \lbrace 1, \dots, N\rbrace$ (avoiding $K_k$ in color $1$ and $K_{\ell_i}$ in color $i$ for $2 \le i \le r$). Write $W = \sum_{i=2}^r \ell_i \log(1/\lambda_i)$ and define

$$
C_N = \sup\bigl(\lbrace 0\rbrace \cup \lbrace \log n - k F(t) - W : (G, (k, \ell_2, \dots, \ell_r)) \in \mathcal{G}_N\rbrace \bigr). \tag{3.14}
$$

Then $C_N$ is finite and attained as a maximum, and there exists a constant $C' \ge 0$, independent of $N$ and of all targets, such that

$$
C_N \le c C_N + C', \qquad c = \max_{1 \le j \le R} \frac{J_j}{1 + J_j} \lt 1. \tag{3.15}
$$

In particular, $C_N \le C' / (1 - c)$ uniformly for every integer $N \ge 1$.

*Proof.* Because $A \gt 0$ and all slopes $S, s_1, \dots, s_R$ are strictly positive, $F$ is strictly increasing on $[0, 10]$ and satisfies $F(t) \ge F(0) = A \gt 0$. Since $\lambda_i \in (0, 1]$, we also have $W \ge 0$. For every element of $\mathcal{G}_N$, the excess satisfies

$$
\log n - k F(t) - W \le \log N - k A.
$$

Hence $0 \le C_N \le \log N \lt \infty$. Moreover, any pair in $\mathcal{G}_N$ with positive excess must satisfy $1 \le k \lt (\log N)/A$ and $\sum_{i=2}^r \ell_i \le 10 k$, leaving only finitely many admissible target tuples and orders $n \le N$. Thus the supremum in (3.14) is attained as a maximum.

We first set the row margins in explicit quantifier order. Fix a row $j \in \lbrace 1, \dots, R\rbrace$ with cell $[u_{j - 1}, u_j]$, where $0 \lt 1/50 \le u_{j - 1} \lt u_j \le 10$. First define the positive cell margin

$$
\delta_j = \min_{u \in \lbrace u_{j - 1}, u_j\rbrace } \bigl((1 + J_j)F(u) - J_j(P_j + K_j u) - B_j u\bigr) \gt 0,
$$

which is strictly positive by (3.12), and choose $\varepsilon_j \in (0, \delta_j / u_j)$. Then the perturbed cell inequality

$$
(1 + J_j)F(u) \gt J_j(P_j + K_j u) + (B_j + \varepsilon_j)u \tag{3.16}
$$

holds strictly at both endpoints $u_{j - 1}$ and $u_j$, and hence throughout $[u_{j - 1}, u_j]$ by affinity. Next choose $\rho_j \in (0, p_j / 3)$ depending on $\varepsilon_j$: since $p_j \in (0, 1)$ and the functions $p \mapsto \log p$ and $p \mapsto D(p, z_j)$ are continuous at $p_j$, we may pick $\rho_j \in (0, p_j / 3)$ small enough that $p_j' = p_j - 3\rho_j \in (0, p_j)$ satisfies both the perturbed price inequality

$$
J_j(P_j + \log p_j') \gt -\log(1 - y_j) + \frac{y_j(1 - z_j)}{z_j}
$$

and the perturbed divergence bound

$$
B_j' := -\log y_j - (1 - y_j)(1 - z_j) + J_j D(p_j', z_j) \lt B_j + \varepsilon_j.
$$

Since $y_j, z_j \in (0, 1)$, we have $-\log y_j \gt 1 - y_j \gt (1 - y_j)(1 - z_j)$ and $D(p_j, z_j) \ge 0$ by Lemma 2.1, so $B_j \gt 0$. Define the free-color prices $b_i = B_j + \varepsilon_j + \log(1/\lambda_i)$ for $2 \le i \le r$. Each $b_i$ is strictly positive, and their inverse-exponential sum satisfies

$$
\sum_{i=2}^r e^{-b_i} = \Bigl(\sum_{i=2}^r \lambda_i\Bigr) e^{-(B_j + \varepsilon_j)} \le e^{-(B_j + \varepsilon_j)} \lt e^{-B_j'}.
$$

Thus all hypotheses (2.4) of Theorem 2.2 hold strictly at threshold $p_j'$ with parameters $(y_j, z_j, J_j, P_j, (b_i))$. Both $\varepsilon_j$ and $\rho_j$ depend only on row $j$.

Now fix a uniform integer threshold $n_0 \ge 2$ over the finite set of $R$ rows by setting

$$
n_0 = \max\Bigl\lbrace 2,\thickspace \max_{1 \le j \le R} \bigl(\lfloor p_j / \rho_j \rfloor + 1\bigr),\thickspace \max_{1 \le j \le R} \bigl(\lfloor 1 + e^{-s_j}/\rho_j \rfloor + 1\bigr)\Bigr\rbrace .
$$

This small-order threshold is placed before any division by $n - 1$: for every element of $\mathcal{G}_N$ with order $1 \le n \lt n_0$ (including $n = 1$), since $F(t) \ge A \gt 0$ and $W \ge 0$, the excess satisfies $\log n - k F(t) - W \lt \log n_0$. Similarly, whenever $t \le 1/50$, condition (1) and Lemma 3.1(2) with $h = 1$, $P = A$, and $K = S$ yield $\log n \lt k(A + S t) + W = k F(t) + W$, so the excess is negative.

Fix an arbitrary element $(G, (k, \ell_2, \dots, \ell_r)) \in \mathcal{G}_N$ with $n \ge n_0$ (hence $n - 1 \ge 1$) and $t \in (1/50, 10]$. Let $j \in \lbrace 1, \dots, R\rbrace$ be the unique row whose left-open, right-closed cell $(u_{j - 1}, u_j]$ contains $t$. For readability, drop the subscript $j$ on the parameters of row $j$, writing $p' = p - 3\rho$.

Suppose first that the average color-$1$ degree divided by $n - 1$ is at least $p - \rho$. Since $n \ge n_0 \gt p / \rho \gt (p - \rho)/\rho$, dividing by $n$ instead of $n - 1$ gives

$$
\frac{1}{n} \sum_{v \in V(G)} \frac{d_1(v)}{n} \ge (p - \rho)\frac{n - 1}{n} = p - \rho - \frac{p - \rho}{n} \gt p - 2\rho.
$$

Let $\theta$ be the fraction of vertices $v \in V(G)$ with $d_1(v) \ge (p - \frac{5}{2}\rho)n = (p' + \frac{\rho}{2})n$. Because $d_1(v) \lt n$ for all $v$ and $p - \frac{5}{2}\rho \gt p - 3\rho \gt 0$, we obtain

$$
p - 2\rho \lt \theta + (1 - \theta)\Bigl(p - \frac{5}{2}\rho\Bigr) \le \theta + p - \frac{5}{2}\rho,
$$

and hence $\theta \gt \rho / 2$. Applying Theorem 2.2 with overlapping sets $X = Y = V(G)$, threshold $p' = p - 3\rho$, and density parameters $f = d = \rho/2 \gt 0$, equation (2.5) yields a walk with $b \ge 0$ designated color-$1$ pivots, $h_i \ge 0$ pivots in each free color $i \in \lbrace 2, \dots, r\rbrace$, and a nonempty terminal page set $Y' \subseteq V(G)$ such that

$$
(1 + J)\log n = \log\lvert X \rvert + J \log\lvert Y \rvert \le J P b + \sum_{i=2}^r \bigl(B + \varepsilon + \log(1/\lambda_i)\bigr) h_i + J \log\lvert Y' \rvert + C_{\mathrm{walk}}(j), \tag{3.17}
$$

where $C_{\mathrm{walk}}(j)$ depends only on row $j$, $r$, and $(\lambda_i)$, and is independent of $G$, $n$, $N$, and all targets. By the clique extension property in Theorem 2.2, the $b$ color-$1$ pivots form a color-$1$ clique completely joined in color $1$ to $Y'$, so nonemptiness of $Y'$ forces $a = k - b \ge 2 \ge 1$ (by the $K_1$ convention), and $Y'$ avoids $K_a$ in color $1$ and $K_{\ell_i}$ in each free color $i$. Likewise, $h_i \le \ell_i - 1 \lt \ell_i$ for every $i \in \lbrace 2, \dots, r\rbrace$. Notice that $1 \le \lvert Y' \rvert \le n \le N$ holds even if $b = 0$ and $Y' = V(G)$ has full order $\lvert Y' \rvert = n = N$. Moreover, the residual page $Y'$ has the exact same free colors $\lbrace 2, \dots, r\rbrace$, the same free targets $\ell_2, \dots, \ell_r$, and the same fixed free weights $\lambda_2, \dots, \lambda_r$, so $W$ is unchanged and no weight drift occurs.

Set $t' = \sum_{i=2}^r \ell_i / a \gt 0$. We verify that the residual page bound

$$
\log\lvert Y' \rvert \le P a + K k t + W + C_N \tag{3.18}
$$

holds in all three cases of condition (2), including when $b = 0$ and $\lvert Y' \rvert = n = N$:

- If $e^{-P} + e^{-K} \lt 1$, then Lemma 3.1(2) gives $\log\lvert Y' \rvert \lt P a + K \sum_{i=2}^r \ell_i + W$, which implies (3.18) since $C_N \ge 0$.

- If (3.13) holds and $t' \ge 10$, then Lemma 3.1(3) gives $\log\lvert Y' \rvert \lt P a + K \sum_{i=2}^r \ell_i + W$, which again implies (3.18) since $C_N \ge 0$.

- If (3.13) holds and $t' \lt 10$, then $(Y', (a, \ell_2, \dots, \ell_r))$ belongs to $\mathcal{G}_N$ with the same fixed weights $\lambda_2, \dots, \lambda_r$. Because both $F$ and $u \mapsto P + K u$ are affine on $[0, 1/50]$ and on every cell $[u_{m - 1}, u_m]$, the node inequalities in (3.13) (including the node $u = 0$, which covers $(0, 1/50]$) imply $F(t') \le P + K t'$. Applying the definition (3.14) of $C_N$ to $Y'$ therefore yields

  $$
  \log\lvert Y' \rvert \le a F(t') + W + C_N \le a(P + K t') + W + C_N = P a + K k t + W + C_N.
  $$

Substituting (3.18) (with $a = k - b$) and $h_i \lt \ell_i$ into (3.17) cancels $+J P b$ and $-J P b$ identically, yielding

$$
(1 + J)\log n \le k\bigl(J(P + K t) + (B + \varepsilon)t\bigr) + (1 + J)W + J C_N + C_{\mathrm{walk}}(j).
$$

Using (3.16) on $[u_{j - 1}, u_j]$ and dividing by $1 + J \gt 0$ (using $C_N \ge 0$), we obtain the contracted excess bound

$$
\log n - k F(t) - W \le \frac{J}{1 + J} C_N + \frac{C_{\mathrm{walk}}(j)}{1 + J} \le c C_N + C_{\mathrm{walk}},
$$

where $C_{\mathrm{walk}} = \max_{1 \le m \le R} C_{\mathrm{walk}}(m)/(1 + J_m)$ is independent of $N$ and of all targets. This contraction requires no strict decrease in page size because $\log\lvert X \rvert = \log n$ contributes $+1$ to $(1 + J)$ without carrying $C_N$.

Suppose instead that $(G, (k, \ell_2, \dots, \ell_r)) \in \mathcal{G}_N$ has $n \ge n_0$, $t \in (u_{j - 1}, u_j] \subseteq (1/50, 10]$, and average color-$1$ degree divided by $n - 1$ strictly less than $p - \rho$. Then the average number of free-color neighbors per vertex strictly exceeds $(1 - p + \rho)(n - 1) = (e^{-s} + \rho)(n - 1) \gt e^{-s} n$, where the last inequality follows from $n \ge n_0 \gt 1 + e^{-s}/\rho$. Hence some vertex $v \in V(G)$ has strictly more than $e^{-s} n \ge (\sum_{i=2}^r \lambda_i) e^{-s} n$ free-color neighbors, so some free color $i \in \lbrace 2, \dots, r\rbrace$ has open neighborhood of integer order

$$
n' = \lvert N_i(v) \rvert \gt \lambda_i e^{-s} n \gt 0.
$$

Thus $1 \le n' \lt n \le N$ with no rounding loss, and $G' = G[N_i(v)]$ avoids the targets with $\ell_i$ reduced to $\ell_i - 1$. By the $K_1$ convention, nonemptiness of $G'$ ensures $\ell_i - 1 \ge 2 \ge 1$, so $G'$ with the reduced targets lies in $\mathcal{G}_N$. Writing $t' = t - 1/k \in (0, t)$ and $E(G) = \log n - k F(t) - W$, we have $\log n - \log n' \lt s + \log(1/\lambda_i)$ and $W - W' = \log(1/\lambda_i)$, giving

$$
E(G) - E(G') \lt s - k\bigl(F(t) - F(t')\bigr).
$$

If $t' \ge u_{j - 1}$, then both $t'$ and $t$ lie in the closed cell $[u_{j - 1}, u_j]$ where $F$ has exact slope $s$, so $k(F(t) - F(t')) = s$ and $E(G) - E(G') \lt 0$. In particular, landing on the left endpoint $u_{j - 1}$ of the current cell without strictly crossing an interior node introduces no loss. If $t' \lt u_{j - 1}$, then $t' \lt u_{j - 1} \lt t$, so the open interval $(t', t)$ strictly contains at least one of the $R$ interior nodes $\lbrace 1/50, u_1, \dots, u_{R - 1}\rbrace \subset (0, 10)$ (including the interior knot $u_0 = 1/50$, and possibly several nodes when $1/k$ spans multiple cells). Since $F$ is strictly increasing on $[0, 10]$, we have $F(t) - F(t') \gt 0$ and hence

$$
E(G) - E(G') \lt s \le s_{\max} := \max_{1 \le m \le R} s_m.
$$

Iterating this low-density step while $n \ge n_0$, $t \gt 1/50$, and the color-$1$ density stays below the current cell threshold $p_j - \rho_j$ produces a chain in $\mathcal{G}_N$ whose free-target sum $\sum_{i=2}^r \ell_i$ decreases by $1$ at each step and whose ratios strictly decrease. The chain terminates at a graph with either $n \lt n_0$ (excess $\lt \log n_0$), $t \le 1/50$ (excess $\lt 0$), or high color-$1$ density (excess $\le c C_N + C_{\mathrm{walk}}$). Because $c C_N \ge 0$, the terminal excess is at most $c C_N + \max(0, \log n_0, C_{\mathrm{walk}})$ in all three cases. The open intervals $(t', t)$ along the chain are pairwise disjoint, and each loss-incurring step strictly contains at least one of the $R$ interior nodes $\lbrace 1/50, u_1, \dots, u_{R - 1}\rbrace$ in $(0, 10)$, so at most $R$ steps incur any loss, even when single steps cross multiple cells. Setting

$$
C' = R s_{\max} + \max(0, \log n_0, C_{\mathrm{walk}}),
$$

which is nonnegative and independent of $N$ and of all targets, we obtain $E(G) \le c C_N + C'$ for every element of $\mathcal{G}_N$. Taking the supremum over $\mathcal{G}_N$ together with $0$ yields (3.15). Since $C_N \lt \infty$ and $c \lt 1$, rearranging gives $C_N \le C' / (1 - c)$ uniformly for every $N \ge 1$. ∎

Before stating the verified bootstrapped profile, we record the exact monotonicity governing the directed rational verification of (3.11) and (3.12) in Section 8. For $0 \lt p, z \lt 1$, put $q = p + (1 - p)z = 1 - (1 - p)(1 - z) \in (p, 1)$, so that $D(p, z) = q \log(q/p) + (1 - q)\log(1 - z)$. Differentiating in $p$ gives the exact derivative

$$
\frac{\partial D}{\partial p}(p, z) = (1 - z)\log\Bigl(\frac{q}{p(1 - z)}\Bigr) - \frac{z}{p} = (1 - z)\bigl(\log(1 + \xi) - \xi\bigr) \lt 0, \qquad \xi = \frac{z}{(1 - z)p} \gt 0, \tag{3.19}
$$

consistent with Lemma 2.1. Therefore, replacing $p = 1 - e^{-s}$ by a valid rational lower bound $p^- \in (0, p]$ (formed from a rational upper bound on $e^{-s}$) decreases $\log p$ and increases $D(p, z)$, which makes both (3.11) and (3.12) (for $u \gt 0$) strictly harder to satisfy. Moreover, because both weights $q$ and $1 - q$ in $D(p, z)$ are positive, substituting rational upper bounds for both $\log(q/p)$ and the negative logarithm $\log(1 - z)$ yields a valid rational upper bound on $D(p, z)$, and combining this with a rational upper bound on $-\log y$ gives a valid rational upper bound on $B$.

**Theorem 3.5.** Fix an integer $r \ge 2$ (in particular, $r \in \lbrace 3, 4, 5\rbrace$) and positive real weights $\lambda_2, \dots, \lambda_r$ satisfying $\sum_{i=2}^r \lambda_i \le 1$. There exists a continuous, strictly increasing piecewise-affine function $F : [0, 10] \to (0, \infty)$ defined at scale $M = 10^{10}$ by $F(t) = A + S t$ on $[0, 1/50]$ with

$$
A = \frac{198026373}{10^{10}} = 0.0198026373, \qquad S = \frac{39318256327}{10^{10}} = 3.9318256327,
$$

and $163$ cell rows on $(1/50, 10]$ generating $165$ exact rational nodes (including $0$, $1/50$, the exact knot $4$, and $10$) with exact node heights

$$
\begin{aligned} F(0) &= 0.0198026373, & F(1/50) &= 0.098439149954, \\ F(4) &= 2.503637927164, & F(10) &= 3.427905901404, \end{aligned}
$$

together with a constant $C = C(r, (\lambda_i)) \ge 0$, independent of all targets, such that for every tuple of positive integers $(k, \ell_2, \dots, \ell_r)$ with $t = \sum_{i=2}^r \ell_i / k \le 10$, every nonempty avoiding $r$-coloring of order $n$ (avoiding $K_k$ in color $1$ and $K_{\ell_i}$ in color $i$ for $2 \le i \le r$) satisfies

$$
\log n \le k F(t) + \sum_{i=2}^r \ell_i \log(1/\lambda_i) + C. \tag{3.20}
$$

*Proof.* By a finite exact computation described in Section 8 (using the conservative rounding directions justified by (3.19)), there is a $163$-row table at scale $M = 10^{10}$ with strictly increasing endpoints from $u_0 = 1/50$ to $u_{163} = 10$ and strictly positive slopes that defines a continuous piecewise-affine function $F : [0, 10] \to (0, \infty)$ with $165$ exact rational nodes, attains the exact values stated above at the nodes $0$, $1/50$, $4$, and $10$, satisfies $e^{-A} + e^{-S} \lt 1$, and satisfies all inequalities (3.11)–(3.13) of Lemma 3.4: $85$ rows pass the direct entropy test $e^{-P_j} + e^{-K_j} \lt 1$, and the remaining $78$ rows pass (3.13) across all $165$ nodes and at the tail cutoff $10$. Its contraction factor is

$$
c = \max_{1 \le j \le 163} \frac{J_j}{1 + J_j} = \frac{137857142857}{142857142857} \lt 0.965 \lt 1.
$$

Applying Lemma 3.4 yields a constant $C = C' / (1 - c) \ge 0$, independent of $N$ and of all targets, such that $C_N \le C$ for every integer $N \ge 1$. For any nonempty avoiding $r$-coloring of order $n \ge 1$ with $t \le 10$, setting $N = n$ gives $\log n - k F(t) - W \le C_n \le C$, which establishes (3.20). ∎

In Section 4, the bootstrapped profile $F$ of Theorem 3.5 is restricted to $[0, 4]$ (where $t = 4$ is already an exact node of the table) and combined with the level-$1$ profile $F_1$ of Theorem 3.2 to supply tighter page lines at the base of the stacked hierarchy.

## 4. The stacked hierarchy and fixed-color bounds

In this section we combine the walk estimates of Section 2, the piecewise-affine profiles of Section 3, and the pointwise polynomial certificates of Section 5 into a $95$-stage asymmetric hierarchy. Every logarithm is natural. Throughout, we maintain the avoiding-graph convention of Section 3: an *avoiding graph* for a tuple of positive integer clique targets is a complete edge-colored graph containing no monochromatic clique of the prescribed order in any color. Because a single vertex forms a monochromatic $K_1$ in every color, no nonempty avoiding graph exists when any target equals $1$. The finite exact inequalities referenced below are verified in exact integer and rational arithmetic by two independent implementations described in Section 8.

### 4.1. Stages, acyclic dependencies, and the page-line catalog

Fix a palette size $r \in \lbrace 3,4,5\rbrace$ and a level $h$ with $2 \le h \le 5$ and $h \le r$. Assign $h$ colors the common target $k \ge 1$; we call these the *fixed colors*. Assign the remaining $r - h$ colors, called the *free colors*, positive integer targets $\ell_1, \dots, \ell_{r-h}$ together with fixed positive real weights $\lambda_1, \dots, \lambda_{r-h}$ satisfying $\sum_{j=1}^{r-h} \lambda_j \le 1$. Define the normalized free-target sum $t$ and weight sum $W$ by

$$
t = \frac{1}{k}\sum_{j=1}^{r-h} \ell_j \le 5 - h, \qquad W = \sum_{j=1}^{r-h} \ell_j \log\frac{1}{\lambda_j}, \tag{4.1}
$$

taking $t = W = 0$ when $h = r$ (so there are no free colors). For fixed weights, a level-$h$ affine claim with output pair $(S, A)$ asserts that there exists a finite constant $C$ (depending on the stage, $r$, and the weights, but independent of $k, \ell_1, \dots, \ell_{r-h}$, and $n$) such that every nonempty avoiding graph of order $n$ satisfying $t \le 5 - h$ obeys

$$
\log n \le k(A + S t) + W + C. \tag{4.2}
$$

When $S \gt 0$, we claim (4.2) for every $r \in \lbrace 3,4,5\rbrace$ with $r \gt h$. When $S = 0$, we claim (4.2) only for $r = h$.

Each stage of the hierarchy is encoded by a tuple $(h, T, H, s, \mathcal{T}, S, A)$, where $h \in \lbrace 2,3,4,5\rbrace$, the scalars $T, H, s, S, A$ are nonnegative rationals (stored in the witness as exact integer multiples of $10^{-8}$) with $H, A, s \gt 0$, and $\mathcal{T}$ is a finite binary subdivision tree of the $h$-dimensional ordered simplex of sum $s$. Here $(T, H)$ specifies the local high-density bound obtained at exit from the density induction, while $(S, A)$ specifies the global output bound (4.2). Stages fall into two disjoint classes.

- 1. *Support stages* ($S \gt 0$): we require $2 \le h \le 4$, $0 \lt T \le S$, and $s + e^{-S} \le 1$. If $S = T$, we require $A = H$. If $S \gt T$, we require a strictly preceding certified output pair $(S_0, A_0)$ at the same level $h$ satisfying

  $$
  S_0 \gt S, \qquad A(S_0 - T) \ge A_0(S - T) + H(S_0 - S). \tag{4.3}
  $$

- 2. *Diagonal stages* ($S = 0$): we require $h \in \lbrace 3,4,5\rbrace$, $T = 0$, $s = 1$, and $A = H$.

The full certificate consists of $95$ stages, indexed $0$ through $94$, arranged in a strictly acyclic order:

- indices $0$ through $58$: $59$ two-fixed-color support stages ($h = 2$, with $S = T$ at index $0$ and $S \gt T$ at indices $1$ through $58$);

- indices $59$ through $83$: $25$ three-fixed-color support stages ($h = 3$, with $S = T$ at index $59$ and $S \gt T$ at indices $60$ through $83$);

- index $84$: one three-color diagonal stage ($h = r = 3$, $117$ leaves);

- indices $85$ through $92$: $8$ four-fixed-color support stages ($h = 4$, six with $S = T$ and two with $S \gt T$);

- index $93$: one four-color diagonal stage ($h = r = 4$, $78$ leaves);

- index $94$: one five-color diagonal stage ($h = r = 5$, $34$ leaves).

Across all $95$ trees there are $2576$ leaves in total, with maximum tree depth $22$.

Three strict dependency rules enforce acyclicity and domain validity. First, only the certified positive-slope output pair $(S, A)$ of a support stage is added to the pool of available level-$h$ lines after that stage is established; a local high-density pair $(T, H)$ holds only under a fixed-degree density premise and is never reused in any later stage. Second, zero-slope diagonal pairs $(0, H)$ apply only to $r = h$ and are never added to the pool of level-$h$ lines, because level $h + 1$ requires level-$h$ bounds valid for $r \ge h + 1 \gt h$. Third, every level-$(h-1)$ page query and every level-$h$ join condition (4.3) references only strictly earlier certified output pairs or the pre-certified profiles of Section 3. In particular, certifying the stacked hierarchy presupposes prior certification of the retained profiles of Theorem 3.2 and the bootstrapped profile of Theorem 3.5, which is enforced jointly in Section 8.

We now describe the affine bounds available for level-$(h-1)$ pages when $2 \le h \le 5$. When one fixed color at level $h$ becomes a free color on a residual page, the normalized free-target sum lies in $[0, 6 - h]$ because $t \le 5 - h$ and the residual target is at most $k$. Level-$(h-1)$ bounds valid on $[0, 6 - h]$ for every $r \in \lbrace 3,4,5\rbrace$ with $r \ge h$ come from two sources. The first source consists of all strictly earlier certified positive-slope output pairs $(L, D)$ at level $h - 1$ (this pool is empty when $h = 2$). The second source consists of the continuous piecewise-affine retained profile $F_{h-1}$ on $[0, 5 - (h - 1)] = [0, 6 - h]$ from Theorem 3.2, which already applies to all $r \in \lbrace 3,4,5\rbrace$ with $1 \le h - 1 \lt r$. When $h = 2$ (so $h - 1 = 1$), the bootstrapped profile $F_{\mathrm{boot}}$ (denoted $F$ in Theorem 3.5) also applies to all $r \in \lbrace 3,4,5\rbrace$ on $[0, 10] \supseteq [0, 4]$; we restrict $F_{\mathrm{boot}}$ to $[0, 4]$ (in fact $4$ is an exact knot of $F_{\mathrm{boot}}$, and linear interpolation between adjacent knots is exact whenever a restriction endpoint lies inside a cell).

For any continuous piecewise-affine profile $F$ on $[0, 6 - h]$ and any slope $L \gt 0$, define the profile intercept

$$
M_F(L) = \max_{0 \le u \le 6 - h} \lbrace F(u) - L u \rbrace . \tag{4.4}
$$

Because $u \mapsto F(u) - L u$ is affine on each closed interval between consecutive knots, the maximum in (4.4) is attained at a knot (including the endpoints $0$ and $6 - h$). Substituting $F(u) \le M_F(L) + L u$ into Theorem 3.2 (or Theorem 3.5 when $h = 2$) shows that $(L, M_F(L))$ is a valid level-$(h-1)$ line on $[0, 6 - h]$. When $h = 2$, taking $\min\lbrace M_{F_1}(L), M_{F_{\mathrm{boot}}}(L)\rbrace$ is valid because both profiles independently certify (4.2) on $[0, 4]$ for all $r \in \lbrace 3,4,5\rbrace$.

**Lemma 4.1 (Page-line catalog, lower convex hull, and secant test).** Fix $h \in \lbrace 2,3,4,5\rbrace$ and let $\mathcal{L}_{h-1}$ be a finite collection of pairs $(L, D)$ with $L \gt 0$, each already certified as a level-$(h-1)$ bound of the form (4.2) on $[0, 6 - h]$ for every $r \in \lbrace 3,4,5\rbrace$ with $r \ge h$ (specifically, the catalog of profile intercepts at $L = j/50$ for $1 \le j \le 239$, together with all previously certified positive-slope output pairs at level $h - 1$). Let $L \gt 0$ and $D \in {\mathbb{R}}$.

- 1. If $D \ge M_{F_{h-1}}(L)$ (or, when $h = 2$, $D \ge \min\lbrace M_{F_1}(L), M_{F_{\mathrm{boot}}}(L)\rbrace$), or if $(L, y) \in \mathcal{L}_{h-1}$ for some $y \le D$, then $(L, D)$ is a valid level-$(h-1)$ bound on $[0, 6 - h]$.

- 2. If there exist $(L_1, D_1), (L_2, D_2) \in \mathcal{L}_{h-1}$ with $L_1 \lt L \lt L_2$ such that

  $$
  (L_2 - L_1) D \ge (L_2 - L) D_1 + (L - L_1) D_2, \tag{4.5}
  $$

   then $(L, D)$ is a valid level-$(h-1)$ bound on $[0, 6 - h]$. Equivalently, (4.5) holds for some such pair if and only if both sets $\lbrace x \lt L\rbrace$ and $\lbrace x \gt L\rbrace$ in $\mathcal{L}_{h-1}$ are nonempty and

  $$
  \max_{\substack{(x,y) \in \mathcal{L}_{h-1} \\ x \lt L}} \frac{D - y}{L - x} \ge \min_{\substack{(x,y) \in \mathcal{L}_{h-1} \\ x \gt L}} \frac{y - D}{x - L}. \tag{4.6}
  $$

- 3. Sorting $\mathcal{L}_{h-1}$ in ascending order of slope, retaining only the smallest intercept at duplicate slopes, and iteratively deleting any middle point $(L_{\mathrm{mid}}, D_{\mathrm{mid}})$ between consecutive kept points $(L_-, D_-)$ and $(L_+, D_+)$ whenever $(D_{\mathrm{mid}} - D_-)(L_+ - L_{\mathrm{mid}}) \ge (D_+ - D_{\mathrm{mid}})(L_{\mathrm{mid}} - L_-)$ leaves a subset of actual elements of $\mathcal{L}_{h-1}$. Any pair $(L, D)$ lying on or above a kept point or a chord between consecutive kept points satisfies part (1) or part (2) and is therefore valid.

*Proof.* Part (1) follows immediately from (4.4), Theorems 3.2 and 3.5, and the monotonicity of (4.2) under increasing the intercept $D$.

For part (2), assume $(L_1, D_1), (L_2, D_2) \in \mathcal{L}_{h-1}$ satisfy $L_1 \lt L \lt L_2$ and (4.5). Set $\alpha = (L_2 - L)/(L_2 - L_1) \in (0, 1)$ and $1 - \alpha = (L - L_1)/(L_2 - L_1) \in (0, 1)$. Then $\alpha L_1 + (1 - \alpha) L_2 = L$, and dividing (4.5) by $L_2 - L_1 \gt 0$ gives $\alpha D_1 + (1 - \alpha) D_2 \le D$. For any fixed $r \ge h$ and admissible level-$(h-1)$ free weights, let $C_1, C_2$ be the certified constants for $(L_1, D_1)$ and $(L_2, D_2)$. Taking the same convex combination of the two bounds (4.2) yields

$$
\log n \le k\bigl(\alpha D_1 + (1 - \alpha) D_2 + (\alpha L_1 + (1 - \alpha) L_2) u\bigr) + W + \alpha C_1 + (1 - \alpha) C_2 \le k(D + L u) + W + \max(C_1, C_2)
$$

for every nonempty avoiding graph with ratio $u \in [0, 6 - h]$, establishing that $(L, D)$ is valid.

To prove the equivalence with (4.6), note that for any $(L_1, D_1), (L_2, D_2) \in \mathcal{L}_{h-1}$ with $L_1 \lt L \lt L_2$, both denominators $L - L_1$ and $L_2 - L$ are strictly positive. Multiplying $(D - D_1)/(L - L_1) \ge (D_2 - D)/(L_2 - L)$ by $(L - L_1)(L_2 - L)$ produces

$$
(D - D_1)(L_2 - L) \ge (D_2 - D)(L - L_1),
$$

which rearranges identically to $(L_2 - L_1) D \ge (L_2 - L) D_1 + (L - L_1) D_2$, namely (4.5). Since $\mathcal{L}_{h-1}$ is finite, the existence of a pair $(L_1, D_1), (L_2, D_2)$ satisfying this inequality is equivalent to (4.6), with duplicate slopes automatically favoring the least intercept in both extrema.

For part (3), the filtering procedure never invents points and only discards elements of $\mathcal{L}_{h-1}$ that are dominated by a duplicate slope or by the chord joining two retained points. Hence every kept point belongs to $\mathcal{L}_{h-1}$, and every point $(L, D)$ on or above a chord between two consecutive kept points $(L_1, D_1)$ and $(L_2, D_2)$ satisfies (4.5) and is valid by part (2). No optimality property of the resulting lower envelope is required for validity. ∎

In the finite exact verification of Section 8, one verifier implements the lower-convex-hull filter of Lemma 4.1(3) in exact rational arithmetic, while the independent recount evaluates the secant test (4.6) directly by integer cross products after converting retained ordinates, bootstrapped ordinates, and earlier stage intercepts to a common vertical unit of $1/(180 \cdot 10^{20})$. Across all $6399$ leaf-row queries in the $95$ stages, $5345$ pass by exact-slope comparison, $1054$ pass by interior chord combination, and none require direct fallback outside the catalog grid.

### 4.2. Overlapping pages, walk charges, and the profile menu

Each leaf of a stage tree $\mathcal{T}$ at level $h$ specifies a profile index $\iota \in \lbrace 0, 1, \dots, 11\rbrace$ with active column count $m \in \lbrace 1, \dots, h\rbrace$, two auxiliary parameters $y, z$ (used only when $\iota = 0$, with $y = z = 0$ otherwise), and $m$ rows

$$
(J_i, a_i, L_i, K_i, D_i), \qquad 1 \le i \le m, \tag{4.7}
$$

where $J_i, a_i, L_i \gt 0$, each pair $(L_i, D_i)$ is certified for level $h - 1$ by Lemma 4.1, and the weight-split condition holds:

$$
e^{-a_i} + e^{-K_i} \lt e^{-L_i} \quad (T \gt 0), \qquad a_i = L_i \text{ and } K_i = 0 \quad (T = 0). \tag{4.8}
$$

Let $q = h - m \ge 0$ denote the number of inactive fixed colors, and define

$$
R = H + \sum_{i=1}^m J_i(H - a_i - D_i), \qquad U = T + \sum_{i=1}^m J_i(T - K_i). \tag{4.9}
$$

We require $R \gt 0$ unconditionally (even when $q = 0$) and $U \gt 0$ whenever $T \gt 0$ (when $T = 0$, (4.8) yields $U = 0$). Define the inactive inverse-exponential budget

$$
\mu = {\mathbf{1}}_{q \gt 0}\thinspace q e^{-R/q} + {\mathbf{1}}_{T \gt 0}\thinspace e^{-U}, \tag{4.10}
$$

where the first term is omitted when $q = 0$ and the second when $T = 0$.

**Lemma 4.2 (Overlapping-page bound and walk-charge reduction).** Fix a stage $(h, T, H, s, \mathcal{T}, S, A)$ and one of its leaves satisfying (4.7)–(4.9), assuming all level-$(h-1)$ lines $(L_i, D_i)$ are certified. Fix $r \in \lbrace 3,4,5\rbrace$ (with $r \gt h$ if $T \gt 0$ and $r = h$ if $T = 0$) and admissible free weights $\lambda_1, \dots, \lambda_{r-h}$. Assign pivot prices to all $r$ colors by setting:

- $u_i = J_i a_i \gt 0$ for each active color $i \in I = \lbrace 1, \dots, m\rbrace$;

- $u_c = R/q \gt 0$ for each inactive fixed color $c \in \lbrace m+1, \dots, h\rbrace$ (when $q \gt 0$);

- $u_{h+j} = U + \log(1/\lambda_j) \gt 0$ for each free color $j \in \lbrace 1, \dots, r-h\rbrace$ (when $T \gt 0$).

Then $\sum_{c \notin I} e^{-u_c} \le \mu$. Moreover, there exists a finite constant $C_{\mathrm{page}}$ (depending only on the leaf, the level-$(h-1)$ constants, $r$, and the weights, and independent of $n, k, \ell_1, \dots, \ell_{r-h}$) such that for every nonempty avoiding graph $G$ of order $n$ with $t \le 5 - h$, every nonempty initial row subset $X_0 \subseteq V(G)$, and every walk of Theorem 2.2 or Theorem 2.5 starting from $X = X_0$ and overlapping pages $Y_1 = \dots = Y_m = V(G)$ that leaves $X$ and all $Y_i$ nonempty (including the empty walk), with pivot counts $d_c$ in color $c$ ($1 \le c \le r$), the final page sets satisfy

$$
\log\lvert Y_i \rvert \le k D_i + a_i(k - d_i) + K_i k t + W + C_{\mathrm{page}} \qquad (1 \le i \le m) \tag{4.11}
$$

and the combined page and pivot charge satisfies

$$
\sum_{i=1}^m J_i \log\lvert Y_i \rvert + \sum_{c=1}^r u_c d_c \le \Bigl(1 + \sum_{i=1}^m J_i\Bigr)\bigl(k(H + T t) + W\bigr) + C_{\mathrm{page}}\sum_{i=1}^m J_i. \tag{4.12}
$$

*Proof.* Because $R \gt 0$, we have $u_c = R/q \gt 0$ whenever $q \gt 0$. Because $U \gt 0$ when $T \gt 0$ and $0 \lt \lambda_j \le 1$, we have $u_{h+j} = U + \log(1/\lambda_j) \gt 0$ whenever $T \gt 0$. Summing $e^{-u_c}$ over inactive colors gives $q e^{-R/q}$ from inactive fixed colors when $q \gt 0$ (and $0$ when $q = 0$) and $\sum_{j=1}^{r-h} \lambda_j e^{-U} \le e^{-U}$ from free colors when $T \gt 0$ (and $0$ when $T = 0$), so $\sum_{c \notin I} e^{-u_c} \le \mu$.

Next we verify the overlapping-page invariant. Initially $X = X_0 \subseteq V(G) = Y_i$ for every $i \in I$. At each walk step selecting a pivot $v \in X$ and color $c \in \lbrace 1, \dots, r\rbrace$, $X$ is replaced by $X \cap N_c(v)$, $Y_c$ is replaced by $Y_c \cap N_c(v)$ if $c \in I$, and $Y_i$ is unchanged for $i \in I \setminus \lbrace c\rbrace$. By induction on the number of steps, $X \subseteq Y_i$ holds throughout the walk for every $i \in I$. In particular, every pivot $v$ chosen in active color $i$ belongs to the current set $Y_i$ prior to restricting to $N_i(v)$. Because neighborhoods are open ($v \notin N_i(v)$), the $d_i$ pivots selected in color $i$ are pairwise distinct, form a monochromatic $K_{d_i}$ in color $i$, are disjoint from the final page $Y_i$, and are completely joined in color $i$ to every vertex of $Y_i$. Consequently $G[Y_i]$ contains no monochromatic $K_{k - d_i}$ in color $i$ (otherwise adjoining the $d_i$ pivots yields a monochromatic $K_k$ in $G$), and inherits avoidance of the original targets in all other colors since $Y_i \subseteq V(G)$. Overlap among $Y_1, \dots, Y_m$ and pivots of colors $c \ne i$ never affect this clique extension.

We verify that the residual target $k - d_i$ is always a positive integer and that the level-$(h-1)$ bound yields (4.11), checking all boundary cases explicitly.

- *One remaining vertex ($\lvert Y_i \rvert = 1$):* Since $Y_i$ is nonempty, pick any $w \in Y_i$. Adjoining $w$ to the $d_i$ color-$i$ pivots produces a monochromatic $K_{d_i + 1}$ in color $i$ inside $G$, which avoids $K_k$, so $d_i + 1 \le k - 1$ and hence $k - d_i \ge 2 \ge 1$.

- *Zero progress ($d_i = 0$):* When no pivot is taken in color $i$ (including the empty walk), $Y_i = V(G)$ avoids target $k - 0 = k \ge 1$ in color $i$, and the new normalized free-target ratio $t_i = t + (k - d_i)/k = t + 1$ still satisfies $0 \lt t_i \le (5 - h) + 1 = 6 - h$, lying inside the certified level-$(h-1)$ domain $[0, 6 - h]$.

- *One new free color ($T = 0$, diagonal $r = h$):* There are no old free colors ($t = W = 0$), and (4.8) sets $a_i = L_i \gt 0$ and $K_i = 0$. Regard color $i$ as the unique free color at level $h - 1$ with target $k - d_i \ge 1$ and weight $e^{L_i - a_i} = 1 \in (0, 1]$. The new weight sum is $W_i = (k - d_i)\log(1/1) = 0$ and the new ratio is $t_i = (k - d_i)/k \in (0, 1] \subseteq [0, 6 - h]$ (since $h \le 5$). Since $r = h \gt h - 1$ and $L_i \gt 0$, the certified level-$(h-1)$ line $(L_i, D_i)$ gives

  $$
  \log\lvert Y_i \rvert \le k(D_i + L_i t_i) + C_i = k D_i + a_i(k - d_i) + K_i k t + W + C_i.
  $$

- *Support case ($T \gt 0$, $r \gt h$):* By (4.8), $e^{L_i - a_i} + e^{L_i - K_i} \lt 1$, which implies $a_i \gt L_i \gt 0$ and $K_i \gt L_i \gt 0$. Regard color $i$ as a new free color with weight $e^{L_i - a_i} \gt 0$, and give each old free color $j \in \lbrace 1, \dots, r-h\rbrace$ the rescaled weight $\lambda_j e^{L_i - K_i} \gt 0$. Their sum obeys

  $$
  e^{L_i - a_i} + \sum_{j=1}^{r-h} \lambda_j e^{L_i - K_i} \le e^{L_i}(e^{-a_i} + e^{-K_i}) \lt 1.
  $$

   The new ratio is $t_i = t + (k - d_i)/k \in (0, 6 - h]$, and the new weight sum is

  $$
  W_i = (k - d_i)(a_i - L_i) + \sum_{j=1}^{r-h} \ell_j\Bigl(\log\frac{1}{\lambda_j} + K_i - L_i\Bigr) = (a_i - L_i)(k - d_i) + (K_i - L_i) k t + W.
  $$

   Applying the certified level-$(h-1)$ line $(L_i, D_i)$ cancels every $L_i$ term identically:

  $$
  \log\lvert Y_i \rvert \le k(D_i + L_i t_i) + W_i + C_i = k D_i + a_i(k - d_i) + K_i k t + W + C_i.
  $$

Because the leaf has $m$ rows, only $m$ descendant weight tuples arise from the fixed initial tuple $(\lambda_1, \dots, \lambda_{r-h})$, so setting $C_{\mathrm{page}} = \max_{1 \le i \le m} C_i$ yields (4.11) uniformly.

To derive (4.12), multiply (4.11) by $J_i \gt 0$ and add $u_i d_i = J_i a_i d_i$ for each $1 \le i \le m$; the terms $\pm J_i a_i d_i$ cancel identically, yielding

$$
\sum_{i=1}^m \bigl(J_i \log\lvert Y_i \rvert + u_i d_i\bigr) \le \sum_{i=1}^m J_i\bigl(k(D_i + a_i) + K_i k t + W\bigr) + C_{\mathrm{page}}\sum_{i=1}^m J_i.
$$

For every inactive color $c \notin I$, the $d_c$ pivots chosen in color $c$ form a monochromatic clique of color $c$ in $G$, so $d_c \le k - 1 \lt k$ if $c$ is an inactive fixed color, and $d_{h+j} \le \ell_j - 1 \lt \ell_j$ if $c = h + j$ is a free color.

- If $q \gt 0$, positivity of $R/q$ gives $\sum_{c=m+1}^h u_c d_c \le q (R/q) k = R k$. If $q = 0$, the sum over inactive fixed colors is empty ($0$), and because $R \gt 0$ is enforced unconditionally, $0 \lt R k$ still bounds this absent contribution from above.

- If $T \gt 0$, positivity of $u_{h+j} = U + \log(1/\lambda_j)$ gives $\sum_{j=1}^{r-h} u_{h+j} d_{h+j} \le \sum_{j=1}^{r-h} (U + \log(1/\lambda_j)) \ell_j = U k t + W$. If $T = 0$, there are no free colors and $U = t = W = 0$, so both the free-color charge and $U k t + W$ vanish.

Adding the active and inactive contributions and substituting (4.9) gives

$$
\sum_{i=1}^m J_i\bigl(k(D_i + a_i) + K_i k t + W\bigr) + R k + U k t + W = \Bigl(1 + \sum_{i=1}^m J_i\Bigr)\bigl(k(H + T t) + W\bigr),
$$

which proves (4.12). ∎

We now state the local density tests that certify the price hypotheses of Section 2 at a point $p = (p_1, \dots, p_h)$ of a leaf. Let $D(\cdot, \cdot)$ denote the divergence of Lemma 2.1.

- For profile index $\iota = 0$ ($m = 1$, Theorem 2.2), we require $p_1 \gt 1/100$, $0 \lt J_1 \le 15$, $0 \lt y, z \lt 1$, and

  $$
  J_1(a_1 + \log p_1) \gt -\log(1 - y) + \frac{y(1 - z)}{z}, \qquad \mu \lt \exp\bigl(\log y + (1 - y)(1 - z) - J_1 D(p_1, z)\bigr). \tag{4.13}
  $$

   Note that $m = 1$ and $h \ge 2$ imply $q = h - 1 \ge 1$, so $\mu \gt 0$ automatically.

- For profile indices $\iota \in \lbrace 1, \dots, 11\rbrace$ ($m \ge 2$, Theorem 2.5 paired with Section 5), we require $y = z = 0$, $p_i \gt p_\ast$ and $0 \lt J_i \le J_\ast$ for each $1 \le i \le m$, and

  $$
  \sum_{i=1}^m \exp\biggl(-J_i(a_i + \log p_i) + \sum_{\substack{1 \le j \le m \\ j \ne i}} J_j D(p_j, \theta)\biggr) + g \mu \exp\biggl(\sum_{i=1}^m J_i D(p_i, b)\biggr) \lt C, \tag{4.14}
  $$

   where the exact rational profile parameters $(m, \theta, b, g, C, p_\ast , J_\ast )$ are listed in Table 2, and the second term is omitted whenever $\mu = 0$.

| Index | $m$ | $\theta$ | $b$ | $g$ | $C$ | $p_\ast$ | $J_\ast$ | Leaves | Certificate |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 1 | – | – | – | – | 0.01 | 15 | 703 | Theorem 2.2 |
| 1 | 2 | 0.32135 | 0.53349 | 0.90873 | 0.85090 | 0.25 | 3.4 | 185 | Proposition 5.3 |
| 2 | 2 | 0.19884 | 0.386825 | 0.760652 | 0.68812 | 0.25 | 3.4 | 76 | Proposition 5.3 |
| 3 | 2 | 0.16 | 0.32 | 0.69 | 0.5925 | 0.14 | 4.5 | 222 | Proposition 5.3 |
| 4 | 2 | 0.24 | 0.44 | 0.82 | 0.757 | 0.14 | 4.5 | 51 | Proposition 5.3 |
| 5 | 3 | 0.31 | – | – | 0.730 | 0.24 | 3.4 | 56 | Proposition 5.6 |
| 6 | 3 | 0.20 | 0.34 | 0.604 | 0.537 | 0.14 | 4.5 | 413 | Proposition 5.6 |
| 7 | 3 | 0.24 | 0.38 | 0.710 | 0.620 | 0.14 | 4.5 | 267 | Proposition 5.6 |
| 8 | 4 | 0.23 | 0.32 | 0.54 | 0.466 | 0.16 | 5 | 210 | Proposition 5.7 |
| 9 | 5 | 0.22 | – | – | 0.318 | 0.148 | 5.5 | 0 | Proposition 5.7 |
| 10 | 5 | 0.17 | – | – | 0.212 | 0.148 | 6 | 8 | Proposition 5.8 |
| 11 | 4 | 0.18 | 0.27 | 0.39 | 0.345 | 0.16 | 6 | 385 | Proposition 5.8 |

**Table 2.** The $12$-row profile menu for the stacked hierarchy. All decimals are exact rationals. A dash in columns $b, g$ ($b = 0$) prohibits inactive colors ($q = T = 0$). Profile index $9$ is certified independently in Proposition 5.7 and unused in the $2576$ leaves of the $95$ stage trees.

Three structural features of Table 2 and (4.14) deserve explicit verification. First, every multi-column certificate in Section 5 permits distinct column weights $J_1, \dots, J_m \in (0, J_\ast ]$ across the active pages (in fact, $1865$ of the $1873$ multi-column leaves use unequal $J_i$). Second, in (2.11) of Theorem 2.5, assigning the identical inactive response $F_c(x) = g \exp(b \sum_{i \in I} x_i)$ to every inactive color $c \notin I$ requires only a single pointwise inequality $F_c(x) + B(x) \ge C_{\mathrm{raw}} + P(x)$ with the certificate's constant $C_{\mathrm{raw}}$, nonnegative-coefficient polynomial $P$, and common buffer $B(x)$ paid once regardless of the number of inactive colors. Meanwhile, the inactive cost terms in (2.11) add to

$$
g \exp\biggl(\sum_{i=1}^m J_i D(p_i, b)\biggr) \sum_{c \notin I} e^{-u_c} \le g \mu \exp\biggl(\sum_{i=1}^m J_i D(p_i, b)\biggr).
$$

Hence separately priced inactive fixed colors (at price $R/q$) and free colors (at prices $U + \log(1/\lambda_j)$) share one inactive response, and this reasoning extends the first two rows of Proposition 5.3 directly to arbitrary numbers of inactive colors without modifying their pointwise certificates. Third, the relation between $b$ and the presence of inactive colors is one-way: a dash in Table 2 ($b = 0$, indices $5$, $9$, and $10$) strictly requires $q = T = 0$ (no inactive colors, hence $\mu = 0$), whereas a profile with $b \gt 0$ remains valid when $q = T = 0$, because the inactive sum in (2.11) is empty and vanishes ($\mu = 0$), so the second term of (4.14) is omitted. In our witness table, $44$ leaves of the four-color diagonal stage (index $93$) use profile index $8$ ($b = 0.32$) with $q = T = 0$.

Whenever the strict density test (4.13) or (4.14) holds at active thresholds $\hat p_1, \dots, \hat p_m \in (p_\ast , 1)$ and a nonempty avoiding graph $G$ of order $n$ contains a row subset $X_0 \subseteq V(G)$ of order $\lvert X_0 \rvert \ge f n$ ($f \gt 0$ fixed) in which every vertex has at least $(\hat p_i + 2d) n$ neighbors in active color $i$ for each $1 \le i \le m$ ($d \gt 0$ fixed), the corresponding walk estimate yields the local bound

$$
\log n \le k(H + T t) + W + O(1), \tag{4.15}
$$

with an additive constant depending only on the leaf data, $\hat p_1, \dots, \hat p_m$, $f$, $d$, $r$, and the weights $(\lambda_j)$. Indeed, for $m = 1$, (4.13) implies (2.4), so (2.5) of Theorem 2.2 applied to $X_0$ and $Y_1 = V(G)$ together with $\log\lvert X_0 \rvert \ge \log n + \log f$ and Lemma 4.2 gives $(1 + J_1) \log n \le (1 + J_1)(k(H + T t) + W) - \log f + O(1)$, and dividing by $1 + J_1$ gives (4.15). For $m \ge 2$, the certificates of Propositions 5.3, 5.6, 5.7, and 5.8 already absorb their buffer fees into $C_{\mathrm{raw}} - C$, and $D(\hat p_i, 1) = -\log \hat p_i$, so (4.14) implies the strict cost inequality (2.11). Applying (2.12) of Theorem 2.5 with the common bound (4.12) and dividing by $1 + \sum_{i=1}^m J_i$ again yields (4.15).

### 4.3. Ordered-simplex coverage and compactness

For $h \in \lbrace 2,3,4,5\rbrace$ and $s \in (0, 1]$, define the ordered simplex

$$
\Delta_h(s) = \Bigl\lbrace p \in {\mathbb{R}}^h : p_1 \ge p_2 \ge \dots \ge p_h \ge 0,\thickspace \sum_{i=1}^h p_i = s \Bigr\rbrace .
$$

The root of a stage subdivision tree $\mathcal{T}$ holds the $h$ vertices $v^{(1)}, \dots, v^{(h)}$ of $\Delta_h(s)$, where $v^{(i)}$ has its first $i$ coordinates equal to $s/i$ and its remaining $h - i$ coordinates equal to $0$. Each internal node of $\mathcal{T}$ records zero-based indices $0 \le i \lt j \lt h$, a split fraction $\tau \in (0, 1)$, and left and right subtrees: from the current $h$ vertices $u^{(0)}, \dots, u^{(h-1)}$, it forms the midpoint $u_{\mathrm{mid}} = (1 - \tau) u^{(i)} + \tau u^{(j)}$, replaces $u^{(j)}$ by $u_{\mathrm{mid}}$ in the left child, and replaces $u^{(i)}$ by $u_{\mathrm{mid}}$ in the right child. At every leaf of $\mathcal{T}$, we verify the coordinate bounds $v_j \gt p_\ast$ ($1 \le j \le m$) and (4.14) at every vertex $v$ of the leaf simplex (when $m \ge 2$), or (4.13) at $p_{\min} = \min_v v_1$ over the vertices $v$ of the leaf simplex (when $m = 1$).

**Lemma 4.3 (Ordered-simplex coverage and local high-density bound).** Fix a stage $(h, T, H, s, \mathcal{T}, S, A)$ whose tree $\mathcal{T}$ satisfies the leaf vertex checks above, and assume all level-$(h-1)$ lines queried by $\mathcal{T}$ are certified. Fix $r \in \lbrace 3,4,5\rbrace$ (with $r \gt h$ if $T \gt 0$ and $r = h$ if $T = 0$) and admissible free weights $\lambda_1, \dots, \lambda_{r-h}$. Then there exist an integer $n_0 \ge 2$ and a finite constant $C_{\mathrm{loc}}$ (depending only on the stage tree $\mathcal{T}$, the level-$(h-1)$ constants, $r$, and the weights, and independent of $n, k, \ell_1, \dots, \ell_{r-h}$) such that every nonempty avoiding graph $G$ of order $n \ge n_0$ with $t \le 5 - h$ in which every vertex has total fixed-color degree at least $n s - 1$ satisfies

$$
\log n \le k(H + T t) + W + C_{\mathrm{loc}}. \tag{4.16}
$$

*Proof.* We divide the proof into five steps.

First, we check that $\Delta_h(s) = \mathop{\mathrm{conv}}\nolimits \lbrace v^{(1)}, \dots, v^{(h)}\rbrace$, covering all boundary facets. For any $p \in \Delta_h(s)$, put $p_{h+1} = 0$ and $\alpha_i = i(p_i - p_{i+1})/s$ for $1 \le i \le h$. Then $\alpha_i \ge 0$, the sum telescopes to

$$
\sum_{i=1}^h \alpha_i = \frac{1}{s}\sum_{i=1}^h \bigl(i p_i - (i - 1) p_i\bigr) = \frac{1}{s}\sum_{i=1}^h p_i = 1,
$$

and for every coordinate $1 \le j \le h$,

$$
\biggl(\sum_{i=1}^h \alpha_i v^{(i)}\biggr)_j = \sum_{i=j}^h \alpha_i \frac{s}{i} = \sum_{i=j}^h (p_i - p_{i+1}) = p_j.
$$

Every boundary facet ($p_i = p_{i+1}$ for $1 \le i \lt h$, or $p_h = 0$) corresponds to $\alpha_i = 0$ and is represented.

Second, we verify that the leaf simplices of $\mathcal{T}$ cover $\Delta_h(s)$. At an internal node with current vertices $u^{(0)}, \dots, u^{(h-1)}$, indices $0 \le i \lt j \lt h$, and split fraction $\tau \in (0, 1)$, let $p = \sum_{\nu=0}^{h-1} c_\nu u^{(\nu)}$ be any point of the parent simplex ($c_\nu \ge 0$, $\sum_\nu c_\nu = 1$), and write $\alpha = c_i$, $\beta = c_j$. If $\beta \le \tau(\alpha + \beta)$ (which includes the case $\alpha = \beta = 0$), define $\alpha' = \alpha - \frac{1-\tau}{\tau}\beta \ge 0$ and $\beta' = \beta/\tau \ge 0$; then $\alpha' + \beta' = \alpha + \beta$ and $\alpha' u^{(i)} + \beta' u_{\mathrm{mid}} = \alpha u^{(i)} + \beta u^{(j)}$, placing $p$ in the left child. If $\beta \gt \tau(\alpha + \beta)$, define $\alpha' = \alpha/(1 - \tau) \ge 0$ and $\beta' = \beta - \frac{\tau}{1-\tau}\alpha \gt 0$; then $\alpha' + \beta' = \alpha + \beta$ and $\alpha' u_{\mathrm{mid}} + \beta' u^{(j)} = \alpha u^{(i)} + \beta u^{(j)}$, placing $p$ in the right child. By induction on the finite tree $\mathcal{T}$, every $p \in \Delta_h(s)$ lies in at least one closed leaf simplex.

Third, we verify convexity and monotonicity across each closed leaf simplex $P$. For fixed $b \in (0, 1)$ and $p \in (0, 1]$, set $\xi = b + (1 - b)p \gt 0$. Recall $D(p, b) = \xi \log(\xi/p) + (1 - p)(1 - b)\log(1 - b)$ from Lemma 2.1. Direct differentiation gives

$$
\frac{\partial D}{\partial p}(p, b) = (1 - b)\log\Bigl(1 + \frac{b}{(1 - b)p}\Bigr) - \frac{b}{p} \lt 0, \qquad \frac{\partial^2 D}{\partial p^2}(p, b) = -\frac{b(1 - b)}{p \xi} + \frac{b}{p^2} = \frac{b^2}{p^2 \xi} \gt 0, \tag{4.17}
$$

where the first inequality uses $\log(1 + x) \lt x$ for $x = b/((1 - b)p) \gt 0$. Since $-\log p_i$ is convex and strictly decreasing on $(0, 1]$ and all $J_i \gt 0$, each exponent in (4.14) is convex in $(p_1, \dots, p_m) \in (p_\ast , 1]^m$. Because $\exp$ is increasing and convex and $g, \mu \ge 0$, every summand of (4.14) is convex in $(p_1, \dots, p_m)$. Thus verifying (4.14) strictly at every vertex of $P$ certifies (4.14) strictly throughout $P$, and similarly the affine inequalities $p_j \gt p_\ast$ hold throughout $P$. For $m = 1$, $\log p_1$ is increasing and $-J_1 D(p_1, z)$ is increasing in $p_1$ by (4.17), so checking (4.13) strictly at $p_{\min} = \min_{v \in P} v_1$ certifies (4.13) throughout $P$.

Fourth, we scale down dominating vectors and construct strictly lowered thresholds below $1$. Define the compact dominating set

$$
K = \Bigl\lbrace x \in [0, 1]^h : x_1 \ge x_2 \ge \dots \ge x_h \ge 0,\thickspace \sum_{i=1}^h x_i \ge s \Bigr\rbrace .
$$

Every $x \in K$ scales down to $\tilde x = (s / \sum_{i=1}^h x_i) x \in \Delta_h(s)$, which satisfies $x_j \ge \tilde x_j$ for all $1 \le j \le h$. Choose a leaf simplex $P$ of $\mathcal{T}$ containing $\tilde x$, with active column count $m$.

- If $m \ge 2$, then for every $1 \le j \le m$ we have $p_\ast \lt \tilde x_j \le s - \sum_{1 \le i \le m,\thinspace i \ne j} \tilde x_i \lt 1 - (m - 1) p_\ast \lt 1$, and (4.14) holds strictly at $\tilde x$. By continuity on $(p_\ast , 1)^m$, there exists $\delta_x \gt 0$ such that the lowered thresholds $\hat p_j^{(x)} = \tilde x_j - 3\delta_x \in (p_\ast , 1)$ ($1 \le j \le m$) still satisfy (4.14) strictly, with $x_j \ge \tilde x_j = \hat p_j^{(x)} + 3\delta_x$.

- If $m = 1$, observe that because $h \ge 2$, at the root of $\mathcal{T}$ only $v^{(1)}$ can have first coordinate equal to $1$ (when $s = 1$), while all other $h - 1 \ge 1$ vertices have first coordinate $s/i \le 1/2 \lt 1$. Under any binary split with $\tau \in (0, 1)$, the new vertex $u_{\mathrm{mid}}$ is a strict convex combination of two vertices, at least one of which has first coordinate strictly below $1$, so $(u_{\mathrm{mid}})_1 \lt 1$. By induction, every simplex $P$ of $\mathcal{T}$ satisfies $p_{\min} = \min_{v \in P} v_1 \lt 1$ automatically. Since (4.13) holds strictly at $p_{\min} \in (p_\ast , 1)$, continuity yields $\delta_x \gt 0$ such that $\hat p_1^{(x)} = p_{\min} - 3\delta_x \in (p_\ast , p_{\min}) \subset (p_\ast , 1)$ still satisfies (4.13) strictly, with $x_1 \ge \tilde x_1 \ge p_{\min} = \hat p_1^{(x)} + 3\delta_x$. (In particular, this single threshold strictly below $1$ covers the entire leaf $P$, including the corner $v^{(1)} = (1, 0, \dots, 0)$ when $s = 1$, without evaluating Theorem 2.2 at threshold $1$; the continuous extension $D(1, z) = 0$ yields the same conclusion pointwise.)

In both cases, $x_j \ge \hat p_j^{(x)} + 3\delta_x$ for all $1 \le j \le m$, so the open set

$$
\mathcal{O}_x = \lbrace w \in {\mathbb{R}}^h : w_j \gt \hat p_j^{(x)} + 2\delta_x \text{ for all } 1 \le j \le m \rbrace
$$

contains $x$.

Fifth, we pass to a uniform row density by compactness. Since $K$ is compact, finitely many open sets $\mathcal{O}^{(1)}, \dots, \mathcal{O}^{(M)}$ (associated with leaves $\mathcal{L}_1, \dots, \mathcal{L}_M$, thresholds $\hat p_j^{(\alpha)} \in (p_\ast , 1)$, and margins $\delta^{(\alpha)} \gt 0$) cover $K$. Set $\mathcal{O} = \bigcup_{\alpha=1}^M \mathcal{O}^{(\alpha)}$ and $\delta_\ast = \min_{1 \le \alpha \le M} \delta^{(\alpha)} \gt 0$. Let $K_{\mathrm{ord}} = \lbrace w \in [0, 1]^h : w_1 \ge \dots \ge w_h \ge 0 \rbrace$. There exists $\varepsilon_0 \gt 0$ such that every $w \in K_{\mathrm{ord}}$ with $\sum_{i=1}^h w_i \ge s - \varepsilon_0$ belongs to $\mathcal{O}$: otherwise, a sequence $w^{(\nu)} \in K_{\mathrm{ord}} \setminus \mathcal{O}$ with $\sum_{i=1}^h w_i^{(\nu)} \ge s - 1/\nu$ would admit a convergent subsequence in the compact set $K_{\mathrm{ord}} \setminus \mathcal{O}$ whose limit lies in $K \setminus \mathcal{O}$, a contradiction. Define

$$
n_0 = \max\bigl(2,\thickspace 1 + \lceil 1/\varepsilon_0 \rceil,\thickspace 1 + \lceil 1/\delta_\ast \rceil\bigr).
$$

Notice that $\mathcal{O}^{(1)}, \dots, \mathcal{O}^{(M)}$, $\varepsilon_0$, $\delta_\ast$, and $n_0$ depend only on $\mathcal{T}$.

Now let $G$ be any nonempty avoiding graph of order $n \ge n_0$ in which every vertex $v \in V(G)$ has total fixed-color degree at least $n s - 1$. For each color $c$, write $\deg_c(v) = \lvert N_c(v) \rvert$ for the color-$c$ degree of $v$. Divide the $h$ fixed-color degrees of $v$ by $n - 1 \ge 1$ and sort them in nonincreasing order to obtain a permutation $\pi_v$ of the $h$ fixed colors and a vector $w(v) \in K_{\mathrm{ord}}$ satisfying

$$
\sum_{i=1}^h w_i(v) \ge \frac{n s - 1}{n - 1} = s - \frac{1 - s}{n - 1} \ge s - \frac{1}{n - 1} \ge s - \varepsilon_0.
$$

Hence $w(v) \in \mathcal{O}^{(\alpha_v)}$ for some $\alpha_v \in \lbrace 1, \dots, M\rbrace$. Converting denominator $n - 1$ to $n$ decreases each degree fraction by $\deg_{\pi_v(j)}(v)/(n(n - 1)) \le 1/n \lt \delta_\ast \le \delta^{(\alpha_v)}$, so for every active index $1 \le j \le m_{\alpha_v}$ we obtain

$$
\frac{\deg_{\pi_v(j)}(v)}{n} \gt \hat p_j^{(\alpha_v)} + \delta^{(\alpha_v)}.
$$

There are $h! M$ pairs $(\pi, \alpha)$. By the pigeonhole principle, some pair $(\pi^\ast , \alpha^\ast )$ holds for a row subset $X_0 \subseteq V(G)$ of size $\lvert X_0 \rvert \ge f n$, where $f = 1/(h! M) \gt 0$, with degree margin $d = \delta^{(\alpha^\ast )}/2 \gt 0$. Applying the local bound (4.15) to this fixed instance produces a constant $C_{\pi^\ast , \alpha^\ast }$, and setting $C_{\mathrm{loc}} = \max_{\pi, \alpha} C_{\pi, \alpha}$ over the $h! M$ fixed instances yields (4.16) uniformly. ∎

### 4.4. Closing the induction and diagonal bounds

We now close the free-target induction for each support stage and deduce the diagonal Ramsey bounds.

**Proposition 4.4 (Support-stage induction and slope joining).** Let $(h, T, H, s, \mathcal{T}, S, A)$ be a support stage ($2 \le h \le 4$, $0 \lt T \le S$, $s + e^{-S} \le 1$) whose tree $\mathcal{T}$ satisfies the leaf hypotheses of Lemma 4.3, with all queried level-$(h-1)$ lines already certified. Assume further that either $S = T$ and $A = H$, or $S \gt T$ and there is a previously certified level-$h$ output pair $(S_0, A_0)$ satisfying (4.3). Then for every $r \in \lbrace 3,4,5\rbrace$ with $r \gt h$ and every choice of positive weights $\lambda_1, \dots, \lambda_{r-h}$ summing to at most $1$, there exists a finite constant $C_{\mathrm{stage}}$ (independent of $k, \ell_1, \dots, \ell_{r-h}$, and $n$) such that every nonempty avoiding graph of order $n$ with $t \le 5 - h$ satisfies

$$
\log n \le k(A + S t) + W + C_{\mathrm{stage}}.
$$

*Proof.* Fix $r \in \lbrace 3,4,5\rbrace$ with $r \gt h$ and admissible weights $\lambda_1, \dots, \lambda_{r-h}$. Let $n_0 \ge 2$ and $C_{\mathrm{loc}}$ be the threshold and uniform constant given by Lemma 4.3; neither depends on the current stage's output constant, since Lemma 4.3 uses only $\mathcal{T}$ and previously certified level-$(h-1)$ bounds. When $S \gt T$, let $C_0$ be the already-certified constant for the earlier level-$h$ pair $(S_0, A_0)$ at the same $r$ and weights. Prior to launching any induction on targets, fix the single constant

$$
C_{\mathrm{stage}} = \begin{cases} \max(0,\thinspace \log n_0,\thinspace C_{\mathrm{loc}}) & \text{if } S = T, \\ \max(0,\thinspace \log n_0,\thinspace C_{\mathrm{loc}},\thinspace C_0) & \text{if } S \gt T. \end{cases} \tag{4.18}
$$

Fix any positive integer $k$ and proceed by strong induction on $\sum_{j=1}^{r-h} \ell_j$ over all positive integer tuples $(\ell_1, \dots, \ell_{r-h})$ with $t \le 5 - h$. Suppose for contradiction that some nonempty avoiding graph $G$ of order $n$ violates the claim, meaning

$$
\log n \gt k(A + S t) + W + C_{\mathrm{stage}}, \tag{4.19}
$$

and that the claim holds for all strictly smaller sums of free targets. Because no nonempty avoiding graph exists when $k = 1$ or when any $\ell_j = 1$ (which also covers the minimum sum $\sum_j \ell_j = r - h$), we must have $k \ge 2$ and $\ell_j \ge 2$ for every $1 \le j \le r - h$. Moreover, since $k, A, S, t \gt 0$ and $W \ge 0$, (4.19) implies $\log n \gt C_{\mathrm{stage}} \ge \log n_0$, so $n \gt n_0 \ge 2$.

Fix any vertex $v \in V(G)$ and any free color $j \in \lbrace 1, \dots, r-h\rbrace$, and let $N_j(v)$ be the open neighborhood of $v$ in free color $j$. If $N_j(v) = \emptyset$, then $\lvert N_j(v) \rvert = 0 \lt n \lambda_j e^{-S}$. If $N_j(v)$ is nonempty, then $G[N_j(v)]$ avoids the positive target vector obtained by replacing $\ell_j$ by $\ell_j - 1 \ge 1$ (since adjoining $v$ extends any color-$j$ clique in $N_j(v)$), whose ratio $t - 1/k$ satisfies $0 \lt t - 1/k \lt t \le 5 - h$ and whose free-target sum is strictly smaller. Applying the induction hypothesis with the same weights and the same constant $C_{\mathrm{stage}}$ gives

$$
\log\lvert N_j(v) \rvert \le k\Bigl(A + S\Bigl(t - \frac{1}{k}\Bigr)\Bigr) + W - \log\frac{1}{\lambda_j} + C_{\mathrm{stage}} \lt \log n - S + \log \lambda_j,
$$

where $k(A + S t)$, $W$, and $C_{\mathrm{stage}}$ cancel identically against (4.19). Hence $\lvert N_j(v) \rvert \lt n \lambda_j e^{-S}$ in both cases. Summing over all free colors yields

$$
\sum_{j=1}^{r-h} \lvert N_j(v) \rvert \lt n e^{-S} \sum_{j=1}^{r-h} \lambda_j \le n e^{-S}.
$$

Using $s + e^{-S} \le 1$, the total fixed-color degree of $v$ satisfies

$$
(n - 1) - \sum_{j=1}^{r-h} \lvert N_j(v) \rvert \gt n(1 - e^{-S}) - 1 \ge n s - 1.
$$

Since this holds for every $v \in V(G)$ and $n \ge n_0$, Lemma 4.3 applies to $G$ and yields

$$
\log n \le k(H + T t) + W + C_{\mathrm{loc}} \le k(H + T t) + W + C_{\mathrm{stage}}. \tag{4.20}
$$

We now distinguish the two slope cases. If $S = T$, then $A = H$, and (4.20) directly contradicts (4.19). If $S \gt T$, then the previously certified level-$h$ bound for $(S_0, A_0)$ also applies to $G$, giving

$$
\log n \le k(A_0 + S_0 t) + W + C_0 \le k(A_0 + S_0 t) + W + C_{\mathrm{stage}}.
$$

Since $0 \lt T \lt S \lt S_0$, set $\theta_1 = (S - T)/(S_0 - T) \in (0, 1)$ and $\theta_2 = (S_0 - S)/(S_0 - T) = 1 - \theta_1 \in (0, 1)$. Taking the weighted average of the two upper bounds on $\log n$ with weights $\theta_1$ and $\theta_2$ gives slope $\theta_1 S_0 + \theta_2 T = S$ and intercept

$$
\theta_1 A_0 + \theta_2 H = \frac{A_0(S - T) + H(S_0 - S)}{S_0 - T} \le A
$$

by (4.3) (note that (4.3) is algebraically identical to $(A - A_0)(S - T) \ge (H - A)(S_0 - S)$). Therefore

$$
\log n \le k\min(A_0 + S_0 t,\thinspace H + T t) + W + C_{\mathrm{stage}} \le k(A + S t) + W + C_{\mathrm{stage}},
$$

contradicting (4.19). In particular, at the intersection point $t_\ast = (H - A_0)/(S_0 - T)$ where $A_0 + S_0 t_\ast = H + T t_\ast = (H S_0 - A_0 T)/(S_0 - T)$, even when (4.3) holds with exact equality (which occurs at stage indices $1$, $47$, and $51$ of the witness table), both lines equal $A + S t_\ast$ and the weak inequality $\log n \le k(A + S t_\ast ) + W + C_{\mathrm{stage}}$ still contradicts the strict violation (4.19). This completes the induction. ∎

We can now state and prove the main theorem of this section, which establishes Theorem 1.1.

**Theorem 4.5 (Staged hierarchy and diagonal bounds for three, four, and five colors).** Assume the walk estimates of Theorems 2.2 and 2.5, the level-$1$ through level-$4$ profiles of Theorems 3.2 and 3.5, and the pointwise polynomial certificates of Propositions 5.3, 5.6, 5.7, and 5.8.

- 1. For each of the $92$ support stages $(h, T, H, s, \mathcal{T}, S, A)$ ($S \gt 0$, $2 \le h \le 4$) in the $95$-stage table verified in Section 8, every $r \in \lbrace 3,4,5\rbrace$ with $r \gt h$, and every tuple of positive weights $\lambda_1, \dots, \lambda_{r-h}$ summing to at most $1$, there exists a finite constant $C$ (independent of $k, \ell_1, \dots, \ell_{r-h}$, and $n$) such that every nonempty avoiding graph of order $n$ with $t \le 5 - h$ satisfies (4.2).

- 2. Define the exact rational triples

  $$
  \begin{aligned}(H_3, \gamma_3, b_3) &= \Bigl(\frac{29539}{10000},\thickspace \frac{295391}{100000},\thickspace \frac{1919}{100}\Bigr), \\ (H_4, \gamma_4, b_4) &= \Bigl(\frac{5219339}{1000000},\thickspace \frac{521934}{100000},\thickspace \frac{9241}{50}\Bigr), \\ (H_5, \gamma_5, b_5) &= \Bigl(\frac{1963}{250},\thickspace \frac{785201}{100000},\thickspace 2571\Bigr).\end{aligned}
  $$

   Then for each $r \in \lbrace 3,4,5\rbrace$, there exists a constant $C_r \lt \infty$ such that

  $$
  \log R_r(k) \le H_r k + C_r \tag{4.21}
  $$

   for every positive integer $k$. Moreover, $H_r \lt \gamma_r \lt \log b_r$, and consequently there exists a threshold $k_0(r)$ such that

  $$
  R_r(k) \le e^{\gamma_r k} \lt b_r^k \tag{4.22}
  $$

   for all integers $k \ge k_0(r)$.

The proof yields no effective bound on $k_0(r)$, makes no claim of optimality for $H_r$, and asserts no bound with bases $18$, $180$, or $2400$.

*Proof.* By a finite exact computation described in Section 8, using the certified retained and bootstrapped profiles of Theorems 3.2 and 3.5 together with the profile parameters of Table 2, the $95$-stage table passes every finite requirement. Specifically, it satisfies the acyclic ordering rules, the density inequalities $s + e^{-S} \le 1$ across all $92$ support stages, and all $84$ join inequalities (4.3) for support stages with $S \gt T \gt 0$. Across all $2576$ leaves, it satisfies all $6399$ leaf-row page-line queries of Lemma 4.1, all weight-split inequalities (4.8), strict positivity of $R$ (and of $U$ whenever $T \gt 0$), the constraint $q = T = 0$ whenever $b = 0$, and all vertex inequalities (4.13) or (4.14).

We process the $95$ stages in order. Whenever we reach a support stage ($59$ at $h = 2$, $25$ at $h = 3$, $8$ at $h = 4$), every level-$(h-1)$ page line and every level-$h$ join line $(S_0, A_0)$ it queries has already been certified by Theorems 3.2 and 3.5 or by a strictly earlier support stage. Applying Proposition 4.4 establishes (4.2) for this stage, and only its global output pair $(S, A)$ is added to the pool of certified level-$h$ lines. This proves part (1).

Next consider each of the three diagonal stages ($r = h \in \lbrace 3,4,5\rbrace$, at indices $84$, $93$, and $94$, with $S = T = 0$, $s = 1$, $A = H = H_r$, and $117$, $78$, and $34$ leaves respectively). At the time a diagonal stage is reached, all positive-slope level-$(r-1)$ output lines it queries have already been certified by part (1) (together with the retained profile $F_{r-1}$ of Theorem 3.2). Here there are no free colors ($t = W = 0$), and in any $r$-edge-colored complete graph of order $n \ge 2$, every vertex has total fixed-color degree $n - 1 = n s - 1$. Thus no free-target induction is needed: letting $n_0 \ge 2$ and $C_{\mathrm{loc}}$ be given by Lemma 4.3 for the diagonal stage and setting $C'_r = \max(0, \log n_0, C_{\mathrm{loc}})$, every nonempty avoiding $r$-edge-colored complete graph of order $n$ satisfies $\log n \le H_r k + C'_r$ (trivially for $1 \le n \lt n_0$, and by Lemma 4.3 for $n \ge n_0$).

To pass from avoiding order to the Ramsey number $R_r(k)$, note that for $k = 1$ we have $R_r(1) = 1$ and $\log R_r(1) = 0 \le H_r + C'_r$. For $k \ge 2$, we have $R_r(k) \ge 2$, so there exists a nonempty avoiding $r$-edge-coloring of order $n = R_r(k) - 1 \ge 1$. Since $R_r(k) \le 2(R_r(k) - 1)$, we obtain

$$
\log R_r(k) \le \log\bigl(R_r(k) - 1\bigr) + \log 2 \le H_r k + C_r
$$

for all $k \ge 1$, where $C_r = C'_r + \log 2$, proving (4.21).

Finally, the finite exact computation of Section 8 verifies the strict rational inequalities $H_r \lt \gamma_r$ and the directed transcendental bounds $\gamma_r \lt \log b_r$ (both via an upper exponential bound $\overline{\exp}(\gamma_r) \lt b_r$ and via a lower logarithm bound $\underline{\log}(b_r) \gt \gamma_r$):

$$
\frac{29539}{10000} \lt \frac{295391}{100000} \lt \log\frac{1919}{100}, \qquad \frac{5219339}{1000000} \lt \frac{521934}{100000} \lt \log\frac{9241}{50}, \qquad \frac{1963}{250} \lt \frac{785201}{100000} \lt \log 2571. \tag{4.23}
$$

Choosing $k_0(r) = \lceil C_r / (\gamma_r - H_r) \rceil$ gives $H_r k + C_r \le \gamma_r k \lt k \log b_r$, and hence (4.22), for all integers $k \ge k_0(r)$. This proves Theorem 4.5 and completes the proof of Theorem 1.1. ∎

**Remark 4.6 (Standalone three-color benchmark and off-diagonal rate surface).** An earlier standalone three-level construction for $r = 3$, retained as an independent smaller certificate in Section 8, establishes the weaker diagonal bound

$$
\log R_3(k) \le H_3^{\mathrm{alt}} k + O(1), \qquad H_3^{\mathrm{alt}} = \frac{298054}{100000} \lt \frac{29806}{10000} \lt \log\frac{197}{10},
$$

so $R_3(k) \le e^{(29806/10000)k} \lt (197/10)^k$ eventually. Its three levels operate as follows.

- 1. At Level $1$, $264$ templates $(a, H, M, v, y, z)$ with $R_0 = e^{-a} + e^{-M} \in (0, 1)$, $p = 1 - R_0$, $A = -\log v \gt H \gt 0$, and $J = H/(A - H) \gt 0$ establish linear three-variable bounds $\log R(k, j, l) \le H k + a j + M l + O(1)$. Each template pairs an elementary weighted page bound (Lemma 3.1 with weights $v$, $(1-v)e^{-a}/R_0$, and $(1-v)e^{-M}/R_0$) with Theorem 2.2 and strong induction on $j + l$, where the uniform additive constant cancels identically in each neighborhood bound. The independent recount of Section 8 checks the exact Level-$1$ inequalities directly via Proposition 8.2, whereas the primary verifier of Section 8 checks a directed-rounding variant with $A^+ \ge -\log v$, $p^- \le 1 - R_0$, and $J = H/(A^+ - H)$ via Proposition 8.1. This variant remains valid for the exact same output coefficients $(H, a, M)$ because replacing weight $v$ by $e^{-A^+} \le v$ preserves total weight at most $1$ and $J A^+ = (1 + J) H$, while $p^- \le p$ and $\log(1 - p^-) \ge \log R_0$ only strengthen the price tests.

- 2. At Level $2$, $24$ witness entries at slopes $T = i/20$ ($30 \le i \le 53$) prove $\log R(k, k, l) \le H_T k + T l + O(1)$ by induction on $l$: writing $p_0 = (1 - e^{-T})/2$, each entry combines a high-degree one-column branch ($\max(p_1, p_2) \ge p_0 + 11/100$, where $e^{-b_1} + e^{-b_2} \lt e^{-B} \lt 1$ with $B \gt 0$ forces $b_1, b_2 \gt 0$) with five two-active-color subintervals covering $(p_0 + d, p_0 - d)$ for $0 \le d \le 11/100$ via Proposition 5.3 (applying distinct Level-$1$ permutations to the two columns so each active pivot reduces only its own column's target, with verified $u_3 \gt 0$).

- 3. At Level $3$, setting $U = 4409/10000$, $V = 243/1000$, and $s_0 = (1 - V)/2 = 757/2000$ covers the sorted three-color simplex $\alpha \ge \beta \ge \gamma$ by three closed regions: a one-column region $\alpha \ge U$ (Theorem 2.2); a two-column segment from $(s_0, s_0)$ to $(U, 1 - U - V)$ covering $\alpha \le U, \gamma \le V$ ($3$ leaves, Proposition 5.3); and the quadrilateral $\alpha \le U, \gamma \ge V$ with consecutive vertices $(1/3,1/3,1/3)$, $(U, (1-U)/2, (1-U)/2)$, $(U, 1-U-V, V)$, and $(s_0, s_0, V)$, split into two triangles of $7$ and $6$ leaves using three active columns (Proposition 5.6, $16$ leaves in total with maximum depth $4$). As in Lemma 4.3 and Proposition 4.4, the finite compactness subcover and two-part order threshold $n_0$ (handling both $e^{-T}/(n_0 - 1) \lt \varepsilon_0$ and the $n - 1$ to $n$ degree shift) are fixed before choosing the induction constants, and on the $13$ three-column leaves the verified quantity $u_\ast = (1 + \sum_{i=1}^3 J_i) H_3^{\mathrm{alt}} - \sum_{i=1}^3 J_i(T_i + H_{T_i}) \gt 0$ serves as unused positive slack rather than an inactive-color price.

Taking the pointwise minimum over the elementary entropy rate, all permutations of these Level-$1$ and Level-$2$ bounds, and the diagonal bound also yields an explicit off-diagonal upper rate surface on the three-color target simplex (with no claim of optimality). On the diagonal, the base $197/10 = 19.7$ is strictly superseded by the stacked bound $b_3 = 1919/100 = 19.19$ of Theorem 4.5.

## 5. Pointwise Schur-positive polynomial certificates

In this section we establish all eleven multi-column pricing profiles used in the stacked hierarchy of Section 4 (Table 2) and in the standalone three-color construction of Remark 4.6. The use of symmetric polynomials with nonnegative monomial coefficients to certify simultaneous-neighborhood walk bounds builds on [23], while the pooled price accounting follows Theorem 2.5 (motivated by [15]). Throughout this section, every terminating decimal denotes an exact rational number, and all logarithms are natural.

Each certificate verifies the simultaneous-column pricing hypothesis (2.11) of Theorem 2.5 for a nonempty active color set $I \subseteq [r]$ of size $m = \lvert I \rvert \in \lbrace 2,3,4,5\rbrace$, threshold parameters $p_i \in (0,1)$, positive column weights $J_i \gt 0$ ($i \in I$), and real prices $u_a$ ($a \in [r]$). Recall from Section 2 that for $p \in (0,1)$ and an admissible tilt $s \in [-p/(1-p), 1]$,

$$
D(p,s) = p\Bigl(1 - s + \frac{s}{p}\Bigr)\log\Bigl(1 - s + \frac{s}{p}\Bigr) + (1-p)(1-s)\log(1-s), \tag{5.1}
$$

with $0\log 0 = 0$ and $D(1,s) = 0$ by continuity, and $K(t) = \sum_{i \in I} J_i D(p_i, t_i)$ for an admissible tilt vector $t \in \prod_{i \in I}[-p_i/(1-p_i), 1]$. To invoke Theorem 2.5, we construct nonnegative finite exponential sums $F_a(z) = \sum_t w_{a,t} e^{t \cdot z}$ ($a \in [r]$, requiring $t_a = 1$ in every term of $F_a$ for $a \in I$), a single unrestricted common buffer $B(z) = \sum_t b_t e^{t \cdot z}$ with $b_t \ge 0$, a constant $C \gt 0$, and a polynomial $P$ on ${\mathbb{R}}^I$ with zero constant term and nonnegative monomial coefficients satisfying

$$
F_a(z) + B(z) \ge C + P(z) \quad (z \in {\mathbb{R}}^I,\thickspace a \in [r]), \qquad C \gt \sum_{a \in [r]} \sum_t w_{a,t} e^{K(t) - u_a} + \sum_t b_t e^{K(t)}. \tag{5.2}
$$

We organize the proofs into four parts: unified fee accounting and exponential lower bounds, the two-column degree-$18$ profiles (Proposition 5.3), the general symmetric-polynomial reduction to finite two-dimensional boxes (Lemma 5.4), and the three-, four-, and five-column profiles of degrees $7$ and $9$ (Propositions 5.6, 5.7, and 5.8).

### 5.1. Unified fee accounting and exact exponential minorants

We first record the shared fee estimates, negative-tilt admissibility checks, and exact rational exponential lower bounds used across all eleven profiles.

**Lemma 5.1.** Let $I \subseteq [r]$ be a nonempty active color set of size $m = \lvert I \rvert$, let $p_\ast \in (0,1)$ and $J_\ast \gt 0$, and suppose that $p_\ast \le p_i \lt 1$ and $0 \lt J_i \le J_\ast$ for every $i \in I$.

- 1. Every tilt $s \in [-b, 1]$ with $0 \lt b \le p_\ast /(1-p_\ast )$ is admissible for all $i \in I$; if $b \lt p_\ast /(1-p_\ast )$, then $-b$ lies strictly inside $(-p_i/(1-p_i), 0)$ for all $i \in I$. In particular, the following strict rational inequalities hold:

  $$
  \frac{4}{25} \lt \frac{7}{43}, \qquad \frac{31}{100} \lt \frac{6}{19}, \qquad \frac{19}{100} \lt \frac{4}{21}, \qquad \frac{17}{100} \lt \frac{37}{213}. \tag{5.3}
  $$

    For $p_\ast = 1/4$ and $b = 1/3$, the tilt $-1/3$ lies at the endpoint $-p_\ast /(1-p_\ast )$ and strictly inside $(-p_i/(1-p_i), 0)$ whenever $p_i \gt 1/4$.

- 2. For every $s \in [-p_\ast /(1-p_\ast ), 1]$ and every $i \in I$, we have

  $$
  0 \le D(p_i, s) \le D(p_\ast , s), \qquad J_i D(p_i, s) \le J_\ast D(p_\ast , s), \qquad D(p_i, 0) = 0, \qquad D(p_i, 1) = -\log p_i. \tag{5.4}
  $$

    Moreover, for every negative tilt $s = -b$ with $0 \lt b \le p_\ast /(1-p_\ast )$,

  $$
  D(p_\ast , -b) \le \log(1+b) \le b. \tag{5.5}
  $$

- 3. Suppose each active color $a \in I$ uses a response $F_a(z) = \exp(z_a + \theta \sum_{i \in I \setminus \lbrace a\rbrace } z_i)$ with $\theta \in (0,1)$, each inactive color $a \in [r] \setminus I$ uses the same response $F_a(z) = h \exp(\tau \sum_{i \in I} z_i)$ with $h \gt 0$ and $\tau \in (0,1)$, and $B(z) = \sum_t b_t e^{t \cdot z}$ is a single unrestricted common buffer with $b_t \ge 0$. Then the pointwise inequalities $F_a(z) + B(z) \ge C + P(z)$ for all $a \in [r] \setminus I$ reduce to the single inequality $h \exp(\tau \sum_{i \in I} z_i) + B(z) \ge C + P(z)$, the buffer fee $\sum_t b_t e^{K(t)}$ is counted once regardless of $\lvert [r] \setminus I \rvert$, and the strict price inequality in (5.2) follows from

  $$
  \sum_{a \in I} \exp\negthinspace \Bigl(-u_a - J_a \log p_a + \sum_{i \in I \setminus \lbrace a\rbrace } J_i D(p_i, \theta)\Bigr) + h \exp\negthinspace \Bigl(\sum_{i \in I} J_i D(p_i, \tau)\Bigr) \sum_{a \in [r] \setminus I} e^{-u_a} \le C_{\mathrm{net}} \tag{5.6}
  $$

    whenever $\sum_t b_t e^{K(t)} \lt C - C_{\mathrm{net}}$. If $[r] \setminus I = \emptyset$, the inactive sum in (5.6) is empty and no inactive pointwise test is required; conversely, any certificate that also validates an inactive response remains valid when $[r] \setminus I = \emptyset$.

*Proof.* For part (1), the map $p \mapsto p/(1-p)$ is strictly increasing on $(0,1)$, so $p_i \ge p_\ast$ implies $-p_i/(1-p_i) \le -p_\ast /(1-p_\ast ) \le -b$, with strict inequality whenever $b \lt p_\ast /(1-p_\ast )$ or $p_i \gt p_\ast$. The four strict inequalities in (5.3) reduce by cross-multiplication to $172 \lt 175$, $589 \lt 600$, $399 \lt 400$, and $3621 \lt 3700$.

For part (2), nonnegativity $D(p_i, s) \ge 0$, monotonicity $D(p_i, s) \le D(p_\ast , s)$ in $p$, and the boundary values $D(p_i, 0) = 0$ and $D(p_i, 1) = -\log p_i$ follow from Lemma 2.1. Directly, setting $m_0 = 1 - s + s/p$ and $n_0 = 1 - s$, we have $p m_0 + (1-p) n_0 = 1$ with $m_0 \ge 0$ and $n_0 \gt 0$ for $s \lt 1$; convexity of $v \mapsto v \log v$ gives $D(p,s) \ge 0$, and on $m_0 \gt 0$ differentiation yields $\partial_p D(p,s) = n_0(\log(m_0/n_0) - m_0/n_0 + 1) \le 0$, which extends by continuity to $m_0 = 0$ and $s = 1$. Multiplying $0 \le D(p_i, s) \le D(p_\ast , s)$ by $0 \lt J_i \le J_\ast$ yields (5.4). When $s = -b$ with $0 \lt b \le p_\ast /(1-p_\ast )$, the two logarithm arguments at $p = p_\ast$ satisfy $0 \le m_0 = 1 + b - b/p_\ast \lt 1 \lt 1 + b = n_0$, while the tilted weights $p_\ast m_0 \ge 0$ and $(1-p_\ast ) n_0 \gt 0$ multiplying $\log m_0$ and $\log n_0$ in (5.1) sum to $p_\ast m_0 + (1-p_\ast ) n_0 = 1$. Bounding both logarithms by $\log(1+b)$ yields

$$
D(p_\ast , -b) = p_\ast m_0 \log m_0 + (1-p_\ast ) n_0 \log n_0 \le \bigl(p_\ast m_0 + (1-p_\ast ) n_0\bigr)\log(1+b) = \log(1+b) \le b, \tag{5.7}
$$

which establishes (5.5).

For part (3), in (2.11) the unrestricted buffer $B(z)$ enters the cost sum as a single term $\sum_t b_t e^{K(t)}$ independent of $\lvert [r] \setminus I \rvert$. Assigning the same response $F_a(z) = h \exp(\tau \sum_{i \in I} z_i)$ to every inactive color $a \in [r] \setminus I$ makes the pointwise condition $F_a + B \ge C + P$ identical for all $a \in [r] \setminus I$, while the inactive response costs sum linearly over $a \in [r] \setminus I$ to the second term of (5.6). Since $D(p_a, 1) = -\log p_a$ for each $a \in I$, adding $\sum_t b_t e^{K(t)} \lt C - C_{\mathrm{net}}$ to (5.6) yields the strict price inequality in (5.2). When $[r] \setminus I = \emptyset$, the inactive sum vanishes and the active responses alone cover $[r]$. ∎

We also record the two exact rational lower bounds on $e^u$ and the logarithm upper bound used in our primary and independent recount verifications, which are implemented in exact integer and rational arithmetic in Section 8.

**Lemma 5.2.** The following exact rational enclosures hold for all real arguments.

- 1. Let $k \in {\mathbb{Z}}_{\ge 1}$, let $D_0 \in {\mathbb{Z}}_{\ge 1}$, and let $u \in {\mathbb{Q}}$. Set $q_0 = \lfloor D_0(1 + u/2^k) \rfloor / D_0$. If $q_0 \ge 0$, define $q_{j+1} = \lfloor D_0 q_j^2 \rfloor / D_0$ for $0 \le j \lt k$. Then $0 \le q_k \le e^u$.

- 2. Let $B_0 \in {\mathbb{Z}}_{\ge 1}$ and let $u \in {\mathbb{Q}}$. Set $s = u/4096$, define the degree-$9$ Taylor polynomial $T_9(s) = \sum_{j=0}^9 s^j/j!$, and set $z_0 = \max(0,\thinspace \lfloor B_0 T_9(s) \rfloor / B_0)$. Define $z_{j+1} = \lfloor B_0 z_j^2 \rfloor / B_0$ for $0 \le j \lt 12$. Then $0 \le z_{12} \le e^u$, unconditionally for positive, zero, and negative $u$.

- 3. For every rational $x \gt 0$, set $v = (x-1)/(x+1) \in (-1,1)$. Then the truncated odd-power series bounds $\log x$ from above by

  $$
  \log x \le 2 \sum_{k=0}^{31} \frac{v^{2k+1}}{2k+1} + \frac{2 \lvert v \rvert^{65}}{65(1 - v^2)}. \tag{5.8}
  $$

*Proof.* For part (1), $1 + w \le e^w$ holds for all $w \in {\mathbb{R}}$ (positive, zero, or negative), and floor division rounds toward $-\infty$, so $0 \le q_0 \le 1 + u/2^k \le e^{u/2^k}$. Because squaring is nondecreasing on $[0,\infty)$, induction on $j$ gives $0 \le q_j \le e^{2^j u / 2^k}$ for every $0 \le j \le k$, yielding $0 \le q_k \le e^u$.

For part (2), Taylor's theorem with Lagrange remainder gives

$$
e^s - T_9(s) = \frac{e^{\xi}}{10!} s^{10} \ge 0 \tag{5.9}
$$

for some $\xi$ between $0$ and $s$, because the remainder order $10$ is even and $e^{\xi} \gt 0$. This holds for every $s \in {\mathbb{R}}$, including all negative $s$. Since $e^s \gt 0$, flooring $T_9(s)$ on the $1/B_0$ grid and clamping below at $0$ gives $0 \le z_0 \le e^s$. Twelve downward-rounded squarings preserve $0 \le z_j \le e^{2^j s}$ and produce $0 \le z_{12} \le e^{4096 s} = e^u$.

For part (3), $x = (1+v)/(1-v)$ implies $\log x = \int_0^v 2(1-w^2)^{-1}\thinspace dw = 2 \sum_{k=0}^{\infty} v^{2k+1}/(2k+1)$. The remainder after $k = 31$ has magnitude at most $\frac{2}{65}\sum_{k=32}^{\infty} \lvert v \rvert^{2k+1} = 2\lvert v \rvert^{65}/(65(1-v^2))$, establishing (5.8) for both $x \gt 1$ and $0 \lt x \lt 1$. ∎

These three enclosures are also recorded and instantiated in Proposition 8.1(e). In particular, to verify an upper bound $e^L \lt U$ using only a downward-rounded exponential lower bound $\underline{\exp}(-L) \le e^{-L}$, it suffices to check $\underline{\exp}(-L) U \gt 1$; to verify $\log x \le a/100$ for $x \gt 0$, it suffices to check $x \le \underline{\exp}(a/100)$. For $p_\ast \in (0,1)$ and $s \in (-p_\ast /(1-p_\ast ), 1)$, we write $\tilde{D}(p_\ast , s)$ for the exact rational upper bound on $D(p_\ast , s)$ obtained by substituting the upper bound (5.8) for both logarithms in (5.1), which is valid because the tilted weights $p_\ast (1 - s + s/p_\ast )$ and $(1-p_\ast )(1-s)$ are positive.

### 5.2. Two-column degree-18 profiles

We now prove the four two-column pricing profiles, corresponding to profile indices $1$–$4$ of Table 2. Rows $1$ and $2$ supply the two-column profiles used both in the baseline three-color construction of Remark 4.6 (where $r = 3$, with a single inactive color $a = 3$) and in the stacked hierarchy of Section 4 (with arbitrary inactive color sets). Rows $3$ and $4$ provide lower-threshold two-column profiles for arbitrary inactive color sets.

| Index | $p_\ast$ | $J_\ast$ | $\theta$ | $t$ | $h$ | $A$ | $B$ | $b$ | $C$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | $1/4$ | $17/5$ | $0.32135$ | $0.53349$ | $0.90873$ | $0.50708217$ | $0.56583513$ | $0.15940467$ | $0.85090$ |
| 2 | $1/4$ | $17/5$ | $0.19884$ | $0.386825$ | $0.760652$ | $0.32494393$ | $0.25337756$ | $0.09383386$ | $0.68812$ |
| 3 | $7/50$ | $9/2$ | $0.16$ | $0.32$ | $0.69$ | $0.24958497$ | $0.16285161$ | $0.07505635$ | $0.5925$ |
| 4 | $7/50$ | $9/2$ | $0.24$ | $0.44$ | $0.82$ | $0.39162400$ | $0.34919782$ | $0.11159830$ | $0.7570$ |

**Table 3.** Exact rational parameters for the four two-column degree-$18$ profiles of Proposition 5.3, matching profile indices $1$–$4$ of Table 2.

**Proposition 5.3.** Let $r \ge 2$ and let $I = \lbrace 1,2\rbrace \subseteq [r]$ be a set of two active colors. Select one of the four rows of Table 3. Assume that $0 \lt J_i \le J_\ast$ for $i \in I$, and that $p_i \in (1/4, 1)$ for indices $1$ and $2$, or $p_i \in [7/50, 1)$ for indices $3$ and $4$. Suppose that real prices $(u_a)_{a \in [r]}$ satisfy

$$
\sum_{a \in I} \exp\negthinspace \Bigl(-u_a - J_a \log p_a + \sum_{i \in I \setminus \lbrace a\rbrace } J_i D(p_i, \theta)\Bigr) + h \exp\negthinspace \Bigl(\sum_{i \in I} J_i D(p_i, t)\Bigr) \sum_{a \in [r] \setminus I} e^{-u_a} \le C. \tag{5.10}
$$

Then (2.11) of Theorem 2.5 holds with active responses $F_1(x,y) = e^{x + \theta y}$ and $F_2(x,y) = e^{y + \theta x}$, common inactive response $F_a(x,y) = h e^{t(x+y)}$ ($a \in [r] \setminus I$), constant $c = C + 10^{-5}$, polynomial $P(x,y) = A(x+y) + B(1 + b(x+y)/16)^{16} xy$, and unrestricted buffer $B_{\mathrm{buf}}(x,y) = \beta_0 e^{-\alpha_0(x+y)}$, where $(\beta_0, \alpha_0) = (10^{-8}, 1/3)$ for indices $1$–$2$ and $(\beta_0, \alpha_0) = (10^{-6}, 4/25)$ for indices $3$–$4$. In particular, for $r = 3$ and indices $1$–$2$, the inactive sum in (5.10) reduces to the single term $e^{-u_3}$ used in Remark 4.6.

*Proof.* We first verify admissibility and buffer fees using Lemma 5.1. Every response tilt lies in $(0,1]$, and the negative buffer tilt $-\alpha_0$ is strictly admissible for all $i \in I$ by Lemma 5.1(1): for indices $1$–$2$ we require $p_i \gt 1/4$ (strictly inside $(-p_i/(1-p_i), 0)$, leaving room for the positive density margin in Theorem 2.5), and for indices $3$–$4$ we have $4/25 \lt 7/43 = p_\ast /(1-p_\ast )$ by (5.3). (Note that the rational inequality $4/25 \lt 7/43$ is verified directly above and is not asserted separately inside the finite strip verifications for indices $3$–$4$.)

For indices $1$–$2$, Lemma 5.1(2) gives $D(p_i, -1/3) \le D(1/4, -1/3) \le \log(4/3)$. Since $J_1 + J_2 \le 34/5 \lt 7$, the single buffer term has fee at most

$$
10^{-8} \exp\negthinspace \bigl((J_1 + J_2)\log(4/3)\bigr) \lt 10^{-8} \Bigl(\frac{4}{3}\Bigr)^7 = 10^{-8} \cdot \frac{16384}{2187} \lt 10^{-8} \cdot 1000 = 10^{-5}. \tag{5.11}
$$

For indices $3$–$4$, Lemma 5.1(2) gives $D(p_i, -4/25) \le \log(29/25)$, and $J_1 + J_2 \le 9$, so the buffer fee is at most

$$
10^{-6} \Bigl(\frac{29}{25}\Bigr)^9 \lt 10^{-5}, \tag{5.12}
$$

because $29^9 \lt 10 \cdot 25^9$. In all four rows, the buffer fee is strictly below $c - C = 10^{-5}$, so (5.10) and Lemma 5.1(3) imply the strict price inequality of (5.2).

Next we pass to sum and difference coordinates. Write $S = x + y$, $Z = (x - y)/2$, $q = (1 + \theta)/2$, $d = 1 - \theta$, $L(S) = B(1 + bS/16)^{16}$, and $F(S) = c + AS + L(S) S^2/4$. Because $xy = S^2/4 - Z^2$, we have $c + P(x,y) = F(S) - L(S) Z^2$. Since $A, B, b \gt 0$, the polynomial $P$ has zero constant term and nonnegative monomial coefficients. Moreover, $x + \theta y = qS + dZ$ and $y + \theta x = qS - dZ$, while $F(S) - L(S) Z^2$, $h e^{tS}$, and $\beta_0 e^{-\alpha_0 S}$ are invariant under swapping $(x,y)$, which sends $Z \mapsto -Z$. Therefore, to establish $F_a(x,y) + B_{\mathrm{buf}}(x,y) \ge c + P(x,y)$ for all $a \in [r]$ and all $x,y \in {\mathbb{R}}$, it suffices to prove for all $S, Z \in {\mathbb{R}}$ that

$$
F(S) - L(S) Z^2 \le \min\lbrace e^{qS + dZ},\thinspace h e^{tS}\rbrace + \beta_0 e^{-\alpha_0 S}. \tag{5.13}
$$

The same $(x,y)$-symmetry applies in the independent recount, which sets $Z' = (y - x)/2 = -Z$ (so $x + \theta y = qS - dZ'$) and proves (5.13) for $e^{x + \theta y}$ and $h e^{tS}$, automatically covering $e^{y + \theta x}$.

We prove (5.13) outside a finite strip in $S$ by elementary tail bounds, and inside the strip by two independent finite exact computations (Section 8).

In the primary proof for indices $1$–$2$, the rational rows satisfy $0 \lt A, c \lt 1$, $1/4 \lt B \lt 3/5$, $9/100 \lt b \lt 16/100$, $\theta - b \ge 1/10$, $t \ge \theta$, and $7/10 \lt h \lt 1$.

- For $S = -v \le -80$, the bounds $9/100 \lt b \lt 16/100$ give $1 - bv/16 \lt 1 - 9/20 \lt 4/5 \le v/100$ and $bv/16 - 1 \lt v/100$, so $\lvert 1 - bv/16 \rvert \le v/100$. Since $L(-v) \ge 0$, the left-hand side of (5.13) is at most $1 + \frac{3}{5}(v/100)^{16} v^2/4$. At $v = 80$, this bound is $1 + 960(4/5)^{16} \lt 1600$, while the primary check verifies $e^{80/3} \gt 10^8 \cdot 1600$ via $\underline{\exp}(40/3)^2 \gt 10^8 \cdot 1600$. Dividing by $v^{18}$, the polynomial bound decreases while $e^{v/3}/v^{18}$ increases for $v \ge 80$ since $1/3 - 18/80 = 13/120 \gt 0$.

- For $S \ge 80$, if $\lvert Z \rvert \ge \frac{51}{100} S$, then $S^2/4 - Z^2 \le -\frac{101}{10000} S^2$, and the rational check $\frac{1}{4}(1 + 5b)^{16} \ge 2$ implies $L(S) \ge 2$, giving $F(S) - L(S) Z^2 \le 1 + S - \frac{202}{10000} S^2 \lt 0$ for all $S \ge 80$. If $\lvert Z \rvert \lt \frac{51}{100} S$, then $qS + dZ \gt (\theta - \frac{1}{100}) S$, and $h e^{tS} \gt \frac{7}{10} e^{4/5} e^{(\theta - 1/100) S} \gt e^{(\theta - 1/100) S}$ since $\frac{7}{10} e^{4/5} \gt \frac{7}{10}(1 + \frac{4}{5}) = \frac{63}{50} \gt 1$. Meanwhile $L(S) \le \frac{3}{5} e^{bS}$ and $e^{bS} \ge 1$ give $F(S) - L(S) Z^2 \le (1 + S + \frac{3}{20} S^2) e^{bS}$. Since $\theta - b - \frac{1}{100} \ge \frac{9}{100}$, the verified inequality $e^{36/5} \gt 1 + 80 + \frac{3}{5} \cdot 1600$ certifies $S = 80$, and comparing logarithmic derivatives shows $(1 + \frac{3}{10} S)/(1 + S + \frac{3}{20} S^2) \lt 2/S \le 1/40 \lt 9/100$, establishing (5.13) for all $S \ge 80$.

In the primary proof for indices $3$–$4$, the rational rows satisfy $0 \lt A, c \lt 1$, $1/7 \lt B \lt 2/5$, $7/100 \lt b \lt 23/200$, $\theta - b \ge 2/25$, $t \ge \theta$, and $h \gt 2/3$ (with $C \gt 0$ directly on both rows).

- For $S = -v \le -135$, we have $b/16 \lt 1/135$, so $\lvert 1 - bv/16 \rvert \le v/135$ and $F(-v) \le 1 + \frac{2}{5}(v/135)^{16} v^2/4$. At $v = 135$, this is $1823.5 \lt 1900$, while the primary check verifies $e^{108/5} \gt 10^6 \cdot 1900$ via $\underline{\exp}(54/5)^2 \gt 10^6 \cdot 1900$. Persistence for $v \ge 135$ follows from $4/25 \gt 18/135 = 2/15$.

- For $S \ge 128$, if $\lvert Z \rvert \ge \frac{51}{100} S$, the rational check $\frac{1}{7}(1 + 8b)^{16} \ge 2$ gives $L(S) \ge 2$ and $1 + S - \frac{202}{10000} S^2 \lt 0$. If $\lvert Z \rvert \lt \frac{51}{100} S$, then $qS + dZ \gt (\theta - \frac{1}{100}) S$, and $h e^{tS} \gt \frac{2}{3} e^{32/25} e^{(\theta - 1/100) S} \gt e^{(\theta - 1/100) S}$ by the elementary bound $\frac{2}{3} e^{32/25} \gt \frac{2}{3}(1 + \frac{32}{25}) = \frac{38}{25} \gt 1$. Meanwhile $F(S) \le (1 + S + \frac{1}{10} S^2) e^{bS}$ and $\theta - b - \frac{1}{100} \ge \frac{7}{100}$. The verified inequality $e^{224/25} \gt 1 + 128 + \frac{2}{5} \cdot 4096$ certifies $S = 128$, and $2/128 \lt 7/100$ extends it to all $S \ge 128$.

On the remaining finite strip $[-80, 80]$ (indices $1$–$2$) or $[-135, 128]$ (indices $3$–$4$), we have $1 + bS/16 \gt 0$, so $L, L', L'' \gt 0$. On a subinterval $[l, r]$ with midpoint $m = (l+r)/2$, choose any rational $u$ (selected by bisection; no accuracy property is required) and write $e = e^u$. By convexity of $\exp$ and completing the square in $Z$,

$$
e^{qS + dZ} + L(S) Z^2 \ge e(1 + qS + dZ - u) + L(S) Z^2 \ge e(1 + qS - u) - \frac{e^2 d^2}{4 L(S)}. \tag{5.14}
$$

Because $1/L(S) = B^{-1}(1 + bS/16)^{-16}$ is convex on $[l, r]$, the right-hand side of (5.14) is concave in $S$; it is also concave in $e$. Similarly, $h e^{tS} + L(S) Z^2 \ge h e^{tm}(1 + t(S - m))$ is affine in $S$ and linear in $h e^{tm}$. Evaluating each minorant at the lesser value across the two endpoints of an exact rational enclosure of $e^u$ or $h e^{tm}$ (obtained as fourth powers of enclosures at $u/4$ and $tm/4$; Proposition 8.1) lower-bounds a single concave function of $S$ at both endpoints $l$ and $r$.

To upper-bound $F(S) = c + AS + L(S) S^2/4$ by an adjusted chord on $[l, r]$, differentiate twice and use $L \gt 0$, $L'' \gt 0$, and monotonicity of $L'(S) = bB(1 + bS/16)^{15} \gt 0$:

$$
F''(S) = \frac{L(S)}{2} + S L'(S) + \frac{S^2 L''(S)}{4} \ge S L'(S) \ge -\max(0, -l) L'(r) =: -M. \tag{5.15}
$$

Thus $S \mapsto F(S) + \frac{M}{2} S^2$ is convex on $[l, r]$. Writing $S = (1-\lambda)l + \lambda r$ with $\lambda \in [0,1]$, convexity gives the adjusted chord bound

$$
F(S) \le (1-\lambda) F(l) + \lambda F(r) + \frac{M}{2}\lambda(1-\lambda)(r-l)^2 \le (1-\lambda) F(l) + \lambda F(r) + \frac{M(r-l)^2}{8}. \tag{5.16}
$$

Hence, if both concave minorants dominate $F(s) + M(r-l)^2/8$ at $s = l$ and $s = r$, then (5.13) holds throughout $[l, r]$ for all $Z \in {\mathbb{R}}$ without using the positive buffer.

The independent recount proves (5.13) with different tails and a degree-$18$ Bernstein test (note that for indices $1$–$2$, the recount certifies (5.13) directly with $c = C + 10^{-5}$, while the fee bound (5.11) is verified in the primary check and directly above). Setting $Z' = (y-x)/2$:

- For indices $1$–$2$ and $S \le -100$, we have $c + AS \lt 0$ and $\lvert 1 + bS/16 \rvert \le \lvert S \rvert/100$, giving $F(S) \le \lvert S \rvert^{18}/(4 \cdot 100^{16}) \lt 10^{-8}(\lvert S \rvert/3)^{18}/18! \le 10^{-8} e^{-S/3}$ via $3^{18} \cdot 18! \lt 4 \cdot 10^{24}$. For $S \ge 256$, if $Z' \ge \frac{11}{20} S$, then $L(S)((Z')^2 - S^2/4) \ge \frac{21}{1600} S^2 \gt 1 + S \gt c + AS$; otherwise $qS - dZ' \gt \frac{21\theta - 1}{20} S \ge \frac{3}{20} S$ (using $\theta \ge 99/500$) and both responses are at least $\frac{3}{4} e^{3S/20}$, verified against $F(256)$ at $S = 256$ and persisting since $F(S)/S^{18}$ decreases while $e^{3S/20}/S^{18}$ increases for $S \gt 120$.

- For indices $3$–$4$ and $S = -v \le -160$, $c + AS \lt 0$ and $F(-v) \le v^{18}/(4 \cdot 135^{16}) \lt 10^{-6} e^{4v/25}$, checked at $v = 160$ and persisting since $4/25 \gt 18/160$. For $S \ge 256$, if $Z' \ge \frac{11}{20} S$, then $L(S)((Z')^2 - S^2/4) \ge \frac{21}{2800} S^2 \gt 1 + S$; otherwise $qS - dZ' \ge (\theta - \frac{1}{20}(1-\theta))S \ge \frac{118}{1000} S \gt \frac{117}{1000} S$, so both responses are at least $\frac{2}{3} e^{117 S / 1000}$, checked at $S = 256$ and persisting since $117/1000 \gt 18/256$.

On the finite region $[-100, -8] \cup [-8, 256]$ (indices $1$–$2$) or $[-160, -16] \cup [-16, 256]$ (indices $3$–$4$), the recount certifies $F \lt 0$ directly on the left interval and compares $F$ against concave chords on the right interval (where $L \gt 0$). For any $0 \le \eta \le e^u$ computed by Lemma 5.2(1) with $k = 40$ and $D_0 = 10^{33}$, we have $e^s \ge \eta(1 + s - u)$ for all $s \in {\mathbb{R}}$ (by convexity when $1 + s - u \ge 0$, and trivially otherwise). Completing the square gives the concave minorant $\eta(1 + qS - u) - \eta^2 d^2 / (4 L(S))$, which dominates its endpoint chord on $[l, r]$. Writing $v = (S - l)/(r - l) \in [0,1]$, the degree-$16$ Bernstein coefficients of $L$ are $k_i = B(1 + bl/16)^{16-i}(1 + br/16)^i$ for $0 \le i \le 16$ (and $0$ otherwise). Multiplying by $S^2 = ((1-v)l + vr)^2$ and dividing by $\binom{18}{i}$ yields the exact degree-$18$ Bernstein coefficients of $F$, with $j = 18 - i$:

$$
f_i = c + A\frac{jl + ir}{18} + \frac{j(j-1) k_i l^2 + 2ij k_{i-1} lr + i(i-1) k_{i-2} r^2}{4 \cdot 18 \cdot 17}. \tag{5.17}
$$

An affine function with endpoint values $a_0, a_1$ has degree-$18$ Bernstein coefficients $(j a_0 + i a_1)/18$. Because the Bernstein basis is nonnegative and sums to $1$, strict coefficientwise domination $f_i \lt (j a_0 + i a_1)/18$ ($0 \le i \le 18$) certifies $[l, r]$ for all $Z \in {\mathbb{R}}$.

By a finite exact computation described in Section 8, both the primary bisection (depth cap $24$) and the independent Bernstein recount (rejecting upon reaching depth $22$) terminate and certify all four rows (independently verified in $288$ strips for indices $1$–$2$ and $207$ strips for indices $3$–$4$, for $495$ one-dimensional strips in total). This establishes (5.13) and completes the proof. ∎

### 5.3. Simplex Bernstein reduction and tail domination

For $m \in \lbrace 3, 4, 5\rbrace$ active colors, the witness polynomial $P$ is a symmetric polynomial of degree $d \in \lbrace 7, 9\rbrace$. Fix a scale $S \in {\mathbb{Z}}_{\ge 1}$ and a finite set of canonical nonincreasing exponent tuples $\lambda = (\lambda_1, \dots, \lambda_m) \in {\mathbb{Z}}_{\ge 0}^m$ satisfying $1 \le \lvert \lambda \rvert \le d$ (where $\lvert \lambda \rvert = \sum_{i=1}^m \lambda_i$). Canonical nonincreasing ordering prevents duplicate orbit entries. Given positive integer weights $w_\lambda$ with $\sum_\lambda w_\lambda \le 3S$, define

$$
P(z_1, \dots, z_m) = \frac{1}{S m!} \sum_\lambda w_\lambda \sum_{\pi \in S_m} \prod_{i=1}^m z_i^{\lambda_{\pi(i)}}, \tag{5.18}
$$

where the inner sum runs over all $m!$ permutations with multiplicity. Clearly $P$ is symmetric, has zero constant term, and has nonnegative monomial coefficients summing to $\frac{1}{S}\sum_\lambda w_\lambda \le 3$.

We now establish the general reduction from $m$-variable pointwise bounds to finite two-dimensional box certifications.

**Lemma 5.4.** Let $m \in \lbrace 3, 4, 5\rbrace$, $M = m - 1$, $d \in \lbrace 7, 9\rbrace$, and $N_0 \in \lbrace 256, 512, 1024\rbrace$. Let $P$ be defined by (5.18) with $1 \le \lvert \lambda \rvert \le d$ and $\sum_\lambda w_\lambda \le 3S$, and let $C \in (0,1)$. Fix positive rationals $\theta \in (0,1)$, $b, q, \gamma_0, A_0, H$, and optionally an inactive pair $(h, \tau)$ with $h \gt 0$ and $\tau \in (0,1)$. Consider active responses $F_a(z) = \exp(z_a + \theta \sum_{i \ne a} z_i)$ ($a \in [m]$), optional inactive response $F_{\mathrm{in}}(z) = h \exp(\tau \sum_{i=1}^m z_i)$, and common buffer

$$
B(z) = \gamma_0 \sum_{a=1}^m e^{-b z_a}\Bigl(A_0 + H \exp\Bigl(q \sum_{i \ne a} z_i\Bigr)\Bigr). \tag{5.19}
$$

Assume that $\gamma_0 \le 1$, $A_0 \ge 1$, $H \ge 1$, $M\theta \gt b$, $Mq \gt b$, $b \gt d / N_0$, and, when the inactive response is present, $M\tau \gt b$ and $h \ge \gamma_0$. Assume further that the tail endpoint inequality

$$
e^{b N_0} \gt 4 \gamma_0^{-1} \bigl((2m-3) N_0\bigr)^d \tag{5.20}
$$

holds. For $x \le t$ and $y_1 \ge \dots \ge y_M \ge x$ with $\frac{1}{M}\sum_{i=1}^M y_i = t$, define the reduced right-hand side

$$
\Phi_R(x, t) = R(x, t) + \gamma_0 e^{-bx}\bigl(A_0 + H e^{M q t}\bigr), \tag{5.21}
$$

where $R(x, t) = e^{x + M\theta t}$, and also $R(x, t) = h e^{\tau(x + Mt)}$ when inactive colors are present.

- 1. For every $z \in {\mathbb{R}}^m$, sorting its coordinates as $x = \min_i z_i$ and $y_1 \ge \dots \ge y_M \ge x$ with mean $t = \frac{1}{M}\sum_{i=1}^M y_i \ge x$, the inequality $F_a(z) + B(z) \ge C + P(z)$ holds for all active (and, when present, inactive) responses whenever $C + P(x, y_1, \dots, y_M) \le \Phi_R(x, t)$ holds for every required $R$.

- 2. Whenever $r = \max(\lvert x \rvert, \lvert t \rvert) \ge N_0$ and $x \le t$, we have $\max(\lvert x \rvert, \lvert y_1 \rvert, \dots, \lvert y_M \rvert) \le (2m-3)r$ (sharp at $x = y_2 = \dots = y_M = -r$, $t = r$), and $C + P(x, y_1, \dots, y_M) \le \Phi_R(x, t)$ holds automatically for every required $R$.

- 3. On the finite region $-N_0 \le x \le t \le N_0$, there is a finite family $\lbrace Q_\omega(x,t)\rbrace _{\omega \in \Omega}$ of bivariate polynomials of total degree at most $d$ such that $C + P(x, y_1, \dots, y_M)$ is a convex combination of $\lbrace Q_\omega(x,t)\rbrace _{\omega \in \Omega}$, where:

  - for $m = 3$ and $d = 7$, $\lvert \Omega \rvert = 8$ (four degree-$3$ Bernstein polynomials in the squared-difference variable $\rho \in [0,1]$ on each half $[0, 1/2]$ and $[1/2, 1]$);

  - for $m \in \lbrace 4, 5\rbrace$ and $d \in \lbrace 7, 9\rbrace$, $\Omega = \lbrace \alpha \in {\mathbb{Z}}_{\ge 0}^M : \lvert \alpha \rvert = d\rbrace$ has size $\binom{d+M-1}{M-1}$ (namely $36$ and $120$ for $d = 7$; $55$ and $220$ for $d = 9$), corresponding to the homogeneous degree-$d$ simplex Bernstein basis $\binom{d}{\alpha} u^\alpha$.

- 4. Let $\mathcal{Q}$ be a finite partition of $[-N_0, N_0]^2$ into dyadic squares of center $(X/d_s, Y/d_s)$ and radius $N_0/d_s$ at dyadic scale $d_s = 2^{\mathrm{depth}}$. If $Q_\omega(x, t) \le \Phi_R(x, t)$ holds on every square of $\mathcal{Q}$ satisfying $X - Y \lt 2 N_0$, for every $\omega \in \Omega$ and every required $R$, then $C + P(z) \le F_a(z) + B(z)$ holds for all $z \in {\mathbb{R}}^m$ and all active (and, when present, inactive) responses.

*Proof.* For part (1), $P$, $B$, and $F_{\mathrm{in}}$ are symmetric in $z_1, \dots, z_m$. Since $\theta \lt 1$, writing $F_a(z) = \exp((1-\theta) z_a + \theta \sum_{i=1}^m z_i)$ shows that $\min_{a \in [m]} F_a(z)$ is attained at any index $a_\ast$ with $z_{a_\ast } = x = \min_i z_i$, with value $e^{x + M\theta t}$ (ties for the minimum remain among $y_1, \dots, y_M$ with value $x$, preserving $x \le y_M \le \dots \le y_1$ and $t \ge x$). Discarding the $m-1$ strictly positive buffer summands with $a \ne a_\ast$ yields (5.21), proving part (1).

For part (2), let $r = \max(\lvert x \rvert, \lvert t \rvert) \ge N_0$ with $x \le t$. If $y_i \lt 0$, then $x \le y_i \lt 0$ gives $\lvert y_i \rvert \le \lvert x \rvert \le r \le (2m-3)r$. If $y_i \ge 0$, then using $y_j \ge x$ for $j \ne i$ yields

$$
0 \le y_i = Mt - \sum_{j \ne i} y_j \le Mt - (M-1)x \le (2M - 1)r = (2m - 3)r. \tag{5.22}
$$

Equality holds in (5.22) when $x = y_2 = \dots = y_M = -r$ and $t = r$, giving $y_1 = (2m-3)r$. Since $\lvert x \rvert \le r \lt (2m-3)r$ and $(2m-3)r \gt 1$, every monomial of degree $1 \le \lvert \lambda \rvert \le d$ has absolute value at most $((2m-3)r)^d$. Using $C \lt 1$ and $\sum_\lambda w_\lambda \le 3S$, the triangle inequality gives

$$
C + P(x, y_1, \dots, y_M) \le 1 + 3\bigl((2m-3)r\bigr)^d \lt 4\bigl((2m-3)r\bigr)^d. \tag{5.23}
$$

Now observe that $x \le t$ and $\max(\lvert x \rvert, \lvert t \rvert) = r \gt 0$ exclude $t = -r$ unless $x = -r$, and exclude $x = r$ unless $t = r$. Thus every admissible pair $(x,t)$ with $\max(\lvert x \rvert, \lvert t \rvert) = r$ (including ties $x = t$ and all boundary corners $(-r,-r)$, $(-r,r)$, $(r,r)$) falls into at least one of three exhaustive branches:

- If $x = -r$, the first buffer term in (5.21) is $\gamma_0 A_0 e^{br} \ge \gamma_0 e^{br}$ since $A_0 \ge 1$.

- If $t = r$ and $x \ge 0$, the active response is $e^{x + M\theta r} \ge e^{M\theta r} \ge \gamma_0 e^{br}$ (as $M\theta \gt b$ and $\gamma_0 \le 1$), and when present the inactive response is $h e^{\tau(x + Mr)} \ge h e^{M\tau r} \ge \gamma_0 e^{br}$ (as $M\tau \gt b$ and $h \ge \gamma_0$).

- If $t = r$ and $x \lt 0$, the second buffer term in (5.21) is $\gamma_0 H e^{-bx + Mqr} \gt \gamma_0 e^{Mqr} \ge \gamma_0 e^{br}$ (as $-bx \gt 0$, $H \ge 1$, and $Mq \gt b$).

Hence $\Phi_R(x, t) \ge \gamma_0 e^{br}$ in all cases. By (5.20) and (5.23), the bound holds at $r = N_0$; since $\frac{d}{dr}(br - d \log r) = b - d/r \gt 0$ for all $r \ge N_0$, it holds for all $r \ge N_0$, proving part (2).

For part (3), consider first $m = 3$ and $d = 7$. Write $y_1 = t + (t - x)\sqrt{\rho}$ and $y_2 = t - (t - x)\sqrt{\rho}$ with $\rho \in [0,1]$ (taking $\rho = 0$ if $x = t$). In the symmetrization (5.18), swapping $y_1$ and $y_2$ negates $\sqrt{\rho}$ while preserving $P$, so every odd power of $\sqrt{\rho}$ cancels identically. Expanding $y_1^j y_2^k$ gives even terms $\binom{j}{a}\binom{k}{b}(-1)^b x^i t^{j+k-a-b} (t - x)^{a+b} \rho^{(a+b)/2}$ with $a + b = 2\ell \le 6$. Thus $C + P(x, y_1, y_2)$ is a polynomial of degree at most $3$ in $\rho$ and total degree at most $7$ in $(x, t)$. On each half $\rho = (r_0 + v)/2$ ($r_0 \in \lbrace 0,1\rbrace$, $v \in [0,1]$), expanding $\rho^\ell = 2^{-\ell} \sum_{e=0}^\ell \binom{\ell}{e} r_0^{\ell - e} v^e$ and writing $v^e = \sum_{l=e}^3 \frac{\binom{l}{e}}{\binom{3}{e}} \binom{3}{l} v^l (1-v)^{3-l}$ expresses $C + P$ as a convex combination of eight bivariate polynomials $Q_{r_0, l}(x,t)$ ($r_0 \in \lbrace 0,1\rbrace$, $0 \le l \le 3$) of total degree at most $7$.

Consider next $m \in \lbrace 4, 5\rbrace$ and $d \in \lbrace 7, 9\rbrace$. For $x \lt t$, set $s_i = (y_i - x)/(t - x)$ ($1 \le i \le M$) and $s_{M+1} = 0$, so $s_1 \ge \dots \ge s_M \ge 0$ and $\sum_{i=1}^M s_i = M$. Define $u_j = \frac{j}{M}(s_j - s_{j+1})$ for $1 \le j \le M$. Then $u_j \ge 0$, $\sum_{j=1}^M u_j = \frac{1}{M}\sum_{j=1}^M s_j = 1$ by telescoping, and

$$
s_i = \sum_{j=1}^M u_j v_{ji}, \qquad v_{ji} = \begin{cases} M/j & \text{if } i \le j,\\ 0 & \text{if } i \gt j. \end{cases} \tag{5.24}
$$

Thus $y_i = x + (t - x)\sum_{j=1}^M u_j v_{ji}$ for $1 \le i \le M$, which also covers ties among $y_i$ (on boundary faces $u_j = 0$) and full ties $x = y_1 = \dots = y_M = t$. Homogenizing each monomial of degree $\lvert \lambda \rvert \le d$ by $(\sum_{j=1}^M u_j)^{d - \lvert \lambda \rvert}$ expresses $C + P(x, y_1, \dots, y_M)$ as

$$
C + P(x, y_1, \dots, y_M) = \sum_{\lvert \alpha \rvert = d} \binom{d}{\alpha} u^\alpha Q_\alpha(x, t), \qquad \binom{d}{\alpha} = \frac{d!}{\prod_{j=1}^M \alpha_j!}. \tag{5.25}
$$

This representation is unique because a homogeneous polynomial in $u$ vanishing on the simplex $\lbrace u \in {\mathbb{R}}_{\ge 0}^M : \sum_j u_j = 1\rbrace$ vanishes on ${\mathbb{R}}_{\gt 0}^M$ by scaling and hence identically. Since the basis functions $\binom{d}{\alpha} u^\alpha$ are nonnegative and sum to $(\sum_{j=1}^M u_j)^d = 1$, $C + P$ is a convex combination of the $\binom{d+M-1}{M-1}$ bivariate polynomials $Q_\alpha(x,t)$, proving part (3).

For part (4), on a dyadic square of center $(X/d_s, Y/d_s)$ and radius $N_0/d_s$, every point $(x, t)$ satisfies $x - t \ge (X - Y - 2N_0)/d_s$. Hence any square with $X - Y \ge 2N_0$ satisfies $x \ge t$ throughout (meeting $\lbrace x \le t\rbrace$ at most at its upper-left corner when $X - Y = 2N_0$) and contains no point with $x \lt t$. The remaining squares of $\mathcal{Q}$ therefore cover $[-N_0, N_0]^2 \cap \lbrace x \lt t\rbrace$. By part (3), $C + P(x, y_1, \dots, y_M) \le \Phi_R(x, t)$ holds for all $(x, t) \in [-N_0, N_0]^2 \cap \lbrace x \lt t\rbrace$. Every point of the closed triangle $[-N_0, N_0]^2 \cap \lbrace x \le t\rbrace$, including the entire diagonal $x = t$ and both endpoints $(-N_0, -N_0)$ and $(N_0, N_0)$ (which are limits of $(-N_0, -N_0 + \varepsilon)$ and $(N_0 - \varepsilon, N_0)$ as $\varepsilon \downarrow 0$), lies in the closure of $[-N_0, N_0]^2 \cap \lbrace x \lt t\rbrace$. Continuity of both sides extends the inequality to the closed triangle. Combining this with parts (1) and (2) completes the proof. ∎

We now record the two independent exact algebraic methods used to extract the coefficient polynomials $Q_\omega(x,t)$ of Lemma 5.4 and to certify them on each unskipped dyadic square of center $(X/d_s, Y/d_s)$ and radius $N_0/d_s$ at dyadic scale $d_s = 2^{\mathrm{depth}}$.

**Remark 5.5.** On a dyadic square parameterized by $x = (X + N_0 \xi)/d_s$ and $t = (Y + N_0 \zeta)/d_s$ with $\xi, \zeta \in [-1, 1]$, every exponential term $w e^{L(x,t)}$ in $\Phi_R(x,t)$ has $w \gt 0$ and an affine exponent $L(x,t) = (ax + bt)/100 = L_0 + \Delta L$, where $L_0 = (aX + bY)/(100 d_s)$ and $\Delta L = N_0(a\xi + b\zeta)/(100 d_s)$. Regardless of the signs of $a$ and $b$ (in particular when $a \lt 0$), we have $\max_{\xi,\zeta \in [-1,1]} \lvert \Delta L \rvert = N_0(\lvert a \rvert + \lvert b \rvert) / (100 d_s)$. Whenever this maximum is at most $1$, we have $1 + \Delta L \ge 0$ throughout $[-1,1]^2$, so for any exact rational $0 \le e_0 \le e^{L_0}$ convexity gives the valid affine minorant $w e^{L(x,t)} \ge w e_0(1 + \Delta L)$ carrying the exact signed slopes $a, b$. Otherwise, we use the constant minorant $w e_1$ where $0 \le e_1 \le \exp(L_0 - \max \lvert \Delta L \rvert)$ at the square minimum of $L$. In our finite verifications (Section 8), the primary method uses the affine minorant for $\max \lvert \Delta L \rvert \le 1$, whereas the independent recount uses the conservatively stricter cutoff $\max \lvert \Delta L \rvert \lt 1$ and falls back to the constant minorant at equality. Both methods accept a square only when every required response $R$ passes simultaneously.

- 1. *Primary centered-monomial expansion and subdivision.* For $m \in \lbrace 4, 5\rbrace$, set $a = m - 2 \in \lbrace 2, 3\rbrace$. Because $m \in \lbrace 4, 5\rbrace$, the product $a(m-1) \in \lbrace 6, 12\rbrace$ is divisible by every $j \in \lbrace 1, \dots, m-1\rbrace$, so every entry $a v_{ji} = a(m-1)/j$ in (5.24) is an exact integer (specifically for $m \in \lbrace 4, 5\rbrace$; larger $m$ would use $\mathop{\mathrm{lcm}}\nolimits (1, \dots, m-1)/(m-1)$). Replacing each $y_i$ by $\frac{1}{a}\sum_j u_j((a - a v_{ji})x + a v_{ji} t)$, each $x$ by $\frac{1}{a}\sum_j u_j (ax)$, and padding each monomial of degree $\lvert \lambda \rvert \lt d$ by $d - \lvert \lambda \rvert$ factors of $\frac{1}{a}\sum_j u_j a$ (which raises the $u$-degree without changing the $(x,t)$-degree) yields exact integer coefficients for $Q_\alpha(x,t)$ with cleared denominator $S m! a^d \binom{d}{\alpha}$ (an exact integer since $\prod_j \alpha_j! \mid d!$, and divisible by $10^4$ since $10^4 \mid S$). Because every witness tuple has $\lvert \lambda \rvert \ge 1$, the $(0,0)$ monomial coefficient of the unshifted homogeneous polynomial vanishes identically before inserting $C$. (For $m = 3$, direct binomial expansion and degree-$3$ Bernstein conversion clear the common denominator $18 \cdot 8 \cdot 10^{16}$.) Ordering bivariate monomials with $(0,0)$ first, $(0,1)$ ($\zeta$-term) second, and $(1,0)$ ($\xi$-term) third pairs the affine $\zeta$-slope with the $(0,1)$ entry and the affine $\xi$-slope with the $(1,0)$ entry; by the triangle inequality on $[-1,1]^2$, a square is certified whenever the constant term of the affine minorant minus $Q_\omega$ is at least the sum of absolute values of all nonconstant coefficients. Under subdivision into the four children $(r_1, r_2) \in \lbrace -1, 1\rbrace ^2$, substituting $\xi = (r_1 + \xi')/2$, $\zeta = (r_2 + \zeta')/2$ and scaling numerators by $2^d$ maps $c_{a,b}$ to $\sum_{a \ge i,\thickspace b \ge j} c_{a,b}\binom{a}{i}\binom{b}{j} 2^{d-a-b} r_1^{a-i} r_2^{b-j}$ and multiplies the common denominator by $2^d$. Exponential lower bounds use Lemma 5.2(1) (with $k = 36$, $D_0 = 2^{100}$ for $m = 3$, and $k = 45$, $D_0 = 2^{150}$ for $m \in \lbrace 4,5\rbrace$).

- 2. *Independent cardinal interpolation and tensor Bernstein bisection.* Evaluate $C + P$ directly on the product of $d + 1$ equally spaced nodes in each of $x, t$ together with $\rho \in \lbrace 0, 1, 4, 9\rbrace$ ($m = 3$) or the simplex lattice $\lbrace \alpha/d : \lvert \alpha \rvert = d\rbrace$ ($m \in \lbrace 4, 5\rbrace$). Because the expanded polynomial identity holds globally on ${\mathbb{R}}^2$ (and for all $\rho$), exact rational interpolation on nodes outside $x \le t$ or outside $[0,1]$ recovers every $Q_\omega(x,t)$ with zero error. For $m \in \lbrace 4, 5\rbrace$, clearing coordinates by $G = d \mathop{\mathrm{lcm}}\nolimits (1, \dots, M)$ and multiplying each monomial by $G^{d - \lvert \lambda \rvert}$ gives exact integer evaluations with common denominator $S m! G^d$. The homogeneous degree-$d$ simplex cardinal polynomials

  $$
  L_\alpha(u) = \prod_{j=1}^M \frac{1}{\alpha_j!} \prod_{\ell=0}^{\alpha_j - 1} \Bigl(d u_j - \ell \sum_{h=1}^M u_h\Bigr) \tag{5.26}
  $$

    satisfy $L_\alpha(\beta/d) = \delta_{\alpha, \beta}$ for every $\lvert \beta \rvert = d$ (if $\beta \ne \alpha$, then $\sum_j \beta_j = \sum_j \alpha_j$ forces some $\beta_j \lt \alpha_j$, annihilating the $\ell = \beta_j$ factor) and therefore span the homogeneous degree-$d$ space by dimension count; multiplying their Bernstein weights by $(d!)^2$ yields exact integers. In any univariate coordinate on a target interval $[l_0, h_0]$ with $n + 1$ interpolation nodes, substituting $w = l_0(1-v) + h_0 v$ and $Z = v/(1-v)$ converts the Lagrange cardinal polynomial at node $i$ to its degree-$n$ Bernstein coefficients $[Z^k] \prod_{j \ne i} \frac{(l_0 - j) + (h_0 - j) Z}{i - j} / \binom{n}{k}$ (applied on $[0, 1/2]$ and $[1/2, 1]$ for $\rho$ when $m = 3$, and on $[-N_0, N_0]$ for $x$ and $t$). Applying the $[-N_0, N_0]$ conversion along the $t$-axis and then along the $x$-axis produces exact integer tensor Bernstein nets $c_{i,j}$ (with $i$ indexing $x$ and $j$ indexing $t$). One-dimensional de Casteljau bisection (substituting $v = w/2$, which replaces $c_k$ by $2^{-k}\sum_{i=0}^k \binom{k}{i} c_i$, and reversing order for the upper half) multiplied by $2^d$ remains integer-valued; applying it along the $x$-axis transposes the $(x,t)$ array to $(t, x')$, and applying it a second time along the $t$-axis transposes back to $(x', t')$, preserving the $(x,t)$ axis orientation and multiplying the common denominator by $2^{2d}$ ($2^{14}$ for $d = 7$ and $2^{18}$ for $d = 9$). Because the tensor Bernstein basis is nonnegative on $[0,1]^2$ with $\sum_{i=0}^d \binom{d}{i}(1-v)^{d-i} v^i = 1$ and $\sum_{i=0}^d \frac{i}{d} \binom{d}{i}(1-v)^{d-i} v^i = v$, an affine lower bound has tensor Bernstein coefficients equal to its values at $(i/d, j/d)$, so coefficientwise domination across $0 \le i, j \le d$ certifies the square. Exponential lower bounds use Lemma 5.2(2) with $B_0 = 10^{36}$.

### 5.4. Three-column degree-7 profiles

We now prove the three three-column profiles of degree $7$, corresponding to profile indices $5$, $6$, and $7$ of Table 2. Index $5$ requires all three colors to be active ($r = 3$) and is used in both Section 4 and Remark 4.6; indices $6$ and $7$ permit any number of inactive colors ($r \ge 3$).

**Proposition 5.6.** Let $I = \lbrace 1,2,3\rbrace \subseteq [r]$ be a set of three active colors, and suppose $p_\ast \le p_i \lt 1$ and $0 \lt J_i \le J_\ast$ for all $i \in I$, where $(p_\ast , J_\ast )$ and the remaining exact rational parameters are given by one of the following three cases:

- 1. (Index $5$, all-active $r = 3$.) Take $r = 3$, $p_\ast = 6/25$, $J_\ast = 17/5$, $\theta = 31/100$, $C_{\mathrm{net}} = 73/100$, $C = 7306/10000$, no inactive colors, and common buffer

  $$
  B(z) = \frac{1}{5000000} \sum_{a=1}^3 e^{-31 z_a / 100}\Bigl(180 + \exp\Bigl(\frac{3}{4}\sum_{i \ne a} z_i\Bigr)\Bigr). \tag{5.27}
  $$

- 2. (Indices $6$ and $7$, arbitrary $r \ge 3$.) Take $p_\ast = 7/50$, $J_\ast = 9/2$, either $(\theta, \tau, h, C_{\mathrm{net}}, C) = (0.20, 0.34, 0.604, 0.537, 0.5396)$ (index $6$) or $(\theta, \tau, h, C_{\mathrm{net}}, C) = (0.24, 0.38, 0.710, 0.620, 0.6226)$ (index $7$), and common buffer

  $$
  B(z) = 10^{-7} \sum_{a=1}^3 e^{-4 z_a / 25}\Bigl(500 + \exp\Bigl(\frac{69}{100}\sum_{i \ne a} z_i\Bigr)\Bigr). \tag{5.28}
  $$

Suppose that real prices $(u_a)_{a \in [r]}$ satisfy (5.6) (with the second sum empty in case (1), and using the indicated $(h, \tau)$ in case (2)). Then (2.11) of Theorem 2.5 holds with active responses $F_a(z) = \exp(z_a + \theta \sum_{i \in I \setminus \lbrace a\rbrace } z_i)$, common inactive response $F_a(z) = h \exp(\tau \sum_{i \in I} z_i)$ in case (2), buffer $B(z)$, constant $C$, and the corresponding symmetric degree-$7$ witness polynomial $P$ of scale $S = 10^{16}$ certified in Section 8.

*Proof.* We check admissibility and buffer fees via Lemma 5.1. In case (1), the negative tilt $-31/100$ is strictly admissible by (5.3) ($31/100 \lt 6/19$). Setting $d_s = (17/5) D(6/25, s)$, Lemma 5.1(2) bounds each column's divergence contribution by $d_s$. Using Lemma 5.2 (logarithm upper bounds $(-399/100, 28/100)$ and $(122/100, -138/100)$ via exponentiation in the primary check, and (5.8) in the recount), both exact verifications confirm

$$
d_{-31/100} \le 1, \qquad d_{-31/100} + 2 d_{3/4} \le 6, \qquad e \lt 3, \qquad e^6 \lt 410. \tag{5.29}
$$

Thus the total fee of (5.27) is strictly below $3(180 \cdot 3 + 410)/5000000 = 57/100000 \lt 6/10000 = C - C_{\mathrm{net}}$.

In case (2), the negative tilt $-4/25$ is strictly admissible by (5.3) ($4/25 \lt 7/43$). Setting $d_s = (9/2) D(7/50, s)$, both exact verifications (using logarithm upper bounds $(-4, 15/100)$ and $(166/100, -117/100)$ in the primary check, and (5.8) in the recount) confirm

$$
d_{-4/25} \le \frac{7}{10}, \qquad d_{-4/25} + 2 d_{69/100} \le \frac{89}{10}, \qquad e^{7/10} \lt \frac{21}{10}, \qquad e^{89/10} \lt 7400. \tag{5.30}
$$

Thus the total fee of (5.28) is strictly below $3(500 \cdot \frac{21}{10} + 7400) \cdot 10^{-7} = 0.002535 \lt 0.0026 = C - C_{\mathrm{net}}$. By Lemma 5.1(3), (5.6) implies the strict price inequality of (5.2) in all three profiles.

We next verify the hypotheses of Lemma 5.4 for $m = 3$ ($M = 2$, $2m - 3 = 3$, $d = 7$). Each witness weight table uses canonical nonincreasing three-digit keys of degree $1 \le \lvert \lambda \rvert \le 7$ and positive integer weights summing to at most $3 \cdot 10^{16}$ (also satisfying the harmless witness bounds $w_\lambda \le 2 \cdot 10^{16}$ and at most $30$ keys, matching the total number of valid partitions).

- In case (1), take $N_0 = 256$, $\gamma_0 = 1/5000000$, $b = 31/100$, $A_0 = 180 \ge 1$, $H = 1$, and $q = 3/4$. We have $M\theta = 62/100 \gt 31/100$, $Mq = 3/2 \gt 31/100$, and $b - 7/256 \gt 0$. The tail endpoint inequality (5.20), namely $e^{31 \cdot 256 / 100} \gt 5000000 \cdot 4 \cdot 768^7$, is verified in the recount, while the primary check verifies the conservatively stronger bound with $10^7 \ge 5 \cdot 10^6$ in place of $5 \cdot 10^6$.

- In case (2), take $N_0 = 512$, $\gamma_0 = 10^{-7}$, $b = 4/25$, $A_0 = 500 \ge 1$, $H = 1$, and $q = 69/100$. We have $M\theta \in \lbrace 0.40, 0.48\rbrace \gt 0.16$, $M\tau \in \lbrace 0.68, 0.76\rbrace \gt 0.16$, $h \in \lbrace 0.604, 0.710\rbrace \gt 10^{-7}$, $Mq = 1.38 \gt 0.16$, and $b - 7/512 \gt 0$. Both verifications confirm (5.20), namely $e^{16 \cdot 512 / 100} \gt 10^7 \cdot 4 \cdot 1536^7$.

By Lemma 5.4, it suffices to certify the eight bivariate polynomials $Q_{r_0, l}(x, t)$ against $\Phi_R(x, t)$ on all dyadic squares covering $[-N_0, N_0]^2$ with $X - Y \lt 2 N_0$ (that is, $X - Y \lt 512$ in case (1) and $X - Y \lt 1024$ in case (2)). By a finite exact computation described in Section 8, both methods of Remark 5.5 (the recount sampling at $x, t \in \lbrace -224, -160, \dots, 224\rbrace$ and $\rho \in \lbrace 0, 1, 4, 9\rbrace$, scaling denominators by $2^{14}$ per bisection, and using the strict affine cutoff $\max \lvert \Delta L \rvert \lt 1$) certify all three profiles within depth cap $25$; independently, the covers terminate in $13{,}001$ squares for index $5$ and $31{,}307 + 30{,}285 = 61{,}592$ squares for indices $6$–$7$. Lemma 5.4(4) completes the proof. ∎

### 5.5. Four- and five-column profiles of degrees 7 and 9

Finally we establish the four four- and five-column pricing profiles, comprising the two degree-$7$ profiles (Proposition 5.7, indices $8$ and $9$ of Table 2) and the two lower-tilt degree-$9$ profiles (Proposition 5.8, indices $11$ and $10$ of Table 2). Table 4 collects all exact rational parameters for both propositions.

| Index | $d$ | $m$ | $p_\ast$ | $J_\ast$ | $\theta$ | $h$ | $\tau$ | $b$ | $q$ | $A_0$ | $H$ | $(C, C_{\mathrm{net}})$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | $7$ | $4$ | $0.16$ | $5$ | $0.23$ | $0.54$ | $0.32$ | $0.19$ | $0.56$ | $10000$ | $20$ | $(0.4673, 0.466)$ |
| 9 | $7$ | $5$ | $0.148$ | $5.5$ | $0.22$ | – | – | $0.17$ | $0.48$ | $10000$ | $2$ | $(0.3188, 0.318)$ |
| 11 | $9$ | $4$ | $0.16$ | $6$ | $0.18$ | $0.39$ | $0.27$ | $0.19$ | $0.50$ | $10000$ | $20$ | $(0.347, 0.345)$ |
| 10 | $9$ | $5$ | $0.148$ | $6$ | $0.17$ | – | – | $0.17$ | $0.43$ | $45000$ | $8$ | $(0.214, 0.212)$ |

**Table 4.** Exact rational parameters for the four- and five-column profiles of Propositions 5.7 (degree $7$) and 5.8 (degree $9$). The buffer prefactor is $\gamma_0 = 10^{-9}$; dashes indicate the all-active five-column cases.

**Proposition 5.7.** Let $m \in \lbrace 4, 5\rbrace$ and take the corresponding degree-$7$ row of Table 4 (index $8$ for $m = 4$, or index $9$ for $m = 5$). Let $r \ge 4$ when $m = 4$, or $r = 5$ when $m = 5$, and let $I \subseteq [r]$ be an active color set of size $m$. Assume $p_\ast \le p_i \lt 1$ and $0 \lt J_i \le J_\ast$ for every $i \in I$, and suppose that real prices $(u_a)_{a \in [r]}$ satisfy

$$
\sum_{a \in I} \exp\negthinspace \Bigl(-u_a - J_a \log p_a + \sum_{i \in I \setminus \lbrace a\rbrace } J_i D(p_i, \theta)\Bigr) + \frac{27}{50} \sum_{a \in [r] \setminus I} \exp\negthinspace \Bigl(-u_a + \sum_{i \in I} J_i D(p_i, \tfrac{8}{25})\Bigr) \le C_{\mathrm{net}} \tag{5.31}
$$

(the second sum being empty for $m = 5$, and also when $m = 4$ and $r = 4$). Then (2.11) of Theorem 2.5 holds with active responses $F_a(z) = \exp(z_a + \theta \sum_{i \in I \setminus \lbrace a\rbrace } z_i)$ ($a \in I$), common inactive response $F_a(z) = \frac{27}{50}\exp(\frac{8}{25}\sum_{i \in I} z_i)$ ($a \in [r] \setminus I$ when $m = 4$), common buffer (5.19) with $\gamma_0 = 10^{-9}$ and $A_0 = 10000$, constant $C$, and the corresponding symmetric degree-$7$ witness polynomial $P$ of scale $S = 10^{19}$ certified in Section 8.

*Proof.* We verify admissibility and buffer fees via Lemma 5.1. By (5.3), the negative tilts are strictly admissible ($19/100 \lt 4/21$ for $m = 4$, leaving positive logarithm argument $1/400$; $17/100 \lt 37/213$ for $m = 5$, leaving positive argument $79/3700$). Set $d_s = J_\ast D(p_\ast , s)$, and put $(L, U) = (9.5, 14000)$ for $m = 4$ and $(L, U) = (11, 60000)$ for $m = 5$. Both exact verifications confirm

$$
d_{-b} \le 1, \qquad d_{-b} + (m-1) d_q \le L, \qquad e \lt 3, \qquad e^L \lt U. \tag{5.32}
$$

Specifically, the primary check verifies rational upper bounds on the logarithms in $D(p_\ast , s)$ via Lemma 5.2(1) (using $(-599/100, 18/100)$ and $(138/100, -82/100)$ for $m = 4$, and $(-384/100, 16/100)$ and $(133/100, -65/100)$ for $m = 5$), while the independent recount certifies the conservatively stronger inequalities $J_\ast b \lt 1$ (namely $19/20 \lt 1$ for $m = 4$ and $187/200 \lt 1$ for $m = 5$) and $J_\ast (b + (m-1)\tilde{D}(p_\ast , q)) \lt L$ using (5.5) and (5.8). Since $D(p_i, 0) = 0$, the $2m$ terms of the common buffer (5.19) have total fee strictly below $m(30000 + HU) \cdot 10^{-9}$, which equals

$$
4(30000 + 20 \cdot 14000) \cdot 10^{-9} = 0.00124 \lt 0.0013 = C - C_{\mathrm{net}} \qquad (m = 4), \tag{5.33}
$$

and

$$
5(30000 + 2 \cdot 60000) \cdot 10^{-9} = 0.00075 \lt 0.0008 = C - C_{\mathrm{net}} \qquad (m = 5). \tag{5.34}
$$

By Lemma 5.1(3), (5.31) implies the strict price inequality of (5.2).

We now check the hypotheses of Lemma 5.4 with $d = 7$ and $N_0 = 512$. Each witness weight table has canonical nonincreasing keys of length $m$ with $1 \le \lvert \lambda \rvert \le 7$ and positive integer weights summing to at most $3 \cdot 10^{19}$ (also obeying the harmless extra witness guards $w_\lambda \le 2 \cdot 10^{19}$ and at most $50$ keys). We have $\gamma_0 = 10^{-9} \lt 1$, $A_0 = 10000 \ge 1$, $H \in \lbrace 20, 2\rbrace \ge 1$, and $h = 0.54 \gt 10^{-9}$ ($m = 4$). For $m = 4$ ($M = 3$), $M\theta = 0.69 \gt 0.19$, $M\tau = 0.96 \gt 0.19$, and $Mq = 1.68 \gt 0.19$; for $m = 5$ ($M = 4$), $M\theta = 0.88 \gt 0.17$ and $Mq = 1.92 \gt 0.17$. Moreover $b - 7/512 \ge 0.17 - 7/512 \gt 0$, and both verifiers confirm (5.20): $e^{512 b} \gt 4 \cdot 10^9 ((2m-3) \cdot 512)^7$.

By Lemma 5.4, it remains to certify the $36$ ($m = 4$) and $120$ ($m = 5$) simplex Bernstein coefficient polynomials $Q_\alpha(x, t)$ on all dyadic squares of $[-512, 512]^2$ with $X - Y \lt 1024$. Note that the primary expansion indexes the simplex vertices in reverse order relative to the recount, reversing $\alpha$ and yielding the exact same set of bivariate polynomials. By a finite exact computation described in Section 8, both methods of Remark 5.5 (the recount sampling on the $8$-node grid $\lbrace -448, -320, \dots, 448\rbrace$ in each of $x, t$ and on $\alpha/7$, scaling denominators by $2^{14}$ per bisection, and using the strict affine cutoff $\max \lvert \Delta L \rvert \lt 1$) certify both profiles within depth caps $24$ (primary) and $25$ (recount); independently, the covers terminate in $111{,}510$ squares for $m = 4$ and $161{,}699$ squares for $m = 5$. (We note that index $9$ is certified independently here and is not invoked in the $2{,}576$ leaves of Section 4.) Lemma 5.4(4) completes the proof. ∎

**Proposition 5.8.** Let $m \in \lbrace 4, 5\rbrace$ and take the corresponding degree-$9$ row of Table 4 (index $11$ for $m = 4$, or index $10$ for $m = 5$). Let $r \ge 4$ when $m = 4$, or $r = 5$ when $m = 5$, and let $I \subseteq [r]$ be an active color set of size $m$. Assume $p_\ast \le p_i \lt 1$ and $0 \lt J_i \le 6$ for every $i \in I$, and suppose that real prices $(u_a)_{a \in [r]}$ satisfy

$$
\sum_{a \in I} \exp\negthinspace \Bigl(-u_a - J_a \log p_a + \sum_{i \in I \setminus \lbrace a\rbrace } J_i D(p_i, \theta)\Bigr) + \frac{39}{100} \sum_{a \in [r] \setminus I} \exp\negthinspace \Bigl(-u_a + \sum_{i \in I} J_i D(p_i, \tfrac{27}{100})\Bigr) \le C_{\mathrm{net}} \tag{5.35}
$$

(the second sum being empty for $m = 5$, and also when $m = 4$ and $r = 4$). Then (2.11) of Theorem 2.5 holds with active responses $F_a(z) = \exp(z_a + \theta \sum_{i \in I \setminus \lbrace a\rbrace } z_i)$ ($a \in I$), common inactive response $F_a(z) = \frac{39}{100}\exp(\frac{27}{100}\sum_{i \in I} z_i)$ ($a \in [r] \setminus I$ when $m = 4$), common buffer (5.19) with $\gamma_0 = 10^{-9}$ and $A_0 = 10000$ ($m = 4$) or $A_0 = 45000$ ($m = 5$), constant $C$, and the corresponding symmetric degree-$9$ witness polynomial $P$ of scale $S = 10^{26}$ certified in Section 8.

*Proof.* Negative-tilt admissibility holds strictly by (5.3), identically to Proposition 5.7 ($19/100 \lt 4/21$ for $m = 4$ and $17/100 \lt 37/213$ for $m = 5$). Set $d_s = 6 D(p_\ast , s)$, and put $(L, U) = (9.5, 14000)$ for $m = 4$ and $(L, U) = (10, 23000)$ for $m = 5$. Both exact verifications confirm

$$
d_{-b} \le \frac{6}{5}, \qquad e^{6/5} \lt 4, \qquad d_{-b} + (m-1) d_q \le L, \qquad e^L \lt U, \tag{5.36}
$$

using logarithm upper bounds $(-599/100, 18/100)$ and $(129/100, -69/100)$ ($m = 4$) or $(-384/100, 16/100)$ and $(125/100, -56/100)$ ($m = 5$) in the primary check, and the conservatively stronger bounds $6b \lt 6/5$ (namely $1.14 \lt 1.2$ and $1.02 \lt 1.2$) and $6(b + (m-1)\tilde{D}(p_\ast , q)) \lt L$ via (5.5) and (5.8) in the recount. Consequently, the total buffer fee is strictly below $m(4 A_0 + HU) \cdot 10^{-9}$, which evaluates to

$$
4(40000 + 20 \cdot 14000) \cdot 10^{-9} = 0.00128 \lt 0.002 = C - C_{\mathrm{net}} \qquad (m = 4), \tag{5.37}
$$

and, carrying the revised five-column multiplier $A_0 = 45000$,

$$
5(180000 + 8 \cdot 23000) \cdot 10^{-9} = 0.00182 \lt 0.002 = C - C_{\mathrm{net}} \qquad (m = 5). \tag{5.38}
$$

By Lemma 5.1(3), (5.35) yields the strict price inequality of (5.2).

We next verify the hypotheses of Lemma 5.4 with $d = 9$ and $N_0 = 1024$. Each witness weight table has canonical nonincreasing keys of length $m$ with $1 \le \lvert \lambda \rvert \le 9$ and positive integer weights summing to at most $3 \cdot 10^{26}$ (also obeying the harmless extra witness guards $w_\lambda \le 2 \cdot 10^{26}$ and at most $120$ keys). We have $\gamma_0 = 10^{-9} \lt 1$, $A_0 \in \lbrace 10000, 45000\rbrace \ge 1$, $H \in \lbrace 20, 8\rbrace \ge 1$, and $h = 0.39 \gt 10^{-9}$ ($m = 4$). For $m = 4$ ($M = 3$), $M\theta = 0.54 \gt 0.19$, $M\tau = 0.81 \gt 0.19$, and $Mq = 1.50 \gt 0.19$; for $m = 5$ ($M = 4$), $M\theta = 0.68 \gt 0.17$ and $Mq = 1.72 \gt 0.17$. Since $b - 9/1024 \ge 0.17 - 9/1024 \gt 0$ and both verifiers confirm (5.20), namely $e^{1024 b} \gt 4 \cdot 10^9 ((2m-3) \cdot 1024)^9$, Lemma 5.4(2) covers all $r = \max(\lvert x \rvert, \lvert t \rvert) \ge 1024$.

On the finite square $[-1024, 1024]^2$, Lemma 5.4 reduces the pointwise bound to certifying $55$ ($m = 4$) and $220$ ($m = 5$) degree-$9$ simplex Bernstein coefficient polynomials $Q_\alpha(x, t)$ on all dyadic squares with radius $1024/d_s$ at dyadic scale $d_s = 2^{\mathrm{depth}}$ satisfying $X - Y \lt 2048$. Two implementation refinements at degree $9$ deserve explicit record:

- In the primary expansion of Remark 5.5(1), each permuted exponent tuple $\pi(\lambda)$ is encoded as a $9$-tuple listing $\lambda_{\pi(i)}$ copies of $i$ ($0 \le i \le m-1$) followed by $9 - \lvert \lambda \rvert$ copies of a padding symbol $m$. Distinct canonical keys $\lambda$ have disjoint permutation sets, and the multiplicities of $0, \dots, m-1$ uniquely recover $\pi(\lambda)$; this encoding is therefore injective, so no prefix-group entries collide. Merging identical prefixes across nine passes by distributivity produces the exact cleared expansion with denominator $S m! (m-2)^9 \binom{9}{\alpha}$. For child subdivision on $[-1, 1]^2$, each $(i,j)$-coefficient is scaled by $2^{9-i-j}$ and translated along $\xi$ and then along $\zeta$ by applying the univariate binomial shift $p(z \pm 1) = u \pm v$, where $u_k = \sum_{n \ge k,\thickspace n-k \text{ even}} \binom{n}{k} c_n$ and $v_k = \sum_{n \ge k,\thickspace n-k \text{ odd}} \binom{n}{k} c_n$ (zero-padding shorter rows). All $55 \times 4 = 220$ basis-monomial child shifts are verified directly against $\binom{a}{i}\binom{b}{j} 2^{9-a-b} r_1^{a-i} r_2^{b-j}$ before box certification, guaranteeing exactness on arbitrary inputs by ${\mathbb{Z}}$-linearity.

- Before entering the box subdivision, both verifications also enforce the preliminary signed-vector test $C + P(-1, 1, \dots, 1) \le 4/5$. This inequality is a necessary consequence of (5.21) at $z = (-1, 1, \dots, 1)$ (where $x = -1$ and $t = 1$): the active response is $e^{-1 + M\theta} \le e^{-0.32} \le (1 + 0.32)^{-1} = 25/33$, while the retained buffer is $10^{-9}(A_0 e^b + H e^{b + Mq}) \le 45020 \cdot 10^{-9} e^2 \lt 45020 \cdot 9 \cdot 10^{-9} \lt 0.001$ (using $b + Mq \in \lbrace 1.69, 1.89\rbrace \lt 2$ and $e \lt 3$), and $25/33 + 0.001 \lt 4/5$. Since each digit $\lambda_i$ occupies the first coordinate in $(m-1)!$ of the $m!$ permutations, $P(-1, 1, \dots, 1) = \frac{1}{Sm}\sum_\lambda w_\lambda \sum_{i=1}^m (-1)^{\lambda_i}$ (computed directly by digit averaging in the primary check and by permutation summation in the recount). This test is redundant for proof soundness and passes with wide margin on both witnesses, where $C + P(-1, 1, \dots, 1)$ evaluates to approximately $0.514575$ ($m = 4$) and $0.410037$ ($m = 5$).

In the independent recount of Remark 5.5(2), the polynomial is evaluated on the $10$-node grid $\lbrace -576, -448, \dots, 576\rbrace$ (spacing $128$) in each of $x, t$ and on the degree-$9$ simplex lattice $\alpha/9$, with coordinate denominator $G = 9 \mathop{\mathrm{lcm}}\nolimits (1, \dots, M)$, cardinal weights scaled by $(9!)^2$, Lagrange-to-Bernstein conversion on $[-1024, 1024]$, tensor Bernstein bisection multiplying the denominator by $2^{18}$ per square split, affine comparisons at $(i/9, j/9)$, and the strict affine cutoff $\max \lvert \Delta L \rvert \lt 1$. The degree-$9$ Taylor lower bound of Lemma 5.2(2) is independent of the witness degree and remains valid unconditionally at all negative arguments.

By a finite exact computation described in Section 8, both independent verifiers certify both degree-$9$ profiles within depth caps $24$ (primary) and $25$ (recount); independently, the covers terminate in $203{,}716$ squares for $m = 4$ and $372{,}265$ squares for $m = 5$. Lemma 5.4(4) completes the proof. ∎

Across all seven polynomial certificate sets established in Propositions 5.3, 5.6, 5.7, and 5.8, the independent finite exact verifications of Section 8 certify a combined total of $495$ one-dimensional strips and $923{,}783$ two-dimensional squares (reaching maximum subdivision depth $18$), completing the pointwise justification of every profile in Table 2.

## 6. General fixed-palette bounds

Throughout this section all logarithms are natural. We establish two analytic upper bounds on $R_r(k)$ for fixed palette sizes $r$, together with a balanced single-projection lower bound that complements the obstruction in Section 7. First, for every fixed integer $r \ge 2^{36}$, an explicit product polynomial with geometrically spaced roots combines with Theorem 2.5 to give an eventual exponential saving of order $k/(\log r)^2$ (Theorem 6.2). Second, evaluating the same polynomial at the exact balanced input $x = (1,\dots,1)$ and $p_i = 1/r$ gives an unconditional lower bound of $2^{-36}/(r^2(\log r)^4)$ on the single-projection ordinary-entropy saving, bracketing the supremum against Theorem 7.7 over both certificate classes $\mathcal{C}_{\mathrm{multi}} \subsetneq \mathcal{C}_{B2}$ (Proposition 6.3). Third, for every fixed integer $r \ge 2$, a self-contained elementary argument using a partial change of page weights and a positive-coefficient polynomial test gives an eventual saving of $k/(40000000 r)$ over the multinomial benchmark (Theorem 6.4).

Both general-palette bounds yield savings that decay as $r \to \infty$; neither establishes a uniform constant $c \lt 1$ in $R_r(k) \le (cr)^{rk}$, neither gives an effective starting threshold $k_0(r)$, and neither asserts optimality. In particular, both savings are asymptotically weaker in $r$ than the $ck\log r$ order reported in the December 2026 revision of [26]. We make no claim of priority or external review.

We flag one notational shift between the two constructions. In Subsections 6.1 and 6.2, an $r$-edge-colored complete graph avoids a target vector $b = (b_1,\dots,b_r) \in {\mathbb{Z}}_{\ge 1}^r$ if it contains no monochromatic $K_{b_i}$ in color $i$ for any $i \in [r]$ (so a unit coordinate $b_i = 1$ forces the vertex set to be empty). In Subsection 6.3, following the factorial normalization of [26], avoiding $b = (b_1,\dots,b_r) \in {\mathbb{Z}}_{\ge 0}^r$ means having no monochromatic $K_{b_i + 1}$ in color $i$ for any $i \in [r]$ (so a zero coordinate $b_i = 0$ forces the vertex set to be empty).

### 6.1. A product polynomial for large palettes

Fix an integer $r \ge 2^{36}$ and write $L = \log r$. Throughout Subsections 6.1 and 6.2, we define the parameters

$$
B = 2^{14} r L^3, \qquad a = \frac{L}{64 B} = \frac{2^{-20}}{r L^2}, \qquad \gamma = \frac{L}{4096 B} = \frac{2^{-26}}{r L^2}, \qquad J_{\max} = \frac{B}{a} = 2^{34} r^2 L^5. \tag{6.1}
$$

We begin by recording elementary numerical ranges that hold for all $r \ge 2^{36}$. From the exponential series $e = 1 + 1 + \sum_{j=2}^{\infty} 1/j!$, we have $e \gt 2$ immediately, and bounding $1/j! \le 2^{1-j}$ for $j \ge 2$ (strictly for $j \ge 3$) gives $e \lt 2 + \sum_{j=2}^{\infty} 2^{1-j} = 3$. Since $e \lt 3 \lt 4 = 2^2$, taking logarithms gives $\log 2 \gt 1/2$. On the other hand, $e^{3/4} \gt 1 + 3/4 + (3/4)^2/2 = 65/32 \gt 2$, so $\log 2 \lt 3/4 \lt 1$. At the threshold $r_0 = 2^{36}$, the logarithm $L_0 = 36\log 2$ therefore satisfies $18 \lt L_0 \lt 27$, and hence $L \ge L_0 \gt 18$ for every $r \ge 2^{36}$.

For any positive reals $c, u \gt 0$, the function $x \mapsto e^{cx}/x^u$ has logarithmic derivative $c - u/x \gt 0$ on $(u/c, \infty)$ and is therefore strictly increasing there. Applying this with $(c, u) = (3, 5)$ (where $u/c = 5/3 \lt 18 \lt L_0$) gives $r^3 / L^5 \ge e^{3 L_0}/L_0^5 \gt 2^{108}/27^5$; applying it with $(c, u) = (2, 2)$ (where $u/c = 1 \lt 18 \lt L_0$) gives $r^2 / L^2 \ge e^{2 L_0}/L_0^2 \gt 2^{72}/27^2$. Because $2^{34} \cdot 27^5 = 2^{34} \cdot 14348907 \lt 2^{108}$ and $2^{28} \cdot 27^2 = 2^{28} \cdot 729 \lt 2^{72}$, we obtain the two uniform bounds

$$
\frac{2^{34} L^5}{r^3} \lt 1, \qquad 2^{28} L^2 \le r^2 \qquad (r \ge 2^{36}). \tag{6.2}
$$

In particular, $L \lt r$ and $\gamma/(4r) = 2^{-28}/(r^2 L^2) \ge r^{-4}$. These finite rational comparisons, together with the remaining prefactor inequalities in this subsection and Subsection 6.2 (encoded by the exponent parameters $36$, $14$, and $26$, after conservatively dropping factors $r \ge 1$ and $L \gt 18$ where applicable), are also verified by a finite exact computation described in Section 8.

**Lemma 6.1.** Fix an integer $r \ge 2^{36}$ and define $L = \log r$, $B = 2^{14} r L^3$, and $J_{\max} = 2^{34} r^2 L^5$. Let $I \subseteq [r]$ be a nonempty subset of size $m = \lvert I \rvert$, let $p_i \in [r^{-4}, 1)$ and $J_i \in (0, J_{\max}]$ for each $i \in I$, and define the pivot prices

$$
u_i = B + J_i \log(1/p_i) \quad (i \in I), \qquad u_i = B \quad (i \notin I). \tag{6.3}
$$

Then there exist a constant $C \ge 1/2$, a polynomial $P$ in the active coordinates $(X_i)_{i \in I}$ with zero constant term and nonnegative monomial coefficients, and finite nonnegative exponential sums $F_a$ ($a \in [r]$) and $B_0$ satisfying all hypotheses of the simultaneous price condition (2.11) in Theorem 2.5. Specifically, each $F_i$ ($i \in I$) has a single term with tilt $e_i$, each $F_i$ ($i \notin I$) has a single constant term with tilt $0$, and $B_0$ is a sum of $2^m$ exponentials with tilts in $\lbrace -r^{-5}, r^{-5}\rbrace ^I$, each lying strictly in the interior of the admissible box $\prod_{j \in I} [-p_j/(1 - p_j), 1]$.

*Proof.* Set $V = B/2 = 2^{13} r L^3$, $H = \lceil 12 L \rceil$, $d = \lceil L \rceil$, $T = 2^H V$, and $t = r^{-5}$. For a real variable $x$ and a vector $X = (X_i)_{i \in I} \in {\mathbb{R}}^I$, we define the univariate product polynomial $f$ and the multivariate polynomial $Q$ by

$$
f(x) = \prod_{h=0}^{H} \left(1 + \frac{x}{2^h V}\right)^{2d}, \qquad Q(X) = \prod_{i \in I} f(X_i) - \frac{1}{2r} \sum_{i \in I} f(-X_i) \prod_{j \in I \setminus \lbrace i\rbrace } f(X_j), \tag{6.4}
$$

where the empty product equals $1$ when $m = 1$.

Write $f(x) = \sum_{s=0}^{D} c_s x^s$ with $D = 2d(H+1)$. Because $2^h V \gt 0$ and $2d$ is a positive even integer, we have $c_0 = 1$ and $c_s \gt 0$ for all $0 \le s \le D$. For each multi-index $\alpha = (\alpha_k)_{k \in I} \in \lbrace 0, \dots, D\rbrace ^I$, replacing $X_i$ by $-X_i$ multiplies the coefficient $\prod_{k \in I} c_{\alpha_k}$ of $X^\alpha = \prod_{k \in I} X_k^{\alpha_k}$ in $\prod_{k \in I} f(X_k)$ by $(-1)^{\alpha_i}$. The coefficient of $X^\alpha$ in $Q(X)$ therefore satisfies

$$
\left(1 - \frac{1}{2r} \sum_{i \in I} (-1)^{\alpha_i}\right) \prod_{k \in I} c_{\alpha_k} \ge \left(1 - \frac{m}{2r}\right) \prod_{k \in I} c_{\alpha_k} \ge 0, \tag{6.5}
$$

because $\lvert \sum_{i \in I}(-1)^{\alpha_i} \rvert \le m \le r$. Taking $\alpha = 0$ gives the constant term $C = Q(0) = 1 - m/(2r) \ge 1/2$. Setting $P(X) = Q(X) - C$ sets the constant term to zero while preserving nonnegativity of every monomial coefficient.

Since $2d$ is even, $f(x) \ge 0$ for every $x \in {\mathbb{R}}$, with zeros only at the roots $x = -2^h V$ ($0 \le h \le H$). Suppose now that $-T \le X_{i_0} \le -V$ for some $i_0 \in I$, so that $1 \le \lvert X_{i_0} \rvert/V \le 2^H$. Choose $h \in \lbrace 0, \dots, H\rbrace$ so that $w := \lvert X_{i_0} \rvert/(2^h V) \in [1, 2]$: explicitly, choose $h = 0$ at the right boundary $X_{i_0} = -V$ (where $w = 1$ and $f(-V) = 0$), choose $h = H$ at the left boundary $X_{i_0} = -T = -2^H V$ (where $w = 1$ and $f(-T) = 0$), and choose $h = \lfloor \log_2(\lvert X_{i_0} \rvert/V) \rfloor \in \lbrace 0, \dots, H-1\rbrace$ when $1 \lt \lvert X_{i_0} \rvert/V \lt 2^H$. For $w \in [1, 2]$ we have $\lvert 1 - w \rvert = w - 1$ and hence $1 + w - 3\lvert 1 - w \rvert = 4 - 2w \ge 0$, which yields $(1 + w)^{2d} \ge 3^{2d} (1 - w)^{2d}$. For every other index $h' \in \lbrace 0, \dots, H\rbrace \setminus \lbrace h\rbrace$, putting $w' = \lvert X_{i_0} \rvert/(2^{h'} V) \gt 0$ gives $\lvert 1 - w' \rvert \lt 1 + w'$ and thus $(1 + w')^{2d} \ge (1 - w')^{2d} \ge 0$. Multiplying these $H + 1$ nonnegative inequalities directly (without dividing at any root) yields $f(-X_{i_0}) \ge 3^{2d} f(X_{i_0})$. Because $3 \gt e$, $d \ge L$, and $r \ge 2$, we have $3^{2d} \gt e^{2L} = r^2 \ge 2r$, whence $f(-X_{i_0}) \ge 2r f(X_{i_0})$. Dropping all terms $i \ne i_0$ from the subtracted sum in (6.4) using $f \ge 0$, we obtain

$$
Q(X) \le \left(f(X_{i_0}) - \frac{1}{2r} f(-X_{i_0})\right) \prod_{j \in I \setminus \lbrace i_0\rbrace } f(X_j) \le 0. \tag{6.6}
$$

We next bound $Q(X)$ inside and outside the cube $[-T, T]^I$. Since $L \gt 18 \gt 1$, we have $d = \lceil L \rceil \lt L + 1 \lt 2L$ and $H + 1 = \lceil 12 L \rceil + 1 \lt 12 L + 2 \le 14 L$, so the degree of $f$ satisfies $2d(H + 1) \lt 56 L^2$. For $\lvert x \rvert \le T = 2^H V$ and $0 \le h \le H$, we have $\lvert 1 + x/(2^h V) \rvert \le 1 + 2^{H - h} \le 1 + 2^H \lt 2^{H + 1}$. Using $2 \lt e$, $H + 1 \le 14 L$, and $56 \cdot 14 = 784 \lt 1024$, we deduce the cube bound

$$
f(x) \le \bigl(2^{H+1}\bigr)^{2d(H+1)} \lt 2^{784 L^3} \lt e^{1024 L^3} \qquad (\lvert x \rvert \le T). \tag{6.7}
$$

For any real $x$, the triangle inequality gives $\lvert 1 + x/(2^h V) \rvert \le 1 + \lvert x \rvert/(2^h V)$ and hence $f(x) \le f(\lvert x \rvert)$. For $y \ge T \gt 0$, differentiating $\log f(y)$ yields

$$
\frac{d}{dy}\log f(y) = \sum_{h=0}^{H} \frac{2d}{2^h V + y} \lt \frac{2d(H + 1)}{T} \lt \frac{56 L^2}{T}. \tag{6.8}
$$

Because $H \ge 12 L$ and $\log 2 \gt 1/2$, we have $2^H = e^{H\log 2} \gt e^{6L} = r^6$, and hence $t T = r^{-5} 2^H V \gt r V = 2^{13} r^2 L^3$. Since $2^{13} r^2 L^3 \gt 2^{13} \cdot 18 L^2 \gt 112 L^2$, we obtain $56 L^2 / T \le t/2$. Integrating (6.8) from $T$ to $\lvert x \rvert$ and combining with (6.7) gives $\log f(\lvert x \rvert) \lt 1024 L^3 + \frac{t}{2}\lvert x \rvert$ for all $x \in {\mathbb{R}}$. Multiplying over $i \in I$ and using $f \ge 0$ and $m \le r$, we arrive at the global upper bound

$$
Q(X) \le \prod_{i \in I} f(X_i) \le \exp\left(1024 r L^3 + \frac{t}{2} \sum_{i \in I} \lvert X_i \rvert\right) \qquad (X \in {\mathbb{R}}^I). \tag{6.9}
$$

We now define the buffer $B_0$ and the responses $F_a$ ($a \in [r]$) by

$$
\begin{aligned} B_0(X) &= \frac{1}{16} \prod_{j \in I} \frac{e^{t X_j} + e^{-t X_j}}{2} = \sum_{s \in \lbrace -t, t\rbrace ^I} \frac{1}{16 \cdot 2^m} e^{s \cdot X}, \\ F_a(X) &= \begin{cases} \exp(V + 1024 r L^3 + X_a), & a \in I, \\ \exp(1024 r L^3), & a \notin I. \end{cases} \end{aligned} \tag{6.10}
$$

We verify $F_a(X) + B_0(X) \ge C + P(X) = Q(X)$ for every $a \in [r]$ and every $X \in {\mathbb{R}}^I$ by splitting ${\mathbb{R}}^I$ into three exhaustive regions. First suppose $\max_{j \in I} \lvert X_j \rvert \gt T$. Because $(e^{t X_j} + e^{-t X_j})/2 \gt \frac{1}{2} e^{t\lvert X_j \rvert}$, we have $B_0(X) \gt (16 \cdot 2^m)^{-1} \exp(t \sum_{j \in I} \lvert X_j \rvert)$. Comparing with (6.9) gives

$$
\log\frac{B_0(X)}{Q(X)} \gt \frac{t}{2}\sum_{j \in I} \lvert X_j \rvert - 1024 r L^3 - \log 16 - m\log 2 \gt \frac{t T}{2} - (1024 + 4 + 1) r L^3, \tag{6.11}
$$

where we used $\log 16 + m\log 2 \lt (4 + r)\log 2 \lt 5 r L^3$ (as $\log 2 \lt 1$, $r \ge 1$, and $L \gt 1$). Since $tT/2 \gt rV/2 = 4096 r^2 L^3 \gt 1029 r L^3$, it follows that $B_0(X) \gt Q(X)$ and hence $F_a(X) + B_0(X) \gt Q(X)$. Second suppose $X \in [-T, T]^I$ and $X_{i_0} \le -V$ for some $i_0 \in I$, which covers both the negative cube boundary $X_{i_0} = -T$ and the inner boundary $X_{i_0} = -V$; then (6.6) gives $Q(X) \le 0 \lt F_a(X) + B_0(X)$. Third suppose $X \in (-V, T]^I$, which covers the positive cube boundary $X_j = T$; then (6.7) gives $Q(X) \le \prod_{i \in I} f(X_i) \le e^{1024 r L^3}$. For $a \in I$ we have $V + X_a \gt 0$ and thus $F_a(X) \gt e^{1024 r L^3}$, while for $a \notin I$ we have $F_a(X) = e^{1024 r L^3}$; since $B_0(X) \gt 0$, we again obtain $F_a(X) + B_0(X) \gt Q(X)$.

Finally we verify tilt admissibility and the strict fee inequality in (2.11). For $a \in I$, the response $F_a$ uses the single tilt $e_a$, which satisfies $(e_a)_a = 1$ and $(e_a)_j = 0 \in [-p_j/(1 - p_j), 1]$ for $j \ne a$; for $a \notin I$, $F_a$ uses the single tilt $0$. For every buffer tilt $s \in \lbrace -t, t\rbrace ^I$ and every $j \in I$, the bounds $p_j \in [r^{-4}, 1)$ and $t = r^{-5}$ imply

$$
-\frac{p_j}{1 - p_j} \lt -p_j \le -r^{-4} \lt -t \lt t \lt 1, \tag{6.12}
$$

so every buffer tilt lies strictly inside $[-p_j/(1 - p_j), 1]$, and the tilted probability $q = p_j + (1 - p_j) s_j$ lies strictly in $(0, 1)$. By Lemma 2.1 (equivalently, applying $\log z \le z - 1$ to both terms of $D(p, s) = q\log(q/p) + (1 - q)\log((1 - q)/(1 - p))$), we have $D(p_j, s_j) \le s_j^2 (1 - p_j)/p_j \lt t^2 / p_j$. Combining this with $p_j \ge r^{-4}$, $J_j \le J_{\max}$, and (6.2), every buffer tilt $s \in \lbrace -t, t\rbrace ^I$ has divergence charge

$$
K(s) = \sum_{j \in I} J_j D(p_j, s_j) \le r J_{\max} r^4 t^2 = \frac{2^{34} L^5}{r^3} \lt 1. \tag{6.13}
$$

Since $e^{K(s)} \lt e \lt 3$ for each of the $2^m$ tilts, the total buffer fee is strictly less than $3/16$. For each active color $a \in I$, we have $K(e_a) = J_a D(p_a, 1) = J_a \log(1/p_a)$ and $u_a = B + J_a \log(1/p_a)$, so $K(e_a) - u_a = -B$ and the response fee is $\exp(V + 1024 r L^3 - B)$. For each inactive color $a \notin I$, $K(0) = 0$ and $u_a = B$, so the response fee is $\exp(1024 r L^3 - B) \lt \exp(V + 1024 r L^3 - B)$. Because $V + 1024 r L^3 = 9216 r L^3 \le 12288 r L^3 = 3 B / 4$, each response fee is at most $e^{-B/4}$. Since $B/4 = 2^{12} r L^3 \ge 2^{12} \cdot 18^2 L \gt 2 L$, we have $e^{-B/4} \le e^{-2L} = r^{-2}$, so the sum of all $r$ response fees is at most $r \cdot r^{-2} = 1/r$. Therefore the total fee is strictly bounded by

$$
\frac{3}{16} + \frac{1}{r} \le \frac{3}{16} + 2^{-36} \lt \frac{1}{2} \le C, \tag{6.14}
$$

which establishes (2.11) and proves the lemma. ∎

We now combine Lemma 6.1 with a minimal-counterexample reduction and Theorem 2.5 to prove the large-palette Ramsey bound.

**Theorem 6.2.** Fix an integer $r \ge 2^{36}$ and let $L = \log r$. Then

$$
\limsup_{k \to \infty} \frac{\log R_r(k)}{k} \le r L - \frac{2^{-27}}{L^2}. \tag{6.15}
$$

In particular, for all sufficiently large integers $k$ depending on $r$ (with no effective threshold),

$$
R_r(k) \le \exp\left[\left(r L - \frac{2^{-28}}{L^2}\right) k\right]. \tag{6.16}
$$

Moreover, setting $m = 2^{30} r^3$, $L_r = \sum_{j = m}^{r m - 1} 1/j \in {\mathbb{Q}}$, and $\gamma_r = r L_r - 2^{-28}/L_r^2 \in {\mathbb{Q}}$, we have

$$
r L - \frac{2^{-28}}{L^2} \lt \gamma_r \lt r L - \frac{2^{-29}}{L^2}, \tag{6.17}
$$

and consequently $R_r(k) \le e^{\gamma_r k}$ for all sufficiently large $k$ depending on $r$.

*Proof.* Keep the parameters $B, a, \gamma, J_{\max}$ from (6.1), and observe that $a = 64\gamma$, $0 \lt \gamma \lt 1/2$, and $7\gamma \lt 1$. For any target vector $b = (b_1, \dots, b_r) \in {\mathbb{Z}}_{\ge 1}^r$, we set

$$
n = \sum_{i=1}^{r} b_i, \qquad w_i = \frac{b_i}{n}, \qquad \ell_i = \log(1/w_i), \qquad E(b) = \sum_{i=1}^{r} b_i \ell_i. \tag{6.18}
$$

We first note the baseline bound $\log N \le E(b)$ for every nonempty $b$-avoiding graph on $N$ vertices. Indeed, for any fixed positive weights $(w_i)_{i=1}^r$ summing to $1$, induction on $\sum_{i=1}^r c_i$ shows that every $c$-avoiding graph on $N$ vertices ($c \in {\mathbb{Z}}_{\ge 1}^r$) obeys $N + 1 \le \prod_{i=1}^r w_i^{-c_i}$: if some $c_i = 1$ then $N = 0$ and $1 \lt \prod_i w_i^{-c_i}$, while if all $c_i \ge 2$ and $N \ge 1$, the color-$i$ neighborhoods of a chosen vertex avoid $c - e_i \in {\mathbb{Z}}_{\ge 1}^r$ and give $N - 1 + r \le \prod_i w_i^{-c_i}$ upon summing the induction hypothesis over $i \in [r]$, which implies $N + 1 \le \prod_i w_i^{-c_i}$ since $r \ge 2$. Setting $c = b$ and $w_i = b_i / n$ yields $N \lt N + 1 \le e^{E(b)}$ and hence $\log N \le E(b)$.

Fix a large integer $k$ (whose threshold depending solely on $r$ will be chosen below). We claim that every nonempty avoiding graph on $N$ vertices with target vector $b \in \lbrace 1, \dots, k\rbrace ^r$ obeys

$$
\log N \le E(b) - \gamma\left(n - \frac{r k}{2}\right). \tag{6.19}
$$

Suppose for contradiction that some nonempty avoiding graph with $b \in \lbrace 1, \dots, k\rbrace ^r$ violates (6.19), and choose such a graph and target vector $b$ minimizing $n = \sum_{i=1}^r b_i$. Because $\log N \le E(b)$, the violation forces $\gamma(n - rk/2) \gt 0$, hence $n \gt rk/2$. Because $N \ge 1$, no coordinate $b_i$ equals $1$, so $b_i \ge 2$ for every $i \in [r]$ (and $k \ge 2$). Consequently $w_i = b_i / n \le k/n \lt 2/r$ for all $i \in [r]$, so $\ell_i \gt L - \log 2$ and $E(b) \gt n(L - \log 2)$. Since $\gamma(n - rk/2) \lt \gamma n$, the violation of (6.19) yields

$$
\log N \gt n(L - \log 2 - \gamma) \gt \frac{n L}{2}, \tag{6.20}
$$

where we used $L/2 \gt 9 \gt 1 + \gamma \gt \log 2 + \gamma$. Since $n \gt rk/2$, it follows that $\log N \gt r k L / 4$, so $1/N \lt e^{-r k L / 4} \le \gamma$ whenever $k \ge \frac{4}{r L}\log(1/\gamma)$, uniformly over all violating vectors $b$ at fixed $r$.

We next establish the quadratic entropy decrement for common neighborhoods. Let $Q$ be a color-$i$ clique of size $h \ge 0$ whose common color-$i$ neighborhood $Y$ is nonempty. If $h \gt 0$, then extending $Q$ by any $y \in Y$ produces a color-$i$ clique of order $h + 1$, so avoiding $K_{b_i}$ forces $h + 1 \le b_i - 1$, that is, $h \le b_i - 2 \lt b_i$. (In particular, if $b_i = 2$, no clique of size $h \ge 1$ has a nonempty common color-$i$ neighborhood.) Hence $b_i - h \ge 2 \ge 1$, so $b - h e_i$ belongs to $\lbrace 1, \dots, k\rbrace ^r$ with smaller sum $n - h \lt n$, and $Y$ is a nonempty graph avoiding $b - h e_i$. By minimality of $n$, $Y$ satisfies (6.19); subtracting the violation of (6.19) for $N$ yields $\log\lvert Y \rvert \lt \log N - (E(b) - E(b - h e_i)) + \gamma h$. On $[0, h]$ we have $b_i - s \ge b_i - h \ge 2 \gt 0$, so differentiating $s \mapsto E(b - s e_i) = (n - s)\log(n - s) - (b_i - s)\log(b_i - s) - \sum_{j \ne i} b_j \log b_j$ gives

$$
E(b) - E(b - h e_i) = \int_0^h \log\frac{n - s}{b_i - s}\thinspace ds. \tag{6.21}
$$

The integrand $\phi(s) = \log((n - s)/(b_i - s))$ satisfies $\phi(0) = \ell_i$ and

$$
\phi'(s) = \frac{n - b_i}{(n - s)(b_i - s)} \ge \frac{n - b_i}{n b_i} = \frac{1 - w_i}{b_i} \ge \frac{1}{2 b_i}, \tag{6.22}
$$

because $w_i \lt 2/r \le 2/2^{36} \lt 1/2$. Integrating twice yields $E(b) - E(b - h e_i) \ge h \ell_i + h^2/(4 b_i)$, and therefore

$$
\log\lvert Y \rvert \le \log N - h(\ell_i - \gamma) - \frac{h^2}{4 b_i}. \tag{6.23}
$$

When $h = 0$, the inequality (6.23) holds directly from $\lvert Y \rvert \le N$.

Fix any vertex $v$ of the avoiding graph and write $d_i = \lvert N_i(v) \rvert/N$ for its normalized color-$i$ degree. Because $v$ has $N - 1$ incident edges, $\sum_{i=1}^r d_i = 1 - 1/N$. For each color $i$, either $N_i(v) = \emptyset$ (so $d_i = 0 \le e^\gamma w_i$) or (6.23) with $h = 1$ gives $d_i \le e^\gamma w_i$. Using $(w_i - d_i)_+ = (w_i - d_i) + (d_i - w_i)_+$ and summing over $i \in [r]$, we obtain

$$
\sum_{i=1}^{r} (w_i - d_i)_+ \le \frac{1}{N} + (e^\gamma - 1)\sum_{i=1}^{r} w_i = \frac{1}{N} + e^\gamma - 1 \le 3\gamma, \tag{6.24}
$$

where we used $1/N \le \gamma$ and $e^\gamma \le 1/(1 - \gamma) \le 1 + 2\gamma$ (valid because $0 \lt \gamma \lt 1/2$ and $e^{-\gamma} \ge 1 - \gamma$).

At each vertex $v$, declare color $i$ active if $w_i \ge \gamma/r$ and $d_i \ge w_i/2$, and denote the set of active colors by $I$. Colors failing $w_i \ge \gamma/r$ have total $w$-weight less than $r(\gamma/r) = \gamma$. Colors failing $d_i \ge w_i/2$ obey $w_i \lt 2(w_i - d_i)_+$ and therefore contribute at most $2(3\gamma) = 6\gamma$ by (6.24). Hence $\sum_{i \notin I} w_i \le 7\gamma \lt 1$, which implies that $I$ is nonempty.

Put $g = \gamma/(64 r) = 2^{-32}/(r^2 L^2)$. At vertex $v$, for each $i \in I$ we define the quantized threshold $p_i$ and logarithmic deficit $z_i$ by

$$
p_i = g\bigl(\lfloor d_i/g \rfloor - 1\bigr), \qquad z_i = \bigl(\log(w_i/p_i)\bigr)_+. \tag{6.25}
$$

By the floor bounds, $g \le d_i - p_i \lt 2g$. Because $i \in I$ implies $w_i \ge \gamma/r = 64 g$ and $d_i \ge w_i/2$, we have

$$
p_i \gt d_i - 2g \ge \left(\frac{1}{2} - \frac{2}{64}\right) w_i = \frac{15}{32} w_i \gt \frac{w_i}{4} \ge \frac{\gamma}{4r} \ge r^{-4}, \tag{6.26}
$$

together with $p_i \lt d_i \le 1 - 1/N \lt 1$. Whenever $w_i \gt p_i$, the inequality $\log u \le u - 1$ gives $w_i z_i = w_i \log(w_i/p_i) \le (w_i/p_i)(w_i - p_i) \le 4(w_i - p_i)_+$, and the same inequality holds when $w_i \le p_i$ since $z_i = 0$. Using $(w_i - p_i)_+ \le (w_i - d_i)_+ + 2g$ and summing over $i \in I$ via (6.24), we find

$$
\sum_{i \in I} w_i z_i \le 4(3\gamma + 2 r g) = 4\left(3 + \frac{2}{64}\right)\gamma = \frac{97}{8}\gamma \lt 16\gamma. \tag{6.27}
$$

For each $i \in I$, let $\zeta_i = \min\lbrace 2^j a : j \in {\mathbb{Z}}_{\ge 0},\thinspace 2^j a \ge z_i\rbrace$ and put $J_i = B/\zeta_i$. Then $0 \lt J_i \le B/a = J_{\max}$, and $\gamma \lt a \le \zeta_i \le a + 2 z_i$ (if $j = 0$ then $\zeta_i = a$; if $j \ge 1$ then $2^{j-1} a \lt z_i$, so $\zeta_i \lt 2 z_i$). Combining this with (6.27) gives

$$
\sum_{i \in I} w_i \zeta_i \le a \sum_{i \in I} w_i + 2 \sum_{i \in I} w_i z_i \le a + 32\gamma. \tag{6.28}
$$

We verify that the number of possible triples $\tau = (I, (p_i)_{i \in I}, (J_i)_{i \in I})$ is bounded solely in terms of $r$, independently of $k$ and $b$. There are at most $2^r - 1$ nonempty subsets $I \subseteq [r]$, and each $p_i \in g{\mathbb{Z}} \cap (0, 1)$ takes at most $\lfloor 1/g \rfloor$ values. Because $p_i \gt w_i/4$, we have $0 \le z_i \le \log 4$, so the dyadic exponent $j$ in $\zeta_i = 2^j a$ satisfies either $j = 0$ or $2^{j-1} a \lt \log 4$; thus each $\zeta_i$ (and hence $J_i$) takes at most $2 + \lfloor \log_2((\log 4)/a) \rfloor$ values. The total number of triples is therefore at most

$$
M(r) = 2^r \lfloor 1/g \rfloor^r \Bigl(2 + \lfloor \log_2((\log 4)/a) \rfloor\Bigr)^r, \tag{6.29}
$$

which depends only on $r$. By the pigeonhole principle, some triple $\tau = (I, (p_i)_{i \in I}, (J_i)_{i \in I})$ is attained on a vertex subset $X_0$ of size at least $N/M(r)$. Every $v \in X_0$ has color-$i$ degree at least $(p_i + g) N = (p_i + 2(g/2)) N$ for every $i \in I$.

Fix this triple $\tau$ and define the prices $u_a$ ($a \in [r]$) by (6.3). By Lemma 6.1, the simultaneous price condition (2.11) holds strictly for $\tau$. Apply Theorem 2.5 with initial row set $X_0$, density fraction $f = 1/M(r)$, initial pages equal to the full vertex set of size $N$, and degree margin $g/2$. Because $\tau$ ranges over a finite collection of size at most $M(r)$ determined solely by $r$, taking the maximum of the additive error in (2.12) over all triples in this collection gives a single constant $C_r$ depending only on $r$, uniform in $k$, $b$, and the avoiding graph.

Consider any walk of Theorem 2.5 leaving $X$ and every active page $Y_i$ ($i \in I$) nonempty, including the empty walk (where every $h_a = 0$ and $Y_i$ is the full vertex set). For each color $a \in [r]$, the $h_a$ pivots of color $a$ form a color-$a$ clique joined in color $a$ to every vertex of $X$, and for $i \in I$ the active page $Y_i$ lies inside the color-$i$ common neighborhood of the $h_i$ color-$i$ pivots. Because $X$ and $Y_i$ are nonempty, avoiding $K_{b_a}$ implies $h_a \le b_a - 2 \lt b_a$ for every $a \in [r]$. In particular, (6.23) applies to $Y_i$ for every active color $i \in I$ (covering both $h_i = 0$ and $1 \le h_i \le b_i - 2$). Substituting $u_i = B + J_i \log(1/p_i)$ and using $\log(1/p_i) - \ell_i = \log(w_i/p_i) \le z_i \le \zeta_i$, $\gamma \le \zeta_i$, and $J_i \zeta_i = B$, we bound each active color by completing the square:

$$
\begin{aligned} u_i h_i + J_i \log\lvert Y_i \rvert &\le J_i \log N + \bigl[B + J_i\bigl(\log(w_i/p_i) + \gamma\bigr)\bigr] h_i - \frac{J_i h_i^2}{4 b_i} \\ &\le J_i \log N + 3 B h_i - \frac{J_i h_i^2}{4 b_i} \\ &= J_i \log N + \frac{9 B^2 b_i}{J_i} - \frac{J_i}{4 b_i}\left(h_i - \frac{6 B b_i}{J_i}\right)^2 \le J_i \log N + 9 B \zeta_i b_i. \end{aligned} \tag{6.30}
$$

Notice that (6.30) holds for all $h_i \ge 0$, including $h_i = 0$. For each inactive color $a \notin I$, we have $u_a h_a = B h_a \le B b_a$. Summing over all $a \in [r]$, writing $b_a = n w_a$, and applying (6.28) together with $\sum_{a \notin I} w_a \le 7\gamma$ yields the uniform walk bound

$$
\sum_{i \in I} J_i \log\lvert Y_i \rvert + \sum_{a=1}^{r} u_a h_a \le \left(\sum_{i \in I} J_i\right)\log N + n B(9 a + 295\gamma) \le \left(\sum_{i \in I} J_i\right)\log N + \frac{n L}{4}, \tag{6.31}
$$

where we used $9 \cdot 32 + 7 = 295$ and $B(9 a + 295\gamma) = (9 \cdot 64 + 295) L / 4096 = (871/4096) L \lt L/4$. Applying (2.12) of Theorem 2.5 therefore gives

$$
\left(1 + \sum_{i \in I} J_i\right)\log N \le \left(\sum_{i \in I} J_i\right)\log N + \frac{n L}{4} + C_r, \tag{6.32}
$$

and hence $\log N \le n L / 4 + C_r$. Comparing this with (6.20) gives $r k L / 8 \lt n L / 4 \lt C_r$, a contradiction once $k \ge 8 C_r / (r L)$. Thus (6.19) holds for all $b \in \lbrace 1, \dots, k\rbrace ^r$ whenever $k \ge K_0(r) := \max\bigl(2, \frac{4}{r L}\log(1/\gamma), \frac{8 C_r}{r L}\bigr)$.

To deduce (6.15) and (6.16), let $k \ge K_0(r)$ and take an extremal $K_k$-free $r$-edge-coloring on $N = R_r(k) - 1 \ge 1$ vertices at the diagonal vector $b = (k, \dots, k)$, where $n = rk$ and $E(b) = r k L$. Since $\gamma r / 2 = 2^{-27}/L^2$, applying (6.19) yields

$$
\log R_r(k) = \log(N + 1) \le \log N + \log 2 \le \left(r L - \frac{2^{-27}}{L^2}\right) k + \log 2. \tag{6.33}
$$

Dividing by $k$ and taking the limit superior gives (6.15). For $k \ge \max(K_0(r), 2^{28} L^2 \log 2)$, we have $\log 2 \le 2^{-28} k / L^2$, which proves (6.16).

Finally, let $m = 2^{30} r^3$ and $L_r = \sum_{j = m}^{r m - 1} 1/j \in {\mathbb{Q}}$. Comparing the strictly decreasing function $1/x$ with its integral on each unit interval $[j, j + 1]$ yields

$$
0 \lt L_r - L = \sum_{j = m}^{r m - 1}\left(\frac{1}{j} - \int_j^{j+1} \frac{dx}{x}\right) \lt \sum_{j = m}^{r m - 1}\left(\frac{1}{j} - \frac{1}{j+1}\right) = \frac{1}{m} - \frac{1}{r m} \lt \frac{1}{m}. \tag{6.34}
$$

Set $\gamma_r = r L_r - 2^{-28}/L_r^2 \in {\mathbb{Q}}$. Because $L_r \gt L \gt 0$, both terms of $\gamma_r$ strictly exceed the corresponding terms of $r L - 2^{-28}/L^2$, namely $r L_r \gt r L$ and $-2^{-28}/L_r^2 \gt -2^{-28}/L^2$. This proves the left-hand inequality of (6.17), so (6.16) implies $R_r(k) \le e^{\gamma_r k}$ for all sufficiently large $k$. For the right-hand inequality of (6.17), using $L \gt 18$ and $r \ge 2^{36}$ gives

$$
\frac{L_r}{L} \lt 1 + \frac{1}{m L} \lt 1 + \frac{1}{2^{30} \cdot 2^{108} \cdot 18} \lt \frac{9}{8}, \tag{6.35}
$$

whence $L_r^{-2} \gt (8/9)^2 L^{-2} = (64/81) L^{-2} \gt (3/4) L^{-2}$. Using also $r/m = 2^{-30}/r^2 \lt 2^{-30}/L^2$ (since $L \lt r$ by (6.2)), we conclude that

$$
\gamma_r \lt r L + \frac{r}{m} - \frac{3}{4} \cdot \frac{2^{-28}}{L^2} \lt r L - \left(\frac{3}{4} \cdot 2^{-28} - 2^{-30}\right)\frac{1}{L^2} = r L - \frac{2^{-29}}{L^2}. \tag{6.36}
$$

All finite rational comparisons used in (6.35)–(6.36) are checked in Section 8. This completes the proof. ∎

### 6.2. Lower bound at the balanced ordinary-entropy projection

We now compare the certificate of Lemma 6.1 with the single-projection ceiling proved in Theorem 7.7 of Section 7. Fix an integer $r \ge 2^{36}$ and let $x = (1, \dots, 1) \in [0, 1]^r$, $p_i = 1/r$ for every $i \in [r]$, and $E(y) = \sum_{y_i \gt 0} y_i \log\bigl((\sum_j y_j)/y_i\bigr)$ (with $E(0) = 0$). At this exact balanced input, let $\mathcal{C}_{\mathrm{multi}}$ denote the class of price certificates satisfying (2.11) in Theorem 2.5 (finite nonnegative exponential sums $F_a, B_0$ and a polynomial remainder $P$ with zero constant term and nonnegative monomial coefficients), and let $\mathcal{C}_{B2}$ denote the broader class of price certificates defined in Definition 7.1 of Section 7 (allowing finite sums or nonnegative Borel integrals with pooled tilts and any remainder $P$ satisfying ${\mathbb{E}}[P(X)] \ge 0$ on every finite family of Gram matrices).

Every certificate in $\mathcal{C}_{\mathrm{multi}}$ belongs to $\mathcal{C}_{B2}$. Indeed, for any finite family of $M \times M$ Gram matrices $G^{(i)}_{uv} = \langle \phi_i(u), \phi_i(v) \rangle$ on a common finite index set $\Omega$ of size $M$ and independent uniform indices $u, v \in \Omega$, the tensor-product identity of Section 2 gives, for every multi-index $\alpha = (\alpha_i)_{i \in I} \in {\mathbb{Z}}_{\ge 0}^I$,

$$
{\mathbb{E}}\left[\prod_{i \in I} \bigl(G^{(i)}_{uv}\bigr)^{\alpha_i}\right] = \lVert \frac{1}{M} \sum_{u \in \Omega} \bigotimes_{i \in I} \phi_i(u)^{\otimes \alpha_i} \rVert^2 \ge 0. \tag{6.37}
$$

Hence any polynomial $P$ with zero constant term and nonnegative monomial coefficients satisfies ${\mathbb{E}}[P(X)] \ge 0$ on every finite Gram family, establishing the strict certificate-class inclusion $\mathcal{C}_{\mathrm{multi}} \subsetneq \mathcal{C}_{B2}$ (strict because $\mathcal{C}_{B2}$ also admits pooled or integral responses and general Gram-positive remainders).

For any certificate $c$ in $\mathcal{C}_{B2}$ with active weights $J_i \gt 0$ ($i \in I$), $J_i = 0$ ($i \notin I$), total weight $S = \sum_{i=1}^r J_i$, and prices $u_i$, we define its single-projection ordinary-entropy saving at $x = (1, \dots, 1)$ by

$$
\mathop{\mathrm{Sav}}\nolimits (c) := r L - \frac{1}{1 + S} \sup_{0 \le d_i \le 1} \sum_{i=1}^{r} \bigl[u_i d_i + J_i E(x - d_i e_i)\bigr]. \tag{6.38}
$$

**Proposition 6.3.** Fix an integer $r \ge 2^{36}$ and let $L = \log r$. At the exact balanced input $x = (1, \dots, 1)$ and $p_i = 1/r$ ($i \in [r]$), the explicit certificate $c^\ast \in \mathcal{C}_{\mathrm{multi}}$ of Lemma 6.1 with $I = [r]$, $J_i = J_{\max} = 2^{34} r^2 L^5$, and $u_i = J_{\max} L + 2^{14} r L^3$ satisfies $\mathop{\mathrm{Sav}}\nolimits (c^\ast ) \gt 2^{-36}/(r^2 L^4)$. Combined with $\mathcal{C}_{\mathrm{multi}} \subsetneq \mathcal{C}_{B2}$ and Theorem 7.7, the supremum single-projection saving obeys the two-sided bound

$$
\frac{2^{-36}}{r^2 L^4} \le \sup_{c \in \mathcal{C}_{\mathrm{multi}}} \mathop{\mathrm{Sav}}\nolimits (c) \le \sup_{c \in \mathcal{C}_{B2}} \mathop{\mathrm{Sav}}\nolimits (c) \le \frac{2^{48}}{r^2}. \tag{6.39}
$$

Moreover, if the thresholds are lowered to $p'_i = 1/r - 2d$ by a positive degree margin $2d \in (0, 1/r - r^{-4}]$ as required in Theorem 2.5, then for all sufficiently small $d \gt 0$ the same bracket $[2^{-36}/(r^2 L^4),\thinspace 2^{48}/r^2]$ holds for the supremum saving over both $\mathcal{C}_{\mathrm{multi}}$ and $\mathcal{C}_{B2}$ evaluated at $p'$.

*Proof.* Set $I = [r]$, $J = J_{\max} = 2^{34} r^2 L^5$, $B = 2^{14} r L^3$, $a = L/(64 B) = B/J$, and $u_i = J L + B$ for every $i \in [r]$. Because $r^{-4} \lt 1/r \lt 1$ and $0 \lt J \le J_{\max}$, Lemma 6.1 supplies a certificate $c^\ast \in \mathcal{C}_{\mathrm{multi}} \subsetneq \mathcal{C}_{B2}$ at $p_i = 1/r$.

For each $i \in [r]$ and $0 \le h \lt 1$, applying the integral identity (6.21) at $b = x = (1, \dots, 1)$ (where $n = r$, $w_i = 1/r$, and $\ell_i = L$) gives

$$
E(x) - E(x - h e_i) = \int_0^h \log\frac{r - s}{1 - s}\thinspace ds. \tag{6.40}
$$

The integrand starts at $L$ and has derivative $(r - 1)/((r - s)(1 - s)) \ge 1 - 1/r \ge 1/2$, whence $E(x) - E(x - h e_i) \ge h L + h^2/4$. Because $(1 - h)\log(1 - h) \to 0$ as $h \uparrow 1$ and $E(x - e_i) = (r - 1)\log(r - 1)$, continuity extends this inequality to all $0 \le h \le 1$. Substituting $u_i = J L + B$ therefore gives, for every $i \in [r]$ and every $h \in [0, 1]$,

$$
u_i h + J\bigl(E(x - h e_i) - E(x)\bigr) \le B h - \frac{J h^2}{4} \le \frac{B^2}{J} = B a = \frac{L}{64}. \tag{6.41}
$$

Summing (6.41) over all $r$ coordinates with $S = r J$ and $E(x) = r L$ yields

$$
\frac{1}{1 + r J} \sup_{0 \le d_i \le 1} \sum_{i=1}^{r} \bigl[u_i d_i + J E(x - d_i e_i)\bigr] \le \frac{r J (r L) + r L / 64}{1 + r J} = r L - \frac{(63/64) r L}{1 + r J}. \tag{6.42}
$$

Since $r J = 2^{34} r^3 L^5 \gt 1$, we have $1 + r J \lt 2 r J$, and therefore

$$
\mathop{\mathrm{Sav}}\nolimits (c^\ast ) \ge \frac{(63/64) r L}{1 + r J} \gt \frac{63}{128} \cdot \frac{L}{J} \gt \frac{L}{4 J} = \frac{2^{-36}}{r^2 L^4}. \tag{6.43}
$$

(The rational prefactor identities $B^2/J = L/64$, $63/128 \gt 1/4$, and $4 J = 2^{36} r^2 L^5$ are also verified in Section 8.) Combining (6.43) with $\mathcal{C}_{\mathrm{multi}} \subsetneq \mathcal{C}_{B2}$ and the upper bound $\sup_{c \in \mathcal{C}_{B2}} \mathop{\mathrm{Sav}}\nolimits (c) \le 2^{48}/r^2$ of Theorem 7.7 proves (6.39).

Now suppose the thresholds are reduced to $p'_i = 1/r - 2d$ with $0 \lt 2d \le 1/r - r^{-4}$. Because $p'_i \in [r^{-4}, 1)$, Lemma 6.1 applies directly to the same polynomial and strictly interior buffer tilts $\lbrace -r^{-5}, r^{-5}\rbrace ^r$ at $p'$, yielding a certificate $c^\ast (d) \in \mathcal{C}_{\mathrm{multi}}$ with weights $J_i = J$ and prices $u_i(p') = J\log(1/p'_i) + B = J L + B + \delta(d)$, where $\delta(d) := J\log(1/(1 - 2dr)) \downarrow 0$ as $d \downarrow 0$. Repeating (6.41)–(6.43) with $B$ replaced by $B + \delta(d)$ gives, for all sufficiently small $d \gt 0$ (so that $(B + \delta(d))^2/J \lt L$),

$$
\mathop{\mathrm{Sav}}\nolimits (c^\ast (d)) \ge \frac{r\bigl(L - (B + \delta(d))^2/J\bigr)}{1 + r J} \gt \frac{L - (B + \delta(d))^2/J}{2 J}. \tag{6.44}
$$

As $d \downarrow 0$, the right-hand side converges to $(63/128)(L/J) \gt L/(4J) = 2^{-36}/(r^2 L^4)$, so $\mathop{\mathrm{Sav}}\nolimits (c^\ast (d)) \gt 2^{-36}/(r^2 L^4)$ for all sufficiently small $d \gt 0$. Conversely, by Lemma 2.1, lowering $p_i = 1/r$ to $p'_i \lt p_i$ shrinks the admissible tilt interval $[-p'_i/(1 - p'_i), 1] \subset [-p_i/(1 - p_i), 1]$ and increases $D(\cdot, s)$ (that is, $D(p_i, s) \le D(p'_i, s)$). Hence every certificate valid at $p'$ in $\mathcal{C}_{\mathrm{multi}}$ or $\mathcal{C}_{B2}$ is already valid at $p_i = 1/r$ with the same prices and weights, so Theorem 7.7 bounds its saving by at most $2^{48}/r^2$. ∎

We emphasize that Proposition 6.3 concerns the balanced single-projection functional with ordinary entropy pages alone. Passing to an actual Ramsey upper bound requires controlling arbitrary degree distributions, which Theorem 6.2 achieves by recursively updating page bounds across target vectors.

### 6.3. An elementary bound for every fixed palette size

Theorem 6.2 requires $r \ge 2^{36}$. We now give a completely self-contained proof covering every fixed integer $r \ge 2$. The proof follows the factorial normalization and minimum-over-row-laws construction of [26], replacing their conditional cumulant estimates with a direct partial change of page weights and an elementary positive-coefficient polynomial test at the cost of a saving of order $k/r$. For $r \in \lbrace 3, 4, 5\rbrace$, Theorem 4.5 gives much stronger constants; for $r \ge 2^{36}$, Theorem 6.2 gives a better dependence on $r$.

**Theorem 6.4.** Fix an integer $r \ge 2$ and write $K = k - 1$. For all sufficiently large integers $k$ depending on $r$ (with no effective threshold),

$$
R_r(k) \le \frac{(r K)!}{(K!)^r} \exp\left(-\frac{K}{40000000 r}\right) \le \exp\left[\left(r\log r - \frac{1}{40000000 r}\right) k\right]. \tag{6.45}
$$

Moreover, setting $n_r = 80000000 r^2$ and $\gamma_r = r \sum_{j = n_r}^{r n_r - 1} 1/j - 1/(40000000 r) \in {\mathbb{Q}}$, we have

$$
r\log r - \frac{1}{40000000 r} \lt \gamma_r \lt r\log r - \frac{1}{80000000 r}, \tag{6.46}
$$

and consequently $R_r(k) \le e^{\gamma_r k}$ for all sufficiently large $k$ depending on $r$.

*Proof.* We first note that the second inequality of (6.45) and the rational rate (6.46) follow directly from the first inequality of (6.45). By the multinomial theorem, $(rK)!/(K!)^r \le r^{rK} = e^{r K \log r}$. Because $r \ge 2$ and $\log 2 \gt 1/2$, we have $r\log r \ge 2\log 2 \gt 1 \gt 1/(40000000 r)$, so the exponent coefficient $r\log r - 1/(40000000 r)$ is positive and replacing $K = k - 1$ by $k$ increases the right-hand side. For (6.46), comparing the strictly decreasing function $1/x$ with its unit-interval integrals gives

$$
0 \lt \sum_{j = n_r}^{r n_r - 1} \frac{1}{j} - \log r \lt \sum_{j = n_r}^{r n_r - 1}\left(\frac{1}{j} - \frac{1}{j+1}\right) \lt \frac{1}{n_r}. \tag{6.47}
$$

Multiplying by $r$ and subtracting $1/(40000000 r)$ yields (6.46) since $r / n_r = 1/(80000000 r)$, and (6.45) then implies $R_r(k) \le e^{\gamma_r k}$ for all sufficiently large $k$.

Throughout the proof of the first inequality of (6.45), we use only elementary calculus and finite sums: $\log(1 + u) \le u$ for $u \gt -1$, $\log(1 + u) \ge u - u^2/2$ and $\log(1 + u) \ge u/(1 + u)$ for $u \ge 0$, $1/2 \lt \log 2 \lt 1$, and $2 \lt e \lt 3$. For finite probability measures, Jensen's inequality for differentiable convex functions follows by averaging tangent lines, and Hölder's inequality follows by normalizing to unit norms and applying Young's inequality. All finite rational scalar checks on the constants below (parametrized by $10^7$, $600$, and $4 \cdot 10^7$) are also verified by a finite exact computation described in Section 8.

Define the parameters

$$
s = \log r, \qquad \gamma = \frac{1}{10^7 r^2}, \qquad T = \frac{s}{600 \gamma}, \qquad D = \frac{\gamma r K}{4} = \frac{K}{40000000 r}. \tag{6.48}
$$

Recall our convention for this subsection: an $r$-edge-colored vertex set $W$ avoids a vector $b = (b_1, \dots, b_r) \in {\mathbb{Z}}_{\ge 0}^r$ if it contains no monochromatic $K_{b_i + 1}$ in color $i$ for any $i \in [r]$. Put $N = \lvert W \rvert$, $B = \sum_{i=1}^r b_i$, and $M(b) = B! / \prod_{i=1}^r b_i!$. We claim $N + 1 \le M(b)$ for every $b \in {\mathbb{Z}}_{\ge 0}^r$: induct on $B$. If some $b_i = 0$ then $N = 0$ and $1 \le M(b)$; otherwise if $N \ge 1$, the color-$i$ neighborhood of any vertex avoids $b - e_i$, so the induction hypothesis gives $N - 1 \le \sum_{i=1}^r (M(b - e_i) - 1) = M(b) - r$, which implies $N + 1 \le M(b)$ since $r \ge 2$.

Suppose for contradiction that the first inequality of (6.45) fails along an unbounded sequence of integers $K$ at fixed $r$. For each such $K$, an extremal $K_{K+1}$-free coloring on $N = R_r(K + 1) - 1 \ge 1$ vertices avoids $(K, \dots, K)$ and obeys $N + 1 \gt M(K, \dots, K) e^{-D}$. Choose a nonempty $b$-avoiding set $W$ of size $N = \lvert W \rvert$ with $0 \le b_i \le K$ for all $i \in [r]$ satisfying

$$
\log\frac{N + 1}{M(b)} \gt \gamma(r K - B) - D \tag{6.49}
$$

with $B = \sum_{i=1}^r b_i$ minimal. Because $N \ge 1$, every coordinate obeys $b_i \ge 1$. Because $N + 1 \le M(b)$, (6.49) implies $\gamma(r K - B) - D \lt 0$, so $B \gt r K - D/\gamma = 3 r K / 4$.

To bound $\log N$ from below, compare $\log(n!) = \sum_{j=1}^n \log j$ with $\int_1^n \log x\thinspace dx$ to obtain $\log(n!) = n\log n - n + 1 + E_n$ with $0 \le E_n \le \log n$ for every integer $n \ge 1$. Applying this to $B!$ and each $b_i!$ (with $1 \le b_i \le K$) gives $\log M(b) \ge B\log(B/K) - r(1 + \log K)$. Using $\gamma(r K - B) \ge 0$ and $N + 1 \le 2N$ in (6.49) therefore gives

$$
\log N \ge B\log(B/K) - r(1 + \log K) - D - \log 2. \tag{6.50}
$$

Because $(3/2)^7 = 2187/128 \gt 16 = 2^4$, we have $\log(3/4) \ge -(3/7)\log 2 \ge -(3/7)\log r$ for $r \ge 2$, and thus $\log(3r/4) \ge (4/7) s$. Since $B \gt 3 r K / 4$, the leading term satisfies $B\log(B/K) \gt (3/7) r K s$. Also $D/(r K s) = \gamma/(4s) \lt 1/(8 \cdot 10^7) \lt 1/1000$, and $3/7 - 1/1000 \gt 2/5$. Because $(r(1 + \log K) + \log 2)/(r K s) \to 0$, we obtain $\log N \ge (2/5) r K s$ for all sufficiently large $K$ in the sequence.

For each $i \in [r]$ and $1 \le j \le b_i$, let $(n)_j = n(n - 1)\cdots(n - j + 1)$ and define

$$
T_i(j) = N e^{\gamma j} \frac{(b_i)_j}{(B)_j}, \tag{6.51}
$$

together with $T_i(0) = N$. Note the exact factorial identity $M(b - j e_i)/M(b) = (b_i)_j/(B)_j$ (including at $j = b_i$, where $0! = 1$). Every color-$i$ clique $Q \subseteq W$ of size $1 \le j \le b_i$ has strictly fewer than $T_i(j)$ common color-$i$ neighbors in $W$: otherwise its common neighborhood $P$ is nonempty (since $T_i(j) \gt 0$), avoids $b - j e_i$, and satisfies $(\lvert P \rvert + 1)/(N + 1) \ge \lvert P \rvert/N$ (as $\lvert P \rvert \le N$), whence $\log((\lvert P \rvert + 1)/M(b - j e_i)) \ge \gamma j + \log((N + 1)/M(b)) \gt \gamma(r K - (B - j)) - D$, contradicting minimality of $B$.

For $x \in W$, write $N_i(x)$ for the color-$i$ neighborhood of $x$ in $W$ (excluding $x$). Put $v = \gamma K$. By (6.51) at $j = 1$, each quantity $b_i - e^{-\gamma} B \lvert N_i(x) \rvert/N$ is strictly positive. Round each up to a positive integer multiple of $v/10$, obtaining $h_i(x) \in (v/10){\mathbb{Z}}_{\ge 1}$. Since $\sum_{i=1}^r \lvert N_i(x) \rvert = N - 1$, $1 - e^{-\gamma} \le \gamma$, $B \le r K$, and $B/N \to 0$ exponentially, we obtain for all large $K$

$$
\sum_{i=1}^{r} h_i(x) \le \gamma B + \frac{B}{N} + \frac{r v}{10} \le \frac{6}{5} r v. \tag{6.52}
$$

Each integer $10 h_i(x)/v$ lies in $\lbrace 1, \dots, 12 r\rbrace$, so at most $(12 r)^r \lt (12 r + 1)^r$ rounded vectors exist. By pigeonhole, there is a subset $X_0 \subseteq W$ of size $\lvert X_0 \rvert \ge N / (12 r + 1)^r$ sharing a common vector $h = (h_1, \dots, h_r)$. Define the target clique lengths

$$
t_i = 1 + \min\bigl\lbrace b_i,\thinspace \lceil 6(h_i + v) \rceil\bigr\rbrace \qquad (i \in [r]). \tag{6.53}
$$

Then $\sum_{i=1}^r t_i \le 2r + 6\sum_{i=1}^r h_i + 6 r v \le 2r + (66/5) r v \le 14 r v$ for all large $K$. Call color $i$ terminal if $t_i = b_i + 1$ and active if $t_i \le b_i$. At least one color is active, because if every color were terminal then $3 r K / 4 \lt B \lt \sum_{i=1}^r t_i \le 14 \gamma r K$, impossible since $14\gamma \lt 3/4$. Any terminal color reaching $t_i = b_i + 1$ vertices completes a forbidden clique.

For each active color $i$ (temporarily suppressing subscripts on $t_i, b_i, h_i$), define the scalars

$$
p = e^\gamma \frac{b - h}{B}, \qquad a = \frac{t v}{b}, \qquad q = N p^t e^{-a}, \qquad M = \frac{5 B}{b}. \tag{6.54}
$$

(Throughout, $M$ without an argument denotes this active-color scalar, distinct from the multinomial $M(b)$.) Since $t = 1 + \lceil 6(h + v) \rceil \le b$, we have $h + v \le (t - 1)/6 \lt b/6$, $t \gt 6v$, $p \gt 5b/(6B)$, $a \lt t/6$, and $p \le \lvert N_i(x) \rvert/N$ for every $x \in X_0$. Using $b \gt 6v = 6\gamma K$ and $B \le rK$ gives $M = 5B/b \lt 5r/(6\gamma) \lt 10^7 r^3 \lt r^{27}$ (as $10^7 \lt 2^{24} \le r^{24}$), hence $\log M \lt 27 s \lt T = s/(600\gamma)$.

We claim that every active color satisfies

$$
T_i(j) \le q M^{t - j} \qquad (0 \le j \le t). \tag{6.55}
$$

To verify (6.55), set $c = 1 - b/B$. Since $b \le K$ and $B \gt 3 r K / 4 \ge 3 K / 2$ (as $r \ge 2$), we have $c \gt 1/3$. For $1 \le j \le t \le b$, the factor $e^{\gamma j}$ cancels in $T_i(j)/(N p^j) = \prod_{l=0}^{j-1} \frac{(b - l) B}{(B - l)(b - h)}$. For each $0 \le l \le j - 1$, rearranging and applying $\log(1 + u) \le u$ yields

$$
\log\frac{(b - l) B}{(B - l)(b - h)} \le \frac{(b - l) B}{(B - l)(b - h)} - 1 = \frac{h - c l}{b - h} - \frac{c l^2}{(B - l)(b - h)} \le \frac{h - c l}{b - h}. \tag{6.56}
$$

Summing (6.56) over $0 \le l \le j - 1$, using $c(t - 1)/2 \ge \frac{1}{3}\cdot 3(h + v) = h + v$, $c \lt 1$, and $1/2 \lt (b - h)/b \lt 1$ (bounding the nonnegative and nonpositive parts separately), we obtain

$$
\log\frac{T_i(j)}{N p^j} \le \frac{j}{b - h}\left(h - \frac{c(t - 1)}{2} + \frac{c(t - j)}{2}\right) \le \frac{j}{b - h}\left(\frac{t - j}{2} - v\right) \le \frac{t(t - j)}{b} - \frac{j v}{b}. \tag{6.57}
$$

Adding $a = t v / b$ gives $\log(T_i(j)/(N p^j)) + a \le (t - j)(t + v)/b \le (7/6)(t - j)$ since $t \le b$ and $v \lt b/6$. This inequality also holds at both endpoints: at $j = 0$, $\log(T_i(0)/(N p^0)) + a = a \lt t/6 \lt (7/6)(t - 0)$; at $j = t$, (6.57) gives $\log(T_i(t)/(N p^t)) + a \le 0$, so $T_i(t) \le q$. Finally, using $k! \ge 2$ for $k \ge 2$ in the exponential series gives $e^{1/6} \lt 1 + \frac{1}{6} + \frac{1}{2}\sum_{k=2}^{\infty} 6^{-k} = 1 + \frac{1}{6} + \frac{1}{60} = \frac{71}{60} \lt \frac{6}{5}$. Combined with $e \lt 3$, $p \gt 5b/(6B)$, and $3(6/5)^2 = 108/25 \lt 5$, this implies $e^{7/6}/p \lt 5B/b = M$. Exponentiating proves (6.55).

We now maximize a potential over simultaneous neighborhoods. Consider configurations consisting of pairwise disjoint monochromatic cliques $Q_i \subseteq X_0$ of color $i$ with orders $j_i = \lvert Q_i \rvert \le t_i - 1$ and a nonempty set $X \subseteq X_0 \cap \bigcap_{i=1}^r Y_i$, where $Y_i = \bigcap_{x \in Q_i} N_i(x)$ (with the empty intersection equal to $W$). Put $m_i = t_i - j_i$. In each active color (suppressing subscripts), write $A_x(y) = {\mathbf{1}}_{y \in N_i(x)}$ and define

$$
F = \min_{\mu} \sum_{y \in Y} \left(\sum_{x \in X} \mu(x) A_x(y)\right)^m, \qquad H = \log(F/q), \tag{6.58}
$$

where $\mu$ ranges over all probability vectors on $X$ (attained by continuity on the finite simplex). Require each active color to satisfy $F \gt 0$ and

$$
H \ge a\left(1 - \frac{2 j}{3 t}\right). \tag{6.59}
$$

Call such a configuration feasible. The initial configuration ($Q_i = \emptyset$, $X = X_0$) is feasible: for every active color, Jensen's inequality for $u \mapsto u^t$ and $\lvert N_i(x) \rvert \ge p N$ give $F \ge N p^t = q e^a$, so $H \ge a$. Any nonempty restriction $S \subseteq X$ preserves feasibility because minimizing over a smaller simplex can only increase each $F$.

No feasible configuration can have $m_i = 1$. In a terminal color, $m_i = 1$ means $j_i = b_i$, and any $x \in X \subseteq Y_i$ completes a forbidden $K_{b_i + 1}$. In an active color, $m_i = 1$ means $j_i = t_i - 1$ and $F = \min_{x \in X} \lvert Y_i \cap N_i(x) \rvert$, while (6.59) gives $H \ge a/3 \gt 0$, whence $F \gt q \ge T_i(t_i)$ by (6.55), contradicting (6.51) for $Q_i \cup \lbrace x\rbrace$. Thus $m_i \ge 2$ for every $i \in [r]$.

In every active color, $F \le \lvert Y \rvert \le T_i(j_i) \le q M^m$ by (6.51) and (6.55) (including $j_i = 0$), which gives

$$
\frac{a}{3} \le H \le m \log M, \qquad a \gt 6 \gamma^2 K, \qquad m \ge \frac{2 \gamma^2 K}{27 s}. \tag{6.60}
$$

Here and below, every $O_r(\cdot)$ constant depends only on the fixed $r$ and holds uniformly across all feasible configurations. Put $W_i^\ast = 8 T t_i$. For each active color, define $f(0) = 0$ and

$$
f'(z) = \max\left\lbrace \frac{1}{W^\ast },\thickspace \frac{1 - (z - a)_+/a}{a}\right\rbrace \qquad (z \ge 0). \tag{6.61}
$$

Since $a \lt t/6 \lt 8 T t = W^\ast$, we have $1/W^\ast \lt 1/a$. Hence $f'$ is positive, at most $1/a$, and Lipschitz with constant $1/a^2$. Moreover, $f(z) = z/a$ on $[0, a]$, and integrating the triangular excess above $1/W^\ast$ yields $f(H) \le 3/2 + H/W^\ast \le 3/2 + (m\log M)/(8 T t) \lt 13/8 \lt 2$ (as $m \le t$ and $\log M \lt T$). Since $f$ is strictly increasing, (6.59) is equivalent to $f(H) \ge 1 - 2 j / (3 t)$.

Maximize over the finite collection of feasible configurations the potential

$$
\mathcal{P} = \log\lvert X \rvert + 8 T \sum_{i=1}^{r} j_i + \sum_{i \text{ active}} W_i^\ast \bigl(f_i(H_i) - 1\bigr). \tag{6.62}
$$

Because the initial configuration is feasible with $f_i(H_i) \ge 1$, the maximum is at least $\log\lvert X_0 \rvert$. Because $f_i(H_i) - 1 \lt 1$ and $j_i \lt t_i$, the remaining two terms sum to at most $16 T \sum_{i=1}^r t_i \le 16 \cdot \frac{s}{600\gamma} \cdot 14 r \gamma K = \frac{224}{600} r K s$. Combined with $\log\lvert X_0 \rvert \ge (2/5) r K s - r\log(12 r + 1)$, this implies

$$
\log\lvert X \rvert \ge \left(\frac{2}{5} - \frac{224}{600}\right) r K s - r\log(12 r + 1) = \frac{2}{75} r K s - r\log(12 r + 1) \to \infty. \tag{6.63}
$$

At this maximizer, for any nonempty restriction $S \subseteq X$ (denoting changes by $\Delta$), maximality of $\mathcal{P}$ and $f'_i \ge 1/W_i^\ast$ yield

$$
\log\frac{\lvert X \rvert}{\lvert S \rvert} \ge \sum_{i \text{ active}} W_i^\ast \Delta f_i, \qquad W_i^\ast \Delta f_i \ge \Delta H_i \ge 0. \tag{6.64}
$$

We work at this maximizer for the remainder of the proof. For each active color $i$ (suppressing subscripts), fix a minimizing probability vector $\mu$ on $X$ in (6.58) and set $U_y = \sum_{x \in X} \mu(x) A_x(y)$ for $y \in Y$. Partition $Y = Y_+ \cup Y_0$, where $Y_+ = \lbrace y \in Y : U_y \gt 0\rbrace$ and $Y_0 = \lbrace y \in Y : U_y = 0\rbrace$. Define the probability measure $\nu_y = U_y^m / F$ on $Y_+$, and for every $x \in X$ set $B_x(y) = A_x(y)/U_y$ on $Y_+$. For any $x \in X$ (including $x \notin \mathop{\mathrm{supp}}\nolimits (\mu)$) and $\varepsilon \in [0, 1]$, the convex combination $\mu_\varepsilon = (1 - \varepsilon)\mu + \varepsilon \delta_x$ is a probability vector on $X$, so $\Phi(\varepsilon) := \sum_{y \in Y} ((1 - \varepsilon) U_y + \varepsilon A_x(y))^m \ge F = \Phi(0)$. Splitting $\Phi(\varepsilon)$ over $Y_+ \cup Y_0$, each term $y \in Y_+$ has right derivative $m U_y^{m-1}(A_x(y) - U_y) = m F \nu_y (B_x(y) - 1)$ at $\varepsilon = 0^+$, while each zero-fiber term $y \in Y_0$ equals $(\varepsilon A_x(y))^m$ and therefore has right derivative $0$ at $\varepsilon = 0^+$ strictly because $m \ge 2$. Minimality gives $0 \le \Phi'(0^+) = m F ({\mathbb{E}}_\nu B_x - 1)$, whence ${\mathbb{E}}_\nu B_x \ge 1 \gt 0$ for every $x \in X$.

Define $C_x = B_x / {\mathbb{E}}_\nu B_x$ on $Y_+$. Then $0 \le C_x \le B_x$ and ${\mathbb{E}}_\nu C_x = 1$. Since $A_x(y) \in \lbrace 0, 1\rbrace$, (6.51), (6.55), and $F \gt q$ yield

$$
{\mathbb{E}}_\nu C_x^m \le {\mathbb{E}}_\nu B_x^m = \frac{1}{F} \sum_{y \in Y_+} A_x(y)^m \le \frac{\lvert Y \cap N_i(x) \rvert}{F} \lt \frac{q M^{m-1}}{q} = M^{m-1}. \tag{6.65}
$$

For any $u \in [1, m]$, writing $u = (1 - \xi) + \xi m$ with $\xi = (u - 1)/(m - 1) \in [0, 1]$ and applying Hölder's inequality gives ${\mathbb{E}}_\nu C_x^u \le ({\mathbb{E}}_\nu C_x)^{1 - \xi} ({\mathbb{E}}_\nu C_x^m)^\xi \le M^{u - 1}$; in particular, ${\mathbb{E}}_\nu C_x^2 \le M$.

For each active color, define the parameters $d, \alpha$ and correlation kernel $Z_i$ on $X \times X$ by

$$
d = W^\ast f'(H), \qquad \alpha = \frac{1}{2 t m f'(H)}, \qquad Z_i(x, y) = \frac{{\mathbb{E}}_\nu[(C_x - 1)(C_y - 1)]}{\alpha} \qquad (x, y \in X). \tag{6.66}
$$

Observe the uniform bounds $1 \le d \le W^\ast /a = 8 T b / v$, the exact identity $d m \alpha = 4 T$, $d M \le (8 T b / v)(5 B / b) = 40 T B / (\gamma K) \le 40 T r / \gamma$, $m \alpha = 4 T / d \le 4 T = O_r(1)$, and $\alpha \le 4 T / m = O_r(K^{-1})$ by (6.60). For terminal colors set $Z_i \equiv 0$. Each $Z_i$ is a Gram matrix, given by inner products of vectors indexed by $z \in Y_+$ with coordinates $\sqrt{\nu_z/\alpha}(C_x(z) - 1)$ (or zero vectors for terminal colors). Consequently, for independent uniform $x, y \in X$, expanding each inner product into coordinates shows that every mixed moment ${\mathbb{E}}[\prod_{i=1}^r Z_i(x, y)^{\alpha_i}]$ is a nonnegative sum of squares.

For any probability vector $\mu'$ on $S \subseteq X$, put $G = \sum_{y \in S} \mu'(y) C_y$ on $Y_+$ and $U'_z = \sum_{y \in S} \mu'(y) A_y(z)$ on $Y$. On $Y_+$, the inequality $U_z C_y(z) \le U_z B_y(z) = A_y(z)$ gives $U'_z \ge U_z G(z) \ge 0$ and $A_x(z) \ge U_z C_x(z) \ge 0$. Dropping the nonnegative zero-fiber terms $z \in Y_0$ produces the old-page bounds

$$
\begin{aligned} \sum_{z \in Y} (U'_z)^m &\ge \sum_{z \in Y_+} (U_z G(z))^m = F {\mathbb{E}}_\nu[G^m], \\ \sum_{z \in Y \cap N_i(x)} (U'_z)^{m-1} &\ge \sum_{z \in Y_+} (U_z C_x(z))(U_z G(z))^{m-1} = F {\mathbb{E}}_\nu[C_x G^{m-1}]. \end{aligned} \tag{6.67}
$$

Moreover, ${\mathbb{E}}_\nu C_x = {\mathbb{E}}_\nu C_y = 1$ implies ${\mathbb{E}}_\nu[C_x G] = 1 + \alpha \sum_{y \in S} \mu'(y) Z_i(x, y)$.

We now prove that extending a clique cannot preserve a large partner set without negative correlation. Fix $x \in X$ and a color $i \in [r]$, and suppose $S \subseteq X \cap N_i(x)$ is nonempty with $Z_i(x, y) \gt -1$ for all $y \in S$. We claim that $\lvert S \rvert \lt e^{-2T} \lvert X \rvert$ for all large $K$. Consider extending $Q_i$ to $Q_i \cup \lbrace x\rbrace$ and restricting $X$ to $S$. Since $x \in X \subseteq X_0 \cap \bigcap_l Y_l$, the cliques remain pairwise disjoint and $j_i + 1 \le t_i - 1$ (because $m_i \ge 2$). If color $i$ is terminal and $m_i = 2$, then $j_i = b_i - 1$, so any $y \in X \cap N_i(x)$ would make $Q_i \cup \lbrace x, y\rbrace$ a forbidden $K_{b_i + 1}$; hence $X \cap N_i(x) = \emptyset$ and the claim is vacuous. For terminal colors with $m_i \ge 3$ there is no height constraint or height cost. For an active color $i$, we have $\alpha \le 1/6$ for large $K$, so ${\mathbb{E}}_\nu[C_x G] \gt 1 - \alpha \gt 0$ for every $\mu'$ on $S$. Applying Jensen's inequality under the probability measure $C_x \thinspace d\nu$ to the convex function $u \mapsto u^{m-1}$ ($m - 1 \ge 1$) in the second inequality of (6.67) gives $F' \ge F(1 - \alpha)^{m-1} \gt 0$, whence $H' \ge H - \delta$ for $\delta := -(m - 1)\log(1 - \alpha) \lt m\alpha/(1 - \alpha) \le (6/5) m \alpha = O_r(1)$. Since $H \ge a/3 \gt 2\gamma^2 K$, we have $H - \delta \gt 0$ for large $K$. Integrating the $1/a^2$-Lipschitz bound on $f'$ over $[H - \delta, H]$ yields

$$
f(H) - f(H') \le f'(H)\delta + \frac{\delta^2}{2 a^2} \le \frac{3}{5 t} + O_r(K^{-2}) \le \frac{2}{3 t}, \tag{6.68}
$$

because $f'(H)\cdot(6/5) m \alpha = 3/(5 t)$ and $t \le K$. Thus $f(H') \ge 1 - 2(j + 1)/(3t)$, confirming (6.59), while all other active colors only increase their minima. The extended configuration is therefore feasible. If $\lvert S \rvert \ge e^{-2T} \lvert X \rvert$, then $\mathcal{P}$ increases by at least $8 T - 2 T - W_i^\ast \cdot (2/(3 t_i)) = (2/3) T \gt 0$, contradicting maximality.

Next we bound positive tails via a partial change of page weights. Fix $x \in X$ and a nonempty $S \subseteq X$ such that $Z_i(x, y) \ge z \ge 0$ for every $y \in S$ in an active color $i$. For any $\lambda \in [0, 1]$, define $\Lambda = 1 + \lambda(C_x - 1) = (1 - \lambda) + \lambda C_x \ge 0$ on $Y_+$. Then ${\mathbb{E}}_\nu \Lambda = 1$ and ${\mathbb{E}}_\nu \Lambda^2 = 1 + \lambda^2({\mathbb{E}}_\nu C_x^2 - 1) \le 1 + \lambda^2 M$. Because $m \ge 2$, the dual exponent $m' = m/(m - 1)$ lies in $(1, 2]$; writing $m' = (1 - \xi)\cdot 1 + \xi \cdot 2$ with $\xi = 1/(m - 1) \in (0, 1]$, Hölder interpolation gives ${\mathbb{E}}_\nu \Lambda^{m'} \le ({\mathbb{E}}_\nu \Lambda)^{1 - \xi} ({\mathbb{E}}_\nu \Lambda^2)^\xi = ({\mathbb{E}}_\nu \Lambda^2)^{1/(m - 1)}$, hence

$$
(m - 1)\log {\mathbb{E}}_\nu \Lambda^{m/(m - 1)} \le \log {\mathbb{E}}_\nu \Lambda^2 \le \log(1 + \lambda^2 M) \le \lambda^2 M. \tag{6.69}
$$

For any probability vector $\mu'$ on $S$, ${\mathbb{E}}_\nu[\Lambda G] = (1 - \lambda) + \lambda {\mathbb{E}}_\nu[C_x G] \ge 1 + \lambda \alpha z$. Applying Hölder's inequality with conjugate exponents $(m, m/(m - 1))$ to $\Lambda G \ge 0$ gives $1 + \lambda \alpha z \le ({\mathbb{E}}_\nu \Lambda^{m/(m - 1)})^{(m - 1)/m} ({\mathbb{E}}_\nu G^m)^{1/m}$. Taking $m\log(\cdot)$ and minimizing over $\mu'$ via the first inequality of (6.67) yields

$$
\Delta H \ge m \log(1 + \lambda \alpha z) - \lambda^2 M. \tag{6.70}
$$

We first deduce a crude exponential tail. If $Z_i(x, y) \ge z \ge 0$ for some $y \in S$, Cauchy–Schwarz gives $1 + \alpha z \le {\mathbb{E}}_\nu[C_x C_y] \le ({\mathbb{E}}_\nu C_x^2)^{1/2} ({\mathbb{E}}_\nu C_y^2)^{1/2} \le M$. Putting $\lambda = 1$ in (6.70) and applying (6.64), $\log(1 + u) \ge u/(1 + u)$, $d m \alpha = 4 T$, $d M \le 40 T r/\gamma$, and $M \lt 10^7 r^3$, we get

$$
\log\frac{\lvert X \rvert}{\lvert S \rvert} \ge \Delta H \ge \frac{m \alpha z}{1 + \alpha z} - M \ge \frac{d m \alpha}{d M} z - M \ge \frac{\gamma}{10 r} z - 10^7 r^3. \tag{6.71}
$$

Applying (6.71) to $\lbrace y \in X : Z_i(x, y) \gt z\rbrace$ and averaging over uniform $x \in X$ gives, for independent uniform $x, y \in X$,

$$
{\mathbb{P}}\lbrace Z_i \gt z\rbrace \le \exp\left(10^7 r^3 - \frac{\gamma z}{10 r}\right) \qquad (z \ge 0), \tag{6.72}
$$

which also holds trivially for empty sets and terminal colors. Set $Z_\ast = \max_{1 \le i \le r} (Z_i)_+$. For any fixed integer $j \ge 0$ and large $K$ (with $n_0 := \lfloor K^{1/8} \rfloor \ge 2$), covering $\lbrace Z_\ast \gt K^{1/8}\rbrace$ by intervals $[n, n + 1)$ for $n \ge n_0$ and using $\lbrace Z_\ast \ge n\rbrace \subseteq \bigcup_{i=1}^r \lbrace Z_i \gt n - 1\rbrace$ yields

$$
{\mathbb{E}}\bigl[{\mathbf{1}}_{Z_\ast \gt K^{1/8}} Z_\ast ^j\bigr] \le \sum_{n = n_0}^{\infty} (n + 1)^j r \exp\left(10^7 r^3 - \frac{\gamma(n - 1)}{10 r}\right) \to 0 \qquad (K \to \infty), \tag{6.73}
$$

as the tail of a convergent series at fixed $r$.

For the sharper joint tail on $[0, K^{1/8}]$, set

$$
\beta = \frac{1}{2}\log(2r) \le s, \qquad \lambda = \frac{3\beta}{4 T} \lt 1, \qquad P = \frac{45 r \beta^2}{2 T \gamma}, \tag{6.74}
$$

where $\beta \le s$ since $2r \le r^2$ and $\lambda \le 450\gamma \lt 1$. For $z \in [0, K^{1/8}]$, put $g = (m\log(1 + \lambda\alpha z) - \lambda^2 M)_+$. Then $0 \le g \le \Delta H$ (by (6.64) and (6.70)), $g \le m\lambda\alpha z = (4T/d)\lambda z \le 4T\lambda z$ (as $d \ge 1$), and $d g \ge d m\log(1 + \lambda\alpha z) - d \lambda^2 M$ (valid even when $g = 0$, since $d \gt 0$). Integrating the $1/a^2$-Lipschitz bound on $f'$ over $[H, H + g]$ and using $\log(1 + u) \ge u - u^2/2$ for $u = \lambda\alpha z \ge 0$ yields

$$
\begin{aligned} W^\ast \Delta f &\ge d g - \frac{W^\ast g^2}{2 a^2} \\ &\ge 4 T \lambda z - d \lambda^2 M - 2 T \lambda^2 \alpha z^2 - \frac{W^\ast g^2}{2 a^2} \ge 3\beta z - P - 1 \end{aligned} \tag{6.75}
$$

for all sufficiently large $K$ uniformly over configurations and $z \in [0, K^{1/8}]$, because $4 T \lambda z = 3\beta z$, $d \lambda^2 M \le (40 T r / \gamma)(9\beta^2 / (16 T^2)) = P$, and both remaining error terms are $O_r(K^{-3/4})$ (using $\alpha = O_r(K^{-1})$, $W^\ast \le 8 T K$, $a \gt 6 \gamma^2 K$, and $z \le K^{1/8}$). For any subset $J \subseteq [r]$ and thresholds $z_i \in [0, K^{1/8}]$, applying (6.64) once to $\lbrace y \in X : Z_i(x, y) \gt z_i \text{ for all } i \in J\rbrace$ (empty if $J$ contains any terminal color) and averaging over $x \in X$ yields

$$
{\mathbb{P}}\lbrace Z_i \gt z_i \text{ for all } i \in J\rbrace \le \exp\left((P + 1)\lvert J \rvert - 3\beta \sum_{i \in J} z_i\right). \tag{6.76}
$$

Put $V_i = \min((Z_i)_+, K^{1/8}) \in [0, K^{1/8}]$. Pointwise, $e^{2\beta V_i} - 1 = \int_0^{K^{1/8}} 2\beta e^{2\beta z} {\mathbf{1}}_{V_i \gt z}\thinspace dz$, and for $z \in [0, K^{1/8})$ we have $\lbrace V_i \gt z\rbrace = \lbrace Z_i \gt z\rbrace$. Expanding $\prod_{i=1}^r (1 + (e^{2\beta V_i} - 1))$, taking expectations via (6.76), and using $\int_0^{K^{1/8}} 2\beta e^{-\beta z}\thinspace dz \lt 2$, we obtain

$$
{\mathbb{E}}\left[\exp\left(2\beta \sum_{i=1}^{r} V_i\right)\right] \le \sum_{J \subseteq [r]} \bigl(2 e^{P+1}\bigr)^{\lvert J \rvert} = \bigl(1 + 2 e^{P+1}\bigr)^r \le e^{L}, \qquad L := r(P + 3), \tag{6.77}
$$

where the last inequality uses $1 + 2 e^{P+1} \lt 3 e^{P+1} \lt e^2 e^{P+1} = e^{P+3}$ (from $e \gt 2$). Furthermore, $L + \log 4 \lt T$: since $\beta \le s$, $s \gt 1/2$, and $\log 4 \lt 2 \le r$, we have

$$
\frac{r P}{T} \le \frac{45 \cdot 600^2}{2 \cdot 10^7} = \frac{81}{100}, \qquad \frac{3 r + \log 4}{T} \lt \frac{4 r}{10^7 r^2 / 1200} = \frac{4800}{10^7 r} \lt \frac{1}{100}, \tag{6.78}
$$

so $(L + \log 4)/T \lt 82/100 \lt 1$.

We finish with the positive-coefficient polynomial test on independent uniform $x, y \in X$. Define

$$
U = \beta \sum_{i=1}^{r} Z_i, \qquad U_i = U - 2\beta Z_i, \qquad A = \lbrace Z_\ast \le K^{1/8}\rbrace , \qquad E = \Bigl\lbrace \min_{1 \le i \le r} Z_i \gt -1\Bigr\rbrace . \tag{6.79}
$$

On $A$, $U_+ \le \beta \sum_{i=1}^r (Z_i)_+ = \beta \sum_{i=1}^r V_i$, so (6.77) gives ${\mathbb{E}}[{\mathbf{1}}_A e^{2 U_+}] \le e^L$. On $A^c$, since $U_+ \le r \beta Z_\ast$, (6.73) implies ${\mathbb{E}}[{\mathbf{1}}_{A^c} (1 + U_+)^j] \to 0$ as $K \to \infty$ for every fixed integer $j \ge 0$. For every positive integer $n$, the odd moment ${\mathbb{E}}[U^{2n+1}]$ is nonnegative because $U$ is a positive linear combination of the Gram entries $Z_i$. Checking the three cases $u \in [0, 1]$, $u \gt 1$, and $u \lt 0$ directly shows that $u^{2n} + u^{2n+1} \le 1 + 2 u_+^{2n+1}$ for all $u \in {\mathbb{R}}$, so ${\mathbb{E}}[\lvert U \rvert^{2n}] \le 1 + 2{\mathbb{E}}[U_+^{2n+1}]$. Using $2 U_+^{2n+1} = (2n+1)! 2^{-2n} \frac{(2 U_+)^{2n+1}}{(2n+1)!} \le (2n+1)! 2^{-2n} e^{2 U_+}$ on $A$, together with ${\mathbb{E}}[{\mathbf{1}}_{A^c} U_+^{2n+1}] \to 0$ at fixed $n$, and dividing by $(2n)!$ yields

$$
\limsup_{K \to \infty} \frac{{\mathbb{E}}[\lvert U \rvert^{2n}]}{(2n)!} \le \frac{1}{(2n)!} + (2n + 1) 2^{-2n} e^L. \tag{6.80}
$$

Let $p_n(u) = \sum_{j=0}^{2n} u^j / j!$. For $u \lt 0$, the Taylor remainders at orders $2n + 1$ and $2n$ give $e^u - p_n(u) = \frac{e^\xi}{(2n+1)!} u^{2n+1} \lt 0$ and $p_n(u) - e^u = \frac{\lvert u \rvert^{2n}}{(2n)!}(1 - e^{\xi'}) \lt \frac{\lvert u \rvert^{2n}}{(2n)!}$ (for $\xi, \xi' \in (u, 0)$), so $0 \lt e^u \lt p_n(u) \lt e^u + \lvert u \rvert^{2n}/(2n)!$. For $u \ge 0$, $p'_n(u) \ge 1 \gt 0$ (so $p_n$ is positive and strictly increasing on $[0, \infty)$) and $0 \le e^u - p_n(u) = \sum_{j = 2n+1}^{\infty} 2^{-j} \frac{(2u)^j}{j!} \le 2^{-2n} e^{2u}$. Now define the polynomial

$$
B_n = p_n(U) - e^{-2\beta} \sum_{i=1}^{r} p_n(U_i). \tag{6.81}
$$

Since $e^{-2\beta} = 1/(2r)$, its constant term is $1 - r/(2r) = 1/2$, and each nonconstant monomial $Z^\alpha$ has coefficient $c_\alpha\bigl(1 - \frac{1}{2r}\sum_{i=1}^r (-1)^{\alpha_i}\bigr) \ge \frac{1}{2} c_\alpha \gt 0$ where $c_\alpha \gt 0$ is its coefficient in $p_n(U)$. By Gram positivity of mixed moments, ${\mathbb{E}}[B_n] \ge 1/2$.

We bound $B_n$ pointwise across $A \cap E$, $A \cap E^c$, and $A^c$. On $A \cap E$, we have $B_n \le p_n(U) \le e^U + \lvert U \rvert^{2n}/(2n)!$. On $A \cap E^c$, some index $i_0$ obeys $Z_{i_0} \le -1$ and hence $U_{i_0} \ge U + 2\beta$: if $U + 2\beta \le 0$ then $p_n(U_{i_0}) \ge e^{U + 2\beta}$ whether $U_{i_0} \lt 0$ or $U_{i_0} \ge 0$ (as $p_n(U_{i_0}) \ge 1 \ge e^{U + 2\beta}$ in the latter case), giving $B_n \le p_n(U) - e^U \le \lvert U \rvert^{2n}/(2n)!$; if $U + 2\beta \gt 0$ then monotonicity on $[0, \infty)$ gives $p_n(U_{i_0}) \ge p_n(U + 2\beta) \ge e^{U + 2\beta} - 2^{-2n} e^{2U + 4\beta}$, so using $p_n(U) \le e^U + \lvert U \rvert^{2n}/(2n)!$ (valid for all real $U$) and $U \le U_+$ yields $B_n \le \lvert U \rvert^{2n}/(2n)! + 2^{-2n} e^{2\beta} e^{2 U_+}$. On $A^c$, we have $B_n \le p_n(U) \le p_n(U_+) + \lvert U \rvert^{2n}/(2n)!$ (covering $U \ge 0$ identically and $U \lt 0$ via $e^U \lt 1 = p_n(0)$). Combining all three events produces the pointwise inequality

$$
B_n \le {\mathbf{1}}_A {\mathbf{1}}_E e^U + \frac{\lvert U \rvert^{2n}}{(2n)!} + {\mathbf{1}}_A 2^{-2n} e^{2\beta} e^{2 U_+} + {\mathbf{1}}_{A^c} p_n(U_+). \tag{6.82}
$$

Taking expectations in (6.82), applying Cauchy–Schwarz to ${\mathbb{E}}[{\mathbf{1}}_A {\mathbf{1}}_E e^U] \le ({\mathbb{E}}[{\mathbf{1}}_A e^{2 U_+}])^{1/2} {\mathbb{P}}(E)^{1/2} \le e^{L/2} \sqrt{{\mathbb{P}}(E)}$, and noting ${\mathbb{E}}[{\mathbf{1}}_{A^c} p_n(U_+)] \to 0$ as $K \to \infty$ at fixed $n$, we obtain

$$
\frac{1}{2} \le e^{L/2} \sqrt{{\mathbb{P}}(E)} + \frac{{\mathbb{E}}[\lvert U \rvert^{2n}]}{(2n)!} + 2^{-2n} e^{2\beta + L} + o_{K \to \infty}(1). \tag{6.83}
$$

Choose a subsequence attaining $\liminf_{K \to \infty} {\mathbb{P}}(E)$, take the limit superior along this subsequence at fixed $n$ via (6.80), and then send $n \to \infty$ with $r$ (hence $L$ and $\beta$) fixed. This gives $1/2 \le e^{L/2} \sqrt{\liminf_{K \to \infty} {\mathbb{P}}(E)}$ and therefore

$$
\liminf_{K \to \infty} {\mathbb{P}}(E) \ge \frac{e^{-L}}{4} \gt e^{-T}, \tag{6.84}
$$

using $L + \log 4 \lt T$.

For every sufficiently large $K$ in the counterexample sequence, (6.84) supplies a vertex $x \in X$ with at least $e^{-T} \lvert X \rvert$ partners $y \in X$ satisfying $(x, y) \in E$. Deleting the diagonal vertex $y = x$ leaves at least $e^{-T}\lvert X \rvert - 1 \ge \frac{1}{2} e^{-T} \lvert X \rvert$ partners by (6.63) (since $\lvert X \rvert \to \infty$ while $T$ is fixed). Partitioning these partners by the $r$ colors of the edges incident to $x$, some color $i \in [r]$ yields a nonempty subset $S \subseteq X \cap N_i(x)$ of size at least $e^{-T}\lvert X \rvert/(2r) \ge e^{-2T} \lvert X \rvert$, because $T = 10^7 r^2 s / 600 \gt 2s \ge \log(2r)$. Every $y \in S$ obeys $Z_i(x, y) \gt -1$, contradicting the extension bound established after (6.67). This contradiction proves (6.45) and completes the proof of Theorem 6.4. ∎

## 7. Obstructions in the scalar recursive model

In this section we establish two conditional obstructions for scalar recursive page estimates at the level of leading logarithmic coefficients as $k \to \infty$ for a fixed palette size $r \ge 2$. The first result, Theorem 7.6, shows that within a recursive scalar accounting model permitting changing active sets, pooled or integral tilts, and arbitrary finite-Gram-positive remainders, every valid diagonal rate satisfies $F(1,\dots,1) \ge r\log r - (2^{36}+2^{15})\log r$. The second result, Theorem 7.7, bounds the saving of a single projection from ordinary entropy pages at the balanced input $p_i = 1/r$ by $2^{48}/r^2$ whenever $r \ge 2^{36}$. Both proofs rely on dual families of finite Gram matrices. Both results constrain proof methods conforming to the specified scalar recursive accounting rules and yield no unconditional lower bound on Ramsey numbers. Throughout this section we use natural logarithms.

### 7.1. The scalar recursive model and preliminary estimates

We begin by specifying the state space, the generalized class of Gram price certificates, and the recursive accounting rules.

**Definition 7.1 (Scalar recursive model and generalized Gram certificates).** Fix an integer $r \ge 2$. Normalize clique targets by $k$, so that a state is a vector $x = (x_1,\dots,x_r) \in [0,1]^r$, where zero coordinates represent deleted colors. For each $x \in [0,1]^r$, define the surviving palette and total target mass by

$$
S_+(x) = \lbrace i \in \lbrace 1,\dots,r\rbrace : x_i \gt 0\rbrace , \qquad n(x) = \sum_{i \in S_+(x)} x_i. \tag{7.1}
$$

Whenever $n(x) \gt 0$, set, for each $i \in S_+(x)$,

$$
p_i = \frac{x_i}{n(x)}, \qquad \ell_i = \log\frac{1}{p_i}, \qquad E(x) = \sum_{i \in S_+(x)} x_i \ell_i, \tag{7.2}
$$

and set $E(0) = 0$. Under the convention $0\log 0 = 0$, the entropy function $E(x) = n(x)\log n(x) - \sum_{i \in S_+(x)} x_i \log x_i$ extends continuously to all of $[0,1]^r$.

Fix a state $x \in [0,1]^r$ with $\lvert S_+(x) \rvert \ge 2$, and write $p = (p_i)_{i \in S_+(x)}$; note that $0 \lt p_i \lt 1$ and $\ell_i \gt 0$ for every $i \in S_+(x)$. Recall from Lemma 2.1 that for $0 \lt p_a \lt 1$ and $t_a \in [-p_a/(1-p_a), 1]$, with $q_a = p_a + (1-p_a)t_a$,

$$
D(p_a, t_a) = q_a \log\frac{q_a}{p_a} + (1-q_a)\log\frac{1-q_a}{1-p_a}, \tag{7.3}
$$

with $0\log 0 = 0$. A *generalized Gram price certificate* at $p$ consists of:

- 1. a subset $I_{\mathrm{act}} \subseteq S_+(x)$ of active colors, column weights $J_i \gt 0$ for $i \in I_{\mathrm{act}}$ with $J_i = 0$ for $i \in S_+(x) \setminus I_{\mathrm{act}}$, and real pivot prices $(u_i)_{i \in S_+(x)}$;

- 2. a real constant $C$ and a measurable remainder function $P : {\mathbb{R}}^{I_{\mathrm{act}}} \to {\mathbb{R}}$ satisfying ${\mathbb{E}}[P(X)] \ge 0$ whenever $X = (G^{(a)}_{U,V})_{a \in I_{\mathrm{act}}}$ is formed from any finite family of positive semidefinite Gram matrices $(G^{(a)})_{a \in I_{\mathrm{act}}}$ on a common finite index set $\Omega$, evaluated at two independent uniform random indices $U, V \in \Omega$;

- 3. finite nonnegative exponential sums

  $$
  R_i(X) = \sum_{t} w_{i,t} e^{t \cdot X} \quad (i \in S_+(x)), \qquad B(X) = \sum_{t} b_t e^{t \cdot X} \tag{7.4}
  $$

   with nonnegative weights $w_{i,t}, b_t \ge 0$ over tilt vectors $t = (t_a)_{a \in I_{\mathrm{act}}}$ in the compact box $\prod_{a \in I_{\mathrm{act}}} [-p_a/(1-p_a), 1]$, where every tilt $t$ occurring in $R_i$ satisfies $t_i = 1$ whenever $i \in I_{\mathrm{act}}$ (and no coordinate restriction is imposed on tilts in $R_i$ for $i \in S_+(x) \setminus I_{\mathrm{act}}$ or in $B$).

Writing $K(t) = \sum_{a \in I_{\mathrm{act}}} J_a D(p_a, t_a)$ (with $K(t) = 0$ if $I_{\mathrm{act}} = \emptyset$), the certificate must satisfy the pointwise lower bound and strict fee inequality

$$
R_i(X) + B(X) \ge C + P(X) \quad (\forall\thinspace X \in {\mathbb{R}}^{I_{\mathrm{act}}},\enspace i \in S_+(x)), \qquad C \gt \sum_{i \in S_+(x),\thinspace t} w_{i,t} e^{K(t) - u_i} + \sum_{t} b_t e^{K(t)}. \tag{7.5}
$$

We denote by $\mathcal{C}_{B2}(p)$ the set of all generalized Gram price certificates at $p$, and by $\mathcal{C}_{\mathrm{multi}}(p)$ the set of polynomial price certificates satisfying (2.11) in Theorem 2.5 at $p$. One may also replace the finite sums in (7.4) by integrals $R_i(X) = \int e^{t \cdot X}\thinspace d\mu_i(t)$ and $B(X) = \int e^{t \cdot X}\thinspace d\nu(t)$ against nonnegative Borel measures $\mu_i, \nu$ on the compact tilt box $\prod_{a \in I_{\mathrm{act}}} [-p_a/(1-p_a), 1]$ (with $\mu_i$ supported on $\lbrace t_i = 1\rbrace$ when $i \in I_{\mathrm{act}}$) whose total fee $\sum_{i \in S_+(x)} \int e^{K(t) - u_i}\thinspace d\mu_i(t) + \int e^{K(t)}\thinspace d\nu(t)$ is strictly less than $C$.

A finite-valued lower semicontinuous function $F : [0,1]^r \to [0,\infty)$ belongs to the *scalar recursive model* if, at every state $x \in [0,1]^r$ with $\lvert S_+(x) \rvert \ge 2$, at least one of the following three rules holds:

- (R1) $F(x) \ge E(x)$;

- (R2) there exists $i \in S_+(x)$ such that

  $$
  \limsup_{s \downarrow 0} \frac{F(x) - F(x - s e_i)}{s} \ge \ell_i, \tag{7.6}
  $$

   where $e_i$ denotes the $i$-th standard basis vector of ${\mathbb{R}}^r$ and $0 \lt s \le x_i$;

- (R3) for every tolerance $\omega \gt 0$, there exists a generalized Gram price certificate in $\mathcal{C}_{B2}(p)$ at $p = p(x)$ such that

  $$
  \Bigl(1 + \sum_{i \in S_+(x)} J_i\Bigr)\bigl(F(x) + \omega\bigr) \ge \sup_{0 \le d_i \le x_i\enspace (i \in S_+(x))} \sum_{i \in S_+(x)} \bigl[u_i d_i + J_i F(x - d_i e_i)\bigr]. \tag{7.7}
  $$

Throughout this section, at any state $x \in [0,1]^r$, all color indices $i$ in Rules (R1)–(R3) and in (7.5)–(7.7) range over the surviving palette $S_+(x) = \lbrace i \in \lbrace 1,\dots,r\rbrace : x_i \gt 0\rbrace$, so that $0 \lt p_i \lt 1$ whenever $\lvert S_+(x) \rvert \ge 2$, and deleted colors with $x_i = 0$ carry no column weight $J_i$ and no response term.

We record several structural properties of Definition 7.1. First, any strategy that succeeds for all color-degree distributions must succeed in particular when the color-$i$ degree proportions equal $p_i = x_i / n(x)$. Moreover, by Lemma 2.1, whenever $0 \lt p'_a \le p_a \lt 1$ we have $[-p'_a/(1-p'_a), 1] \subseteq [-p_a/(1-p_a), 1]$ and $D(p_a, t_a) \le D(p'_a, t_a)$ for every $t_a \in [-p'_a/(1-p'_a), 1]$. Thus any price certificate valid at smaller thresholds $p'_a \le p_a$ remains valid at $p$. Second, rule (R2) captures a single-color neighborhood step: a vertex with color-$i$ degree fraction at most $p_i$ satisfies $\log\lvert N_i(v) \rvert \le \log N - \ell_i$, so verifying $\log N \le k F(x)$ from $\log\lvert N_i(v) \rvert \le k F(x - s e_i)$ requires $F(x) - F(x - s e_i) \ge s \ell_i - o(s)$ as $s \downarrow 0$. Third, the walk estimate (2.12) of Theorem 2.5, when applied by bounding every allowed count vector $(d_i)$ separately with page estimates $\widetilde{F}_i(x - d_i e_i) \ge F(x - d_i e_i)$ depending only on the own-color decrement $d_i$, implies (7.7) with $\omega = 0$. Allowing $\omega \gt 0$ accommodates infima over certificates whose parameters $(I_{\mathrm{act}}, J_i, u_i, R_i, B, C, P)$ vary freely with $(x, \omega)$ without assuming attainment. Fourth, requiring (7.7) only on the open box $\prod_{i \in S_+(x)} (0, x_i)$ automatically implies (7.7) on the closed box $\prod_{i \in S_+(x)} [0, x_i]$: the supremum separates across coordinates $i \in S_+(x)$, and for any endpoint $d_i^\ast \in \lbrace 0, x_i\rbrace$, choosing $d_i^{(m)} \in (0, x_i)$ with $d_i^{(m)} \to d_i^\ast$ yields, by lower semicontinuity of $F$ and $J_i \ge 0$,

$$
u_i d_i^\ast + J_i F(x - d_i^\ast e_i) \le \liminf_{m \to \infty} \bigl[u_i d_i^{(m)} + J_i F(x - d_i^{(m)} e_i)\bigr] \le \sup_{0 \lt d_i \lt x_i} \bigl[u_i d_i + J_i F(x - d_i e_i)\bigr].
$$

Likewise, the pointwise minimum of finitely many continuous (or lower semicontinuous) functions obeying Rules (R1)–(R3) remains lower semicontinuous and obeys Rules (R1)–(R3), since replacing a function by a smaller lower envelope at $x - s e_i$ or $x - d_i e_i$ can only strengthen (R2) and relax (7.7). Note also that allowing $[0,\infty]$-valued $F$ would not change Theorem 7.6, because any negative minimizer of $F - G$ satisfies $F(x) \lt G(x) \lt \infty$. Finally, for integral responses against nonnegative Borel measures $\mu_i, \nu$, the nonnegativity $K(t) \ge 0$ implies that finite fee forces $\mu_i$ and $\nu$ to be finite measures; since every dual test variable $X$ constructed in our proofs lives on a finite probability space, Tonelli's theorem exchanges expectation and integration with no further hypotheses.

We next show that $\mathcal{C}_{B2}(p)$ strictly contains both the simultaneous-column polynomial certificates of Theorem 2.5 and the one-column scalar tangent prices of Theorem 2.2.

**Proposition 7.2.** Let $x \in [0,1]^r$ satisfy $\lvert S_+(x) \rvert \ge 2$, and put $p = (p_i)_{i \in S_+(x)}$.

- (a) Every polynomial price certificate satisfying (2.11) at $p$ lies in $\mathcal{C}_{B2}(p)$, and the inclusion is strict: $\mathcal{C}_{\mathrm{multi}}(p) \subsetneq \mathcal{C}_{B2}(p)$.

- (b) Suppose $1 \in S_+(x)$, $0 \lt y, z \lt 1$, $J \gt 0$, and real prices $a$ and $(b_i)_{i \in S_+(x) \setminus \lbrace 1\rbrace }$ satisfy (2.4) of Theorem 2.2 at $p_1$ (with at least one of the two price inequalities strict):

  $$
  a \ge -\log p_1 + \frac{-\log(1-y) + y(1-z)/z}{J}, \qquad \sum_{i \in S_+(x) \setminus \lbrace 1\rbrace } e^{-b_i} \le y \exp\bigl((1-z)(1-y) - J D(p_1, z)\bigr). \tag{7.8}
  $$

   Then setting $I_{\mathrm{act}} = \lbrace 1\rbrace$, $J_1 = J$, $J_i = 0$ for $i \ne 1$, $u_1 = Ja$, and $u_i = b_i$ for $i \ne 1$ yields a certificate in $\mathcal{C}_{\mathrm{multi}}(p) \subsetneq \mathcal{C}_{B2}(p)$.

*Proof.* For part (a), let a certificate in $\mathcal{C}_{\mathrm{multi}}(p)$ have active set $I_{\mathrm{act}} \subseteq S_+(x)$ and remainder polynomial $P(X) = \sum_{\alpha} c_\alpha \prod_{a \in I_{\mathrm{act}}} X_a^{\alpha_a}$ with $c_\alpha \ge 0$ and $c_0 = 0$. Given any finite family of Gram matrices $G^{(a)}_{u,v} = \langle \phi_a(u), \phi_a(v) \rangle$ ($a \in I_{\mathrm{act}}$) on a common finite index set $\Omega$, each monomial $\prod_{a \in I_{\mathrm{act}}} (G^{(a)}_{u,v})^{\alpha_a}$ equals the inner product of the tensor-product vectors $\psi_\alpha(u) = \bigotimes_{a \in I_{\mathrm{act}}} \phi_a(u)^{\otimes \alpha_a}$ and $\psi_\alpha(v)$. Evaluating at independent uniform indices $U, V \in \Omega$ therefore gives

$$
{\mathbb{E}}\Bigl[\prod_{a \in I_{\mathrm{act}}} X_a^{\alpha_a}\Bigr] = \Bigl\lVert \frac{1}{\lvert \Omega \rvert} \sum_{u \in \Omega} \psi_\alpha(u) \Bigr\rVert^2 \ge 0.
$$

Summing over $\alpha$ with $c_\alpha \ge 0$ shows that ${\mathbb{E}}[P(X)] \ge 0$, so the certificate belongs to $\mathcal{C}_{B2}(p)$. To verify strict inclusion, choose a fixed color $a_0 \in S_+(x)$ and apply part (b) below (with $1$ relabeled as $a_0$ and sufficiently large prices $a, b_i$) to obtain a certificate $(R_i, B, C, P) \in \mathcal{C}_{\mathrm{multi}}(p)$ with $I_{\mathrm{act}} = \lbrace a_0\rbrace$. Let $\Delta \gt 0$ be its strict fee slack in (7.5), and pick $\delta \in (0, \Delta e^{-J_{a_0} \ell_{a_0}})$. Replacing $B(X)$ by $\widetilde{B}(X) = B(X) + \delta e^{X_{a_0}}$ (using the valid tilt $t_{a_0} = 1$, whose charge is $J_{a_0} \ell_{a_0}$) and $P(X)$ by $\widetilde{P}(X) = P(X) + \delta(e^{X_{a_0}} - 1)$ preserves (7.5), since $R_i(X) + \widetilde{B}(X) = R_i(X) + B(X) + \delta + \delta(e^{X_{a_0}} - 1) \gt C + \widetilde{P}(X)$ and the total fee increases by $\delta e^{J_{a_0} \ell_{a_0}} \lt \Delta$. For any finite Gram test, $X_{a_0}$ is bounded and ${\mathbb{E}}[X_{a_0}^m] \ge 0$ for every integer $m \ge 1$ by the tensor-product identity above, so ${\mathbb{E}}[\widetilde{P}(X)] = {\mathbb{E}}[P(X)] + \delta \sum_{m=1}^\infty {\mathbb{E}}[X_{a_0}^m]/m! \ge 0$. Since $\widetilde{P}$ is not a polynomial, this certificate lies in $\mathcal{C}_{B2}(p) \setminus \mathcal{C}_{\mathrm{multi}}(p)$.

For part (b), put $h^{-1} = 1 - y + y/z = 1 + y(1-z)/z \gt 1$, so $0 \lt h \lt 1$. Take $C = 1$, $P(X) = h X_1$, $B(X) = 0$, and define the responses

$$
R_1(X) = h e^{1/h - 1} e^{X_1}, \qquad R_i(X) = \frac{h}{z} e^{z/h - 1} e^{z X_1} \quad (i \in S_+(x) \setminus \lbrace 1\rbrace ).
$$

The linear polynomial $P(X) = h X_1$ has zero constant term and positive coefficient $h$, and the tilts $1$ and $z \in (0,1)$ lie in $[-p_1/(1-p_1), 1]$. By $e^w \ge 1 + w$, we have $R_1(X) = h e^{1/h - 1 + X_1} \ge h(1/h + X_1) = 1 + h X_1$ and $R_i(X) = (h/z) e^{z/h - 1 + z X_1} \ge (h/z)(z/h + z X_1) = 1 + h X_1$ for every $X_1 \in {\mathbb{R}}$. Using the identities $1/h - 1 = y(1-z)/z$, $z/h - 1 = -(1-z)(1-y)$, $K(1) = -J\log p_1$, and $K(z) = J D(p_1, z)$, we deduce from (7.8) that

$$
h e^{1/h - 1} e^{K(1) - J a} \le h(1-y), \qquad \sum_{i \in S_+(x) \setminus \lbrace 1\rbrace } \frac{h}{z} e^{z/h - 1} e^{K(z) - b_i} \le \frac{h y}{z},
$$

with at least one inequality strict. Summing gives a total fee strictly below $h(1 - y + y/z) = 1 = C$, which completes the proof. ∎

Even testing (7.5) at the zero matrix produces a necessary condition at every state and a universal ceiling below $1$ on a single ordinary-entropy projection for every $r \ge 2$.

**Proposition 7.3.** Let $x \in [0,1]^r$ satisfy $\lvert S_+(x) \rvert \ge 2$, and let a certificate in $\mathcal{C}_{B2}(p)$ at $p = p(x)$ be given. Set $v_i = u_i - J_i \ell_i$ for each $i \in S_+(x)$. Then the shifted prices satisfy

$$
\sum_{i \in S_+(x)} e^{-v_i} \lt 1, \tag{7.9}
$$

and in particular $v_i \gt 0$ for every $i \in S_+(x)$. Moreover, for every integer $r \ge 2$, at the balanced diagonal state $x = (1,\dots,1) \in [0,1]^r$ with $p_i = 1/r$ and total active column weight $S = \sum_{i=1}^r J_i$, a single projection with ordinary entropy pages obeys

$$
\frac{1}{1+S} \sup_{0 \le d_i \le 1} \sum_{i=1}^r \bigl[u_i d_i + J_i E(x - d_i e_i)\bigr] \gt r\log r - 1. \tag{7.10}
$$

*Proof.* Taking $1 \times 1$ zero Gram matrices gives $X = 0$ deterministically and hence $P(0) \ge 0$. By (7.5) at $X = 0$, we have $R_i(0) + B(0) \ge C + P(0) \ge C$ for every $i \in S_+(x)$. Since $D(p_a, t_a) \ge 0$ for all allowed tilts (Lemma 2.1), we have $K(t) \ge 0$ for every tilt $t$, so $B(0) = \sum_t b_t \le \sum_t b_t e^{K(t)}$ (and likewise $\int d\nu \le \int e^{K(t)}\thinspace d\nu$ for integral responses). The strict fee bound in (7.5) therefore implies $C \gt B(0)$, and hence $R_i(0) \ge C - B(0) \gt 0$.

For each $i \in S_+(x)$ and every tilt $t$ occurring in $R_i$, we have $K(t) \ge J_i \ell_i$: when $i \in I_{\mathrm{act}}$, the constraint $t_i = 1$ gives $K(t) \ge J_i D(p_i, 1) = J_i \ell_i$, while when $i \notin I_{\mathrm{act}}$, $J_i = 0$ gives $K(t) \ge 0 = J_i \ell_i$. Hence $K(t) - u_i \ge -v_i$ on every term of $R_i$. Substituting into the fee bound of (7.5) gives

$$
C - B(0) \gt \sum_{i \in S_+(x)} \sum_{t} w_{i,t} e^{K(t) - u_i} \ge \sum_{i \in S_+(x)} R_i(0) e^{-v_i} \ge (C - B(0)) \sum_{i \in S_+(x)} e^{-v_i},
$$

with the same inequality for Borel measure integrals. Dividing by $C - B(0) \gt 0$ proves (7.9), and $e^{-v_i} \lt 1$ gives $v_i \gt 0$.

Now let $r \ge 2$ and $x = (1,\dots,1)$, so that $S_+(x) = \lbrace 1,\dots,r\rbrace$, $p_i = 1/r \in (0,1)$, and $\ell_i = \log r$. By convexity of $t \mapsto e^{-t}$ applied to (7.9), we have $\exp(-r^{-1}\sum_{i=1}^r v_i) \le r^{-1}\sum_{i=1}^r e^{-v_i} \lt 1/r$, so $\sum_{i=1}^r v_i \gt r\log r$. Testing $d_i = 1$ for every $i \in \lbrace 1,\dots,r\rbrace$ in the supremum of (7.10), we compute

$$
E(x) - E(x - e_i) - \ell_i = r\log r - (r-1)\log(r-1) - \log r = (r-1)\log\frac{r}{r-1} \lt 1,
$$

using $\log(1 + u) \lt u$ at $u = 1/(r-1) \gt 0$. Since $u_i + J_i E(x - e_i) = v_i + J_i E(x) - J_i(E(x) - E(x - e_i) - \ell_i)$ and $E(x) = r\log r$, summing over $i$ and dividing by $1 + S$ yields

$$
\frac{1}{1+S}\sum_{i=1}^r \bigl[u_i + J_i E(x - e_i)\bigr] \gt r\log r - \frac{S}{1+S}(r-1)\log\frac{r}{r-1} \gt r\log r - 1,
$$

which establishes (7.10). ∎

Note that at $p = 1/r$ and $t = \theta/r$ for fixed $\theta \gt 0$, expanding $\log(1 - \theta/r)$ and $\log(1 + \theta - \theta/r)$ shows that $D(1/r, \theta/r) = [(1+\theta)\log(1+\theta) - \theta]/r + O_\theta(r^{-2})$. Nevertheless, (7.10) holds for every active subset, every pooling of tilts, and every choice of weights, and would remain valid even if every off-diagonal tilt incurred zero charge.

We next establish the moment generating function and divergence bounds that govern all coordinate tilts in both main theorems.

**Lemma 7.4.** The following estimates hold.

- (a) If a real random variable $X$ satisfies ${\mathbb{E}}[X] = 0$ and $\lvert X \rvert \le U$ almost surely for some $U \ge 0$, then for every $z \in {\mathbb{R}}$,

  $$
  {\mathbb{E}}[e^{z X}] \le \cosh(z U) \le e^{z^2 U^2 / 2}. \tag{7.11}
  $$

- (b) For every $p \in (0, 2^{-36}]$ and every tilt $t \in [-p/(1-p), 1]$, with $q = p + (1-p)t$,

  $$
  D(p,t) \ge \frac{t^2}{10^4 p} \quad \text{if } -\frac{p}{1-p} \le t \le e^6 p, \qquad D(p,t) \ge q\Bigl(\log\frac{q}{p} - 1\Bigr) \ge 5t \ge t \quad \text{if } e^6 p \lt t \le 1. \tag{7.12}
  $$

- (c) Let $p_i \in (0, 2^{-36}]$, $J_i \ge 0$, and let $X_i$ be a centered real random variable with $\lvert X_i \rvert \le U_i$ almost surely, where

  $$
  U_i \le J_i, \qquad U_i^2 \le \frac{J_i}{10^4 p_i}. \tag{7.13}
  $$

   Then for every allowed tilt $t \in [-p_i/(1-p_i), 1]$,

  $$
  {\mathbb{E}}[e^{2 t X_i}] \le e^{2 J_i D(p_i, t)}. \tag{7.14}
  $$

   The same bound (7.14) holds whenever $X_i = 0$ identically, for any $J_i \ge 0$ and any $t \in [-p_i/(1-p_i), 1]$.

*Proof.* For part (a), the case $U = 0$ is immediate. If $U \gt 0$, write $X = \frac{U+X}{2U}(U) + \frac{U-X}{2U}(-U)$. For any $z \in {\mathbb{R}}$ (positive, zero, or negative), convexity of $x \mapsto e^{z x}$ on $[-U, U]$ gives $e^{z X} \le \frac{U+X}{2U} e^{z U} + \frac{U-X}{2U} e^{-z U}$. Taking expectations and using ${\mathbb{E}}[X] = 0$ yields ${\mathbb{E}}[e^{z X}] \le \cosh(z U)$. Since $(2m)! \ge 2^m m!$ for every integer $m \ge 0$, termwise comparison of power series gives $\cosh(z U) = \sum_{m=0}^\infty (z U)^{2m}/(2m)! \le \sum_{m=0}^\infty (z^2 U^2 / 2)^m / m! = e^{z^2 U^2 / 2}$.

For part (b), write $\phi(q) = q\log(q/p) + (1-q)\log((1-q)/(1-p)) = D(p,t)$ for $q = p + (1-p)t \in [0,1]$. Note that $e = 1 + 1 + \sum_{m=2}^\infty 1/m! \lt 2 + \sum_{m=2}^\infty 2^{1-m} = 3$, so $1 + e^6 \lt 1 + 3^6 = 730$. Consequently $(1 + e^6)p \lt 730 \cdot 2^{-36} \lt 1$. First suppose $-p/(1-p) \le t \le e^6 p$, so that $q \in [0, (1+e^6)p] \subset [0, 1)$. On $(0,1)$, $\phi$ satisfies $\phi(p) = \phi'(p) = 0$ and $\phi''(u) = \frac{1}{u(1-u)}$. Every $u$ strictly between $p$ and $q$ (whether $0 \le q \lt p$ for negative tilts or $p \lt q \le (1+e^6)p$ for positive tilts) satisfies $0 \lt u \lt (1+e^6)p$ and $1 - u \lt 1$, whence $\phi''(u) \gt \frac{1}{(1+e^6)p}$. Integrating twice gives

$$
\phi(q) = \int_p^q (q - u)\phi''(u)\thinspace du \ge \frac{(q - p)^2}{2(1 + e^6)p},
$$

since $(q - u)\thinspace du \ge 0$ for both $q \gt p$ and $q \lt p$, with equality at $q = p$. By continuity of both sides at $q = 0$ (via $\lim_{u \downarrow 0} u\log u = 0$), the inequality holds at the negative-tilt endpoint $t = -p/(1-p)$ as well. Substituting $q - p = (1-p)t$ and using $1 - p \ge 1/2$ together with $8(1 + e^6) \lt 8(1 + 3^6) = 5840 \lt 10^4$, we obtain $D(p,t) \ge \frac{(1-p)^2 t^2}{2(1+e^6)p} \ge \frac{t^2}{10^4 p}$.

Next suppose $e^6 p \lt t \le 1$. Then $q = t + p(1-t) \ge t \gt e^6 p$. If $q \lt 1$, applying $a\log a \ge a - 1$ to $a = (1-q)/(1-p) \gt 0$ yields $(1-q)\log((1-q)/(1-p)) \ge (1-p)(a-1) = p - q$; if $q = 1$, then $0 \ge p - 1$ holds directly. Therefore

$$
D(p,t) \ge q\log\frac{q}{p} + p - q \gt q\Bigl(\log\frac{q}{p} - 1\Bigr) \gt 5q \ge 5t \ge t,
$$

because $\log(q/p) \gt 6$.

For part (c), if $-p_i/(1-p_i) \le t \le e^6 p_i$, applying part (a) with $z = 2t$, the second bound in (7.13), and the first bound in (7.12) yields

$$
{\mathbb{E}}[e^{2 t X_i}] \le e^{2 t^2 U_i^2} \le e^{2 J_i t^2 / (10^4 p_i)} \le e^{2 J_i D(p_i, t)},
$$

including at $t = 0$, where both sides equal $1$ (matching the Jensen limit ${\mathbb{E}}[e^{2t X_i}] \ge e^{2t{\mathbb{E}}[X_i]} = 1$). If $e^6 p_i \lt t \le 1$, then $t \gt 0$ and $X_i \le U_i \le J_i$, so the second bound in (7.12) gives

$$
{\mathbb{E}}[e^{2 t X_i}] \le e^{2 t U_i} \le e^{2 J_i t} \le e^{2 J_i D(p_i, t)}.
$$

Finally, if $X_i = 0$ identically, then ${\mathbb{E}}[e^{2t X_i}] = 1 \le e^{2 J_i D(p_i, t)}$ since $D(p_i, t) \ge 0$ by Lemma 2.1. ∎

Before proving the two main obstructions, we record the elementary monotonicity and endpoint inequalities for the parameters $N_0 = 2^{36}$ and $c = 2^{14}$. Since $e \lt 3 \lt 4 = 2^2$ and $e^{3/4} \gt 1 + 3/4 + (3/4)^2/2 = 65/32 \gt 2$, we have $1/2 \lt \log 2 \lt 3/4$, and therefore

$$
18 \lt \log N_0 = 36\log 2 \lt 27. \tag{7.15}
$$

For any positive constants $a, b \gt 0$, the derivative of $z \mapsto e^{a z}/z^b$ equals $e^{a z}(a z - b)/z^{b+1} \gt 0$ for all $z \gt b/a$. Every asymptotic comparison in the proofs below has $b/a \le 4 \lt 18 \lt \log N_0$ and therefore reduces monotonically to an exact finite check at $N_0 = 2^{36}$ using (7.15). All of these finite integer and rational inequalities are elementary and are also certified independently by a finite exact computation described in Section 8:

$$
\begin{gathered} N_0 \gt 8, \qquad 1 + 18 + \frac{8}{N_0^2} \le 54, \qquad (c-2)\cdot 27 \lt N_0, \qquad \frac{c-2}{2} - 4 \gt 1000, \\ 1000 \cdot 27 \lt N_0, \qquad 2^9 \gt 17 \cdot 27 \gt 4, \qquad 80000 \cdot 27 \lt 2^{27}, \qquad 8(1 + 3^6) \lt 10^4, \\ 144 \cdot 27^2 \lt N_0, \qquad 144 + \frac{64}{18 N_0} \lt 200, \qquad \frac{3}{32} - \frac{1}{36} \ge \frac{1}{16}, \\ 2^{18} \ge 256, \qquad c + 1 + N_0 \le 3 N_0, \qquad c \ge 24 \cdot 256, \end{gathered} \tag{7.16}
$$

together with the additional endpoint inequalities used in Theorem 7.7,

$$
\begin{gathered} 2^{48} = 2^{34} c, \qquad \sqrt{N_0} = 2^{18} \ge 4, \qquad 5^2 \gt 18, \qquad \frac{3}{2 N_0} + \frac{5}{2^{24}} \lt \frac{1}{512}, \\ \frac{3}{2\sqrt{N_0}} + \frac{5}{2^{17}} \lt 1, \qquad 192 \cdot 27^2 \lt \sqrt{N_0}, \qquad \frac{4 \cdot 27}{N_0} \lt \frac{1}{2}, \\ 320000 \cdot 4 \cdot 27 \lt 2^{26}, \qquad 4 \cdot 2^{26} \lt 2^{48}, \qquad N_0^2 \gt 2^{29} \cdot 27^2, \\ 2^{26}\Bigl(\frac{27}{2^{34} N_0} + \frac{27^3}{N_0^2}\Bigr) \lt \frac{1}{4}, \qquad 2^{48} N_0 \gt 8, \qquad N_0^4 \gt 8. \end{gathered} \tag{7.17}
$$

### 7.2. The recursive obstruction

To avoid duplication between Theorem 7.6 and the large-weight branch of Theorem 7.7, we isolate the dual finite Gram contradiction as a self-contained lemma valid for all $n \ge N_0$ inclusive.

**Lemma 7.5.** Set $N_0 = 2^{36}$ and $c = 2^{14}$. Let $x \in [0,1]^r$ satisfy $n := n(x) \ge N_0$ (so $\lvert S_+(x) \rvert \ge 2$, $p_i = x_i/n \le 1/n$, and $\ell_i = \log(1/p_i) \ge L := \log n \gt 18$ for all $i \in S_+(x)$). Suppose there exist a generalized Gram price certificate in $\mathcal{C}_{B2}(p)$ at $p = p(x)$ and nonnegative real numbers $(A_i)_{i \in S_+(x)}$ obeying the following three conditions, where $v_i = u_i - J_i \ell_i$ and $b_i = (v_i - A_i)_+$:

- (i) the averaged excess inequality

  $$
  \sum_{i \in S_+(x)} p_i A_i \lt \sum_{i \in S_+(x)} p_i \ell_i - \frac{c L}{n}; \tag{7.18}
  $$

- (ii) for every $i \in S_+(x)$,

  $$
  b_i \le \min\bigl(J_i,\thinspace 2\sqrt{J_i A_i}\bigr); \tag{7.19}
  $$

- (iii) letting $I = \lbrace i \in S_+(x) : A_i \le \ell_i + L/2\rbrace$ (which is nonempty by (i)), $\lambda = \min_{i \in I} \ell_i$, and choosing a near index $j \in I$ minimizing $v_i$ over $\lbrace i \in I : \ell_i \le 2\lambda\rbrace$, if $v_j \ge e^{\lambda/2}$ then $2 v_j \le n \lambda / 256$.

Then no such certificate and numbers $(A_i)_{i \in S_+(x)}$ can exist.

*Proof.* Assume for contradiction that such a certificate and numbers $(A_i)_{i \in S_+(x)}$ exist. We construct a finite Gram test vector $X$ on a finite probability space (with $X_i = 0$ for inactive colors) and random allocations $H_i \ge 0$ satisfying $\sum_{i \in S_+(x)} H_i = 1$ such that

$$
\begin{aligned} {\mathbb{E}}[e^{t \cdot X}] &\le e^{K(t)} &&\text{(for every allowed tilt } t\text{)}, \\ {\mathbb{E}}[H_i e^{t \cdot X}] &\le e^{K(t) - u_i} &&\text{(for each } i \in S_+(x) \text{ and tilt } t \text{ of } R_i\text{)}. \end{aligned} \tag{7.20}
$$

Once (7.20) is verified, multiplying each pointwise inequality $R_i(X) + B(X) \ge C + P(X)$ of (7.5) by $H_i$, summing over $i \in S_+(x)$ (using $\sum_{i \in S_+(x)} H_i = 1$), and taking expectations yields

$$
C \le C + {\mathbb{E}}[P(X)] \le \sum_{i \in S_+(x),\thinspace t} w_{i,t} {\mathbb{E}}[H_i e^{t \cdot X}] + \sum_{t} b_t {\mathbb{E}}[e^{t \cdot X}] \le \sum_{i \in S_+(x),\thinspace t} w_{i,t} e^{K(t) - u_i} + \sum_{t} b_t e^{K(t)} \lt C,
$$

a contradiction. (The same chain holds verbatim for mixed or pooled tilts and for nonnegative Borel measure integrals by Tonelli's theorem on the finite probability space.)

We begin by defining share weights on $I = \lbrace i \in S_+(x) : A_i \le \ell_i + L/2\rbrace$: for every $i \in S_+(x)$, set

$$
w_i^\ast = p_i(1 + \ell_i - A_i)_+, \qquad \eta_i = p_i\Bigl(1 + \frac{(\ell_i - A_i)_+}{L}\Bigr).
$$

For $i \notin I$, we have $1 + \ell_i - A_i \lt 1 - L/2 \lt 1 - 9 \lt 0$, so $w_i^\ast = 0$. Therefore, by (7.18),

$$
\sum_{i \in I} w_i^\ast = \sum_{i \in S_+(x)} p_i(1 + \ell_i - A_i)_+ \ge 1 + \sum_{i \in S_+(x)} p_i(\ell_i - A_i) \gt 1 + \frac{c L}{n}.
$$

Similarly, (7.18) gives $\sum_{i \in I} p_i(\ell_i - A_i)_+ \ge \sum_{i \in I} p_i(\ell_i - A_i) \gt \sum_{i \notin I} p_i(A_i - \ell_i) \ge \frac{L}{2}\bigl(1 - \sum_{i \in I} p_i\bigr)$, whence

$$
\sum_{i \in I} \eta_i \ge \sum_{i \in I} p_i + \frac{1}{2}\Bigl(1 - \sum_{i \in I} p_i\Bigr) = \frac{1}{2} + \frac{1}{2}\sum_{i \in I} p_i \ge \frac{1}{2}.
$$

In particular $I$ is nonempty, so $\lambda = \min_{i \in I} \ell_i \ge L \gt 18$ exists, and the near subset $\lbrace i \in I : \ell_i \le 2\lambda\rbrace$ is nonempty.

Next we bound $w_i^\ast$ and $\eta_i$ pointwise for $i \in I$. Since $A_i \ge 0$, $p_i = e^{-\ell_i}$, and the functions $s \mapsto e^{-s}(1 + s)$ and $s \mapsto e^{-s}(1 + s/L)$ decrease for $s \ge L$, we have $w_i^\ast \le (1 + L)/n$ and $\eta_i \le 2/n$. Using $1 + u \le e^u$ gives $w_i^\ast \le e^{-\ell_i} e^{\ell_i - A_i} = e^{-A_i}$. For $\eta_i$, if $\ell_i \le A_i \le \ell_i + L/2$ then $\eta_i = e^{-\ell_i} \le e^{L/2 - A_i} = \sqrt{n}\thinspace e^{-A_i}$, while if $\ell_i \gt A_i$ then $\eta_i \le e^{-\ell_i}(1 + \ell_i - A_i) \le e^{-A_i} \le \sqrt{n}\thinspace e^{-A_i}$. Summarizing, for all $i \in I$,

$$
w_i^\ast \le \frac{1 + L}{n}, \qquad \eta_i \le \frac{2}{n}, \qquad w_i^\ast \le e^{-A_i}, \qquad \eta_i \le \sqrt{n}\thinspace e^{-A_i}.
$$

Let $j \in I$ be the reserved near index minimizing $v_i$ on $\lbrace i \in I : \ell_i \le 2\lambda\rbrace$, and put $I' = I \setminus \lbrace j\rbrace$, $W = \sum_{i \in I'} w_i^\ast$, and $Q = \sum_{i \in I'} \eta_i$. Using $L \gt 18 \gt 1$ and $n \ge N_0 \gt 8$ from (7.16), we obtain

$$
W \gt 1 + \frac{c L}{n} - \frac{1 + L}{n} \gt 1 + \frac{(c - 2)L}{n}, \qquad Q \ge \frac{1}{2} - \frac{2}{n} \ge \frac{1}{4}.
$$

In particular $I'$ is nonempty. Set $\varepsilon = n^{-2}$ and define probabilities on $I'$ by

$$
\pi_i = (1 - \varepsilon)\frac{w_i^\ast }{W} + \varepsilon \frac{\eta_i}{Q} \qquad (i \in I').
$$

Every $\pi_i$ is positive and $\sum_{i \in I'} \pi_i = 1$. We claim that for every $i \in I'$,

$$
\max_{i \in I'} \pi_i \le \frac{3L}{n} =: M, \qquad \pi_i \le e^{-A_i}\Bigl(1 - \frac{1000 L}{n}\Bigr). \tag{7.21}
$$

For the first bound of (7.21), $W \gt 1$ and $Q \ge 1/4$ give $\pi_i \le (1 + L)/n + 8/n^3 \le 3L/n$, since $2L - 1 - 8/n^2$ increases in $n$ and $1 + 18 + 8/N_0^2 \le 54$ by (7.16). For the second bound, set $a = (c - 2)L/n$. Since $L/n$ decreases for $L \gt 1$ and $(c-2)\cdot 27 \lt N_0$ by (7.16), we have $a \lt 1$, whence $(1 + a)^{-1} \le 1 - a/2$. Using $w_i^\ast \le e^{-A_i}$, $\eta_i \le \sqrt{n}\thinspace e^{-A_i}$, and $\varepsilon/Q \le 4 n^{-2}$, we obtain

$$
\pi_i e^{A_i} \le \frac{1}{1 + a} + \frac{4}{n^{3/2}} \le 1 - \frac{c - 2}{2}\frac{L}{n} + \frac{4L}{n} \le 1 - \frac{1000 L}{n},
$$

because $n^{-3/2} \lt L/n$ and $(c-2)/2 - 4 \gt 1000$ by (7.16); note also that $1000 L/n \lt 1000 \cdot 27 / N_0 \lt 1$.

We now construct the finite Gram family. Call $i \in I'$ near if $\ell_i \le 2\lambda$ and far if $\ell_i \gt 2\lambda$. For each $i \in I'$, choose an integer alphabet size $m_i$ by setting $m_i = \lceil e^{\lambda/8} \rceil$ whenever $v_j \ge e^{\lambda/2}$ and $i \in I'$ is near, and setting $m_i = 2$ otherwise. In all cases $m_i \ge 2$, $s_i := 1/m_i \le 1/2$, and $m_i - 1 \lt e^{\lambda/8} \le e^{\ell_i/8}$. Form the finite product set $\Omega = \prod_{i \in I'} \lbrace 1,\dots,m_i\rbrace$. For each word $\omega = (\omega_k)_{k \in I'} \in \Omega$ and each $i \in S_+(x)$, assign the vector

$$
\phi_i(\omega) = \begin{cases} \sqrt{b_i m_i}\bigl(e_{\omega_i} - m_i^{-1}\mathbf{1}_{m_i}\bigr) \in {\mathbb{R}}^{m_i} & \text{if } i \in I', \\ 0 \in {\mathbb{R}} & \text{if } i \notin I', \end{cases}
$$

where $\mathbf{1}_{m_i} = (1,\dots,1) \in {\mathbb{R}}^{m_i}$. Let $\omega, \omega'$ be independent uniform elements of $\Omega$, and set $Z_i = {\mathbf{1}}_{\lbrace \omega_i = \omega'_i\rbrace }$ for $i \in I'$. Then the variables $(Z_i)_{i \in I'}$ are independent Bernoulli random variables with ${\mathbb{P}}(Z_i = 1) = s_i \le 1/2$, and the Gram inner products $X_i = \langle \phi_i(\omega), \phi_i(\omega') \rangle$ equal

$$
X_i = b_i(m_i Z_i - 1) \quad (i \in I'), \qquad X_i = 0 \quad (i \in S_+(x) \setminus I').
$$

By (7.19), $b_i = 0$ for every inactive color ($J_i = 0$), so $X_i = 0$ for inactive colors as well, and $X$ is a finite Gram test for (7.5) with ${\mathbb{E}}[P(X)] \ge 0$.

For each $i \in I'$, set $U_i = b_i(m_i - 1)$. We verify that

$$
\lvert X_i \rvert \le U_i \le J_i, \qquad U_i^2 \le \frac{J_i}{10^4 p_i}. \tag{7.22}
$$

Since $X_i \in \lbrace -b_i, b_i(m_i - 1)\rbrace$ and $m_i - 1 \ge 1$, we have $\lvert X_i \rvert \le U_i$. If $m_i = 2$, then $U_i = b_i \le J_i$ by (7.19). Otherwise $v_j \ge e^{\lambda/2}$ and $i \in I'$ is near, so $A_i \le \ell_i + L/2 \le 2\ell_i \le 4\lambda$ and $v_i \ge v_j \ge e^{\lambda/2}$ by minimality of $v_j$. Using (7.19), $J_i \ge v_i - A_i \ge e^{\lambda/2} - 4\lambda$. Since $e^{z/4}/z$ increases for $z \gt 4$ and $2^9 \gt 17 \cdot 27 \gt 4$ by (7.16), we have $e^{\lambda/4} \ge 17\lambda$ and $e^{\lambda/4} \ge 4$ for all $\lambda \ge \log N_0$. Hence $e^{\lambda/2} - 16\lambda e^{\lambda/4} = e^{\lambda/4}(e^{\lambda/4} - 16\lambda) \ge 4\lambda$, which gives $J_i \ge 16\lambda e^{\lambda/4}$. Applying (7.19) again yields $b_i \le 2\sqrt{J_i A_i} \le 4\sqrt{J_i \lambda}$, and since $m_i - 1 \lt e^{\lambda/8}$ we obtain

$$
U_i = b_i(m_i - 1) \le 4\sqrt{J_i \lambda}\thinspace e^{\lambda/8} = \sqrt{16\lambda e^{\lambda/4} J_i} \le J_i.
$$

For the quadratic bound of (7.22), in both cases $m_i - 1 \le e^{\ell_i/8}$ and $A_i \le 2\ell_i$, so (7.19) yields $U_i^2 \le 4 J_i A_i e^{\ell_i/4} \le 8 J_i \ell_i e^{\ell_i/4}$. Since $e^{3z/4}/z$ increases for $z \gt 4/3$ and $80000 \cdot 27 \lt 2^{27}$ by (7.16), we have $80000 \ell_i e^{-3\ell_i/4} \le 1$, so $U_i^2 \le J_i e^{\ell_i}/10^4 = J_i/(10^4 p_i)$.

Since ${\mathbb{E}}[X_i] = b_i(m_i s_i - 1) = 0$ and $p_i \le 1/n \le 2^{-36}$, Lemma 7.4(c) yields (7.14) for every $i \in S_+(x)$ and every allowed tilt $t_i$. By independence of the coordinates $(X_a)$ and the Cauchy–Schwarz inequality ${\mathbb{E}}[e^{t_a X_a}] \le ({\mathbb{E}}[e^{2 t_a X_a}])^{1/2}$, we obtain the unrestricted moment bound ${\mathbb{E}}[e^{t \cdot X}] \le \prod_{a \in I_{\mathrm{act}}} e^{J_a D(p_a, t_a)} = e^{K(t)}$ in (7.20).

We next define the random allocations $(H_i)_{i \in S_+(x)}$ and verify (7.20) for $i \in I'$. Put

$$
Y_i = \frac{1 - Z_i}{1 - s_i} \quad (i \in I'), \qquad T = \sum_{i \in I'} \pi_i Y_i, \qquad \mathcal{F} = \lbrace T \lt \varepsilon / 8\rbrace .
$$

Then $Y_i \in \lbrace 0, 1/(1-s_i)\rbrace \subseteq [0, 2]$, ${\mathbb{E}}[Y_i] = 1$, $\mathop{\mathrm{Var}}\nolimits (Y_i) = s_i/(1-s_i) \le 1$, and $1 - Y_i \in [-s_i/(1-s_i), 1] \subseteq [-1, 1]$ since $s_i \le 1/2$. Consequently ${\mathbb{E}}[T] = 1$ and $\mathop{\mathrm{Var}}\nolimits (T) \le \sum_{i \in I'} \pi_i^2 \le M \sum_{i \in I'} \pi_i = M$. Define $H_i = {\mathbf{1}}_{\mathcal{F}^c} \pi_i Y_i / T$ for $i \in I'$, $H_j = {\mathbf{1}}_{\mathcal{F}}$, and $H_i = 0$ for $i \in S_+(x) \setminus (I' \cup \lbrace j\rbrace )$; then $H_i \ge 0$ and $\sum_{i \in S_+(x)} H_i = 1$.

Set $f(T) = \max(T, \varepsilon/8)^{-2}$. Because $\pi_i(1 - Y_i)$ is centered and bounded in absolute value by $\pi_i$, Lemma 7.4(a) and independence give $\log {\mathbb{E}}[e^{a(1-T)}] \le \frac{a^2}{2}\sum_{i \in I'} \pi_i^2 \le a^2 M / 2$ for every $a \gt 0$. Applying Markov's inequality at $a = 1/(2M)$ yields

$$
{\mathbb{P}}(T \lt 1/2) \le e^{-a/2 + a^2 M / 2} = e^{-1/(8M)} = e^{-n/(24 L)} \le n^{-6},
$$

because $e^L / L^2$ increases for $L \gt 2$ and $144 \cdot 27^2 \lt N_0$ by (7.16), so $n \ge 144 L^2$. On $\lbrace T \ge 1/2\rbrace$ we have $f(T) = T^{-2}$ (since $\varepsilon/8 \lt 1/2$) with second derivative $6/T^4 \le 6 \cdot 2^4 = 96$, so Taylor's theorem around $T = 1$ yields $f(T) \le q(T) := 1 - 2(T - 1) + 48(T - 1)^2$. Since $q(T) = 48(T - 1 - 1/48)^2 + 47/48 \gt 0$ for all $T \in {\mathbb{R}}$, while $f(T) \le (\varepsilon/8)^{-2} = 64 n^4$ everywhere, we have $f(T) \le q(T) + 64 n^4 {\mathbf{1}}_{\lbrace T \lt 1/2\rbrace }$ globally. Taking expectations and using $144 + 64/(18 N_0) \lt 200$ from (7.16) gives

$$
{\mathbb{E}}[f(T)] \le 1 + 48\mathop{\mathrm{Var}}\nolimits (T) + 64 n^4 \cdot n^{-6} \le 1 + 48 M + \frac{64}{n^2} = 1 + \Bigl(144 + \frac{64}{n L}\Bigr)\frac{L}{n} \le 1 + \frac{200 L}{n}.
$$

For any $i \in I'$, conditioning on $\lbrace Z_i = 0\rbrace$ (which has probability $1 - s_i \ge 1/2$) fixes $Y_i$ at its maximum value $1/(1 - s_i)$ while leaving $(Y_a)_{a \in I' \setminus \lbrace i\rbrace }$ independent with their unconditional laws. Since $f$ is nonincreasing, it follows that ${\mathbb{E}}[f(T) \mid Z_i = 0] \le {\mathbb{E}}[f(T)]$.

Now fix $i \in I'$ and a tilt vector $t$ of response $R_i$ (taking $t_a = 0$ for inactive $a$). On $\lbrace Z_i = 0\rbrace$ we have $t_i X_i = -b_i$: if $i$ is active then $t_i = 1$ and $X_i = -b_i$, while if $i$ is inactive then $b_i = 0$ and $X_i = 0$. Since $H_i \le \pi_i Y_i \sqrt{f(T)} = \pi_i \frac{{\mathbf{1}}_{\lbrace Z_i = 0\rbrace }}{1 - s_i}\sqrt{f(T)}$, the factor $1/(1 - s_i)$ cancels ${\mathbb{P}}(Z_i = 0) = 1 - s_i$. Applying Cauchy–Schwarz under $\lbrace Z_i = 0\rbrace$, independence of $(X_a)_{a \ne i}$ from $Z_i$ and from each other, and (7.14) yields

$$
{\mathbb{E}}[H_i e^{t \cdot X}] \le \pi_i e^{-b_i} \sqrt{{\mathbb{E}}[f(T) \mid Z_i = 0]} \prod_{a \ne i} \bigl({\mathbb{E}}[e^{2 t_a X_a}]\bigr)^{1/2} \le \pi_i e^{-b_i} \sqrt{1 + \frac{200 L}{n}} \exp\Bigl(\sum_{a \ne i} J_a D(p_a, t_a)\Bigr).
$$

For $x_0 = L/n \in (0, 10^{-3})$, we have $(1 - 1000 x_0)\sqrt{1 + 200 x_0} \le e^{-1000 x_0} e^{100 x_0} = e^{-900 x_0} \lt 1$. Combining this with (7.21), $\sum_{a \ne i} J_a D(p_a, t_a) = K(t) - J_i \ell_i$, and $A_i + b_i = A_i + (v_i - A_i)_+ \ge v_i = u_i - J_i \ell_i$ proves ${\mathbb{E}}[H_i e^{t \cdot X}] \le e^{K(t) - u_i}$.

Finally, we verify (7.20) for the reserve index $j$ (the bound holds trivially for $i \notin I' \cup \lbrace j\rbrace$, where $H_i = 0$). Since $j \notin I'$, we have $X_j = 0$ and $H_j = {\mathbf{1}}_{\mathcal{F}}$. By Cauchy–Schwarz and (7.14) on $a \ne j$,

$$
{\mathbb{E}}[H_j e^{t \cdot X}] \le \sqrt{{\mathbb{P}}(\mathcal{F})}\thinspace e^{K(t) - J_j \ell_j},
$$

so it suffices to show that ${\mathbb{P}}(\mathcal{F}) \le e^{-2 v_j}$. On $\mathcal{F} = \lbrace T \lt \varepsilon/8\rbrace$, since $\pi_i \ge \varepsilon \eta_i / Q$ and $Y_i \ge 1 - Z_i$, we have $\sum_{i \in I'} \eta_i(1 - Z_i) \le \sum_{i \in I'} \eta_i Y_i \lt Q/8$. Partition $I' = I'_{\mathrm{near}} \sqcup I'_{\mathrm{far}}$ into its near and far subsets, and let $I'_\ast$ be the subset with larger $\eta$-weight $V = \sum_{i \in I'_\ast } \eta_i \ge Q/2 \ge 1/8$ (if either $I'_{\mathrm{near}}$ or $I'_{\mathrm{far}}$ is empty, $I'_\ast$ is automatically the other with $V = Q \ge 1/4$). On $\mathcal{F}$, we have

$$
\sum_{i \in I'_\ast } \eta_i Z_i = V - \sum_{i \in I'_\ast } \eta_i(1 - Z_i) \gt V - \frac{Q}{8} \ge \frac{3V}{4}.
$$

Every index $i \in I'_\ast$ shares a common success probability $s$ (either $1/2$ or $1/\lceil e^{\lambda/8} \rceil$). Let $h \gt 0$ satisfy $\eta_i \le h$ for all $i \in I'_\ast$, and write $y_i = \eta_i / h \in [0, 1]$. For any $a \gt 0$, the function $\psi(y) = \log(1 - s + s e^{a y})$ satisfies $\psi(0) = 0$ and $\psi''(y) = a^2 s(1-s) e^{a y}/(1 - s + s e^{a y})^2 \ge 0$, so convexity yields $\psi(y_i) \le y_i \psi(1)$. Applying Markov's inequality to $\exp\bigl((a/h)\sum_{i \in I'_\ast } \eta_i Z_i\bigr)$ and multiplying over the independent variables $(Z_i)_{i \in I'_\ast }$ gives

$$
{\mathbb{P}}(\mathcal{F}) \le \exp\Bigl[-\frac{V}{h}\Bigl(\frac{3a}{4} - \log(1 - s + s e^a)\Bigr)\Bigr]. \tag{7.23}
$$

Because $z \mapsto e^{-z}(1 + z/L)$ decreases for $z \ge 0$ and $\lambda \ge L$, we have $\eta_i \le e^{-\lambda}(1 + \lambda/L) \le 2\lambda e^{-\lambda}/L$ on all of $I'$, and $\eta_i \le e^{-2\lambda}(1 + 2\lambda/L) \le 4\lambda e^{-2\lambda}/L$ on $I'_{\mathrm{far}}$.

If $v_j \lt e^{\lambda/2}$, then $s = 1/2$ on all of $I'$. Taking $a = 1$ and $h = 2\lambda e^{-\lambda}/L$ in (7.23), we note that $\log((1 + e)/2) = 1/2 + \log\cosh(1/2) \le 1/2 + 1/8$ by (7.11), so the parenthesis in (7.23) is at least $3/4 - 5/8 = 1/8$. The magnitude of the negative exponent is therefore at least

$$
\frac{1/8}{2\lambda e^{-\lambda}/L}\cdot \frac{1}{8} = \frac{L e^{\lambda}}{128 \lambda} = 2 e^{\lambda/2} \cdot \frac{L e^{\lambda/2}}{256 \lambda} \ge 2 e^{\lambda/2} \cdot \frac{e^{L/2}}{256} \ge 2 e^{\lambda/2} \gt 2 v_j,
$$

using the increase of $e^{z/2}/z$ for $z \ge L \gt 2$ and $e^{L/2} = \sqrt{n} \ge 2^{18} \ge 256$ from (7.16).

If $v_j \ge e^{\lambda/2}$ and $I'_\ast = I'_{\mathrm{near}}$, then $s = 1/\lceil e^{\lambda/8} \rceil \le e^{-\lambda/8}$. Taking $a = \lambda/8$ and $h = 2\lambda e^{-\lambda}/L$, we have $1 - s + s e^a \lt 2$, so the parenthesis in (7.23) is at least $3\lambda/32 - \log 2 = \lambda(3/32 - (\log 2)/\lambda) \ge \lambda(3/32 - 1/36) \ge \lambda/16$ by $\lambda \ge 36\log 2$ and (7.16). The negative exponent magnitude is at least $\frac{1/8}{2\lambda e^{-\lambda}/L}\cdot \frac{\lambda}{16} = \frac{L e^{\lambda}}{256}$.

If $v_j \ge e^{\lambda/2}$ and $I'_\ast = I'_{\mathrm{far}}$, then $s = 1/2$. Taking $a = 1$ and $h = 4\lambda e^{-2\lambda}/L$ gives negative exponent magnitude at least $\frac{1/8}{4\lambda e^{-2\lambda}/L}\cdot \frac{1}{8} = \frac{L e^{2\lambda}}{256 \lambda} \ge \frac{L e^{\lambda}}{256}$ (since $e^\lambda \gt \lambda$).

In both subcases of $v_j \ge e^{\lambda/2}$, the increase of $e^z/z$ for $z \ge L \gt 1$ yields $\frac{L e^\lambda}{256} \ge \frac{n \lambda}{256} \ge 2 v_j$ by hypothesis (iii). Thus ${\mathbb{P}}(\mathcal{F}) \le e^{-2 v_j}$ in all cases, establishing (7.20) and completing the contradiction. ∎

We now deduce the global recursive obstruction for the model of Definition 7.1.

**Theorem 7.6.** Let $r \ge 2$, and set $N_0 = 2^{36}$ and $c = 2^{14}$. Every function $F : [0,1]^r \to [0,\infty)$ in the scalar recursive model of Definition 7.1 satisfies

$$
F(x) \ge G(x) := E(x) - N_0 \log r - c \log\bigl(1 + n(x)\bigr) \qquad (\forall\thinspace x \in [0,1]^r). \tag{7.24}
$$

In particular,

$$
F(1,\dots,1) \ge r\log r - (N_0 + 2c)\log r = r\log r - (2^{36} + 2^{15})\log r. \tag{7.25}
$$

*Proof.* Suppose for contradiction that $F(y) \lt G(y)$ for some $y \in [0,1]^r$. Because $F$ is lower semicontinuous and $G$ is continuous on the compact cube $[0,1]^r$, the difference $F - G$ attains a global negative minimum at some point $x \in [0,1]^r$. Put $n = n(x)$. By concavity of the logarithm, $E(x) = n\sum_{i \in S_+(x)} p_i \log(1/p_i) \le n\log\lvert S_+(x) \rvert \le n\log r$. Since $F(x) \ge 0$, we obtain

$$
0 \le F(x) \lt G(x) \lt E(x) - N_0 \log r \le (n - N_0)\log r,
$$

which forces $n \gt N_0 = 2^{36}$. Because $x_i \le 1$ for every $i$, we have $\lvert S_+(x) \rvert \ge n \gt N_0 \ge 2$, $r \gt N_0$, $n - x_i \gt 0$, $L := \log n \gt \log N_0 \gt 18$, and $\ell_i = \log(n/x_i) \ge L$ for all $i \in S_+(x)$. Define $\delta = c/(1 + n)$, and observe that $0 \lt \delta \lt 2^{14}/2^{36} = 2^{-22} \lt 2$.

We check that Rules (R1) and (R2) fail at $x$. Rule (R1) fails immediately because $F(x) \lt G(x) \lt E(x)$. For Rule (R2), fix any $i \in S_+(x)$. Since $x_i \gt 0$ and $n - x_i \gt 0$, the map $s \mapsto E(x - s e_i) = (n-s)\log(n-s) - (x_i-s)\log(x_i-s) - \sum_{a \in S_+(x) \setminus \lbrace i\rbrace } x_a\log x_a$ is smooth on $[0, x_i)$ with derivative $-\log\frac{n-s}{x_i-s}$, while $s \mapsto -c\log(1 + n - s)$ has derivative $\frac{c}{1 + n - s}$. Evaluating the right derivative at $s = 0^+$ gives $G(x) - G(x - s e_i) = s(\ell_i - \delta) + o(s)$ as $s \downarrow 0$. Global minimality of $F - G$ at $x$ gives $F(x) - F(x - s e_i) \le G(x) - G(x - s e_i) = s(\ell_i - \delta) + o(s)$ for all $0 \lt s \le x_i$, so $\limsup_{s \downarrow 0}(F(x) - F(x - s e_i))/s \le \ell_i - \delta \lt \ell_i$, ruling out (R2).

Consequently Rule (R3) holds at $x$: for every $\omega \gt 0$, there is a certificate in $\mathcal{C}_{B2}(p)$ at $p = p(x)$ satisfying (7.7). For any such certificate and each $i \in S_+(x)$, define

$$
A_i = \max_{0 \le d \le x_i} \frac{u_i d + J_i\bigl[G(x - d e_i) - G(x)\bigr]}{x_i}.
$$

The maximum is attained by continuity on $[0, x_i]$, and testing $d = 0$ shows $A_i \ge 0$. Substituting the global-minimum lower bound $F(x - d_i e_i) \ge G(x - d_i e_i) + F(x) - G(x)$ into (7.7) (which preserves the inequality direction since $J_i \ge 0$) and subtracting $\bigl(\sum_{i \in S_+(x)} J_i\bigr)F(x)$ yields

$$
\sum_{i \in S_+(x)} x_i A_i \le F(x) + \omega\Bigl(1 + \sum_{i \in S_+(x)} J_i\Bigr). \tag{7.26}
$$

We next bound $G(x) - G(x - d e_i)$ for $d = \rho x_i$ with $\rho \in [0, 1]$. For $0 \le d \lt x_i$, integrating the derivative of $E(x - s e_i)$ gives $E(x) - E(x - d e_i) = \int_0^d \log\frac{n-s}{x_i-s}\thinspace ds$. Because $n - x_i \gt 0$, $\log(n - s)$ is bounded on $[0, x_i]$ and $-\log(x_i - s)$ is integrable up to $s = x_i$; by continuity of $E(x - d e_i)$ as $d \uparrow x_i$, the integral identity extends to $d = x_i$. Using $(n - s)/n \le 1$ and substituting $s = x_i t$, we obtain

$$
E(x) - E(x - d e_i) \le d \ell_i + x_i \int_0^\rho \bigl(-\log(1 - t)\bigr)\thinspace dt = d \ell_i + x_i\bigl(\rho + (1 - \rho)\log(1 - \rho)\bigr) \le d \ell_i + x_i \rho^2,
$$

where the last bound follows from $\log(1 - \rho) \le -\rho$ for $\rho \in [0, 1)$ and continuity at $\rho = 1$. For the logarithmic term in $G$, we have $c[\log(1 + n) - \log(1 + n - d)] = c \int_0^d \frac{ds}{1 + n - s} \ge \frac{c d}{1 + n} = \delta d$. Combining these two bounds yields

$$
G(x) - G(x - d e_i) \le d(\ell_i - \delta) + x_i \rho^2 \qquad (0 \le \rho \le 1).
$$

Testing $d = \rho x_i$ in the definition of $A_i$ for $\rho \in (0, 1]$ and recalling $v_i = u_i - J_i \ell_i$ gives

$$
v_i + \delta J_i \le \frac{A_i}{\rho} + J_i \rho \qquad (\forall\thinspace \rho \in (0, 1]). \tag{7.27}
$$

Taking $\rho = 1$ in (7.27) gives $v_i - A_i \le (1 - \delta)J_i \le J_i$. If $A_i \gt 0$, taking $\rho = (1 + \sqrt{J_i/A_i})^{-1} \in (0, 1]$ gives

$$
v_i + \delta J_i - A_i \le \sqrt{J_i A_i} + \frac{J_i\sqrt{A_i}}{\sqrt{A_i} + \sqrt{J_i}} \le 2\sqrt{J_i A_i},
$$

and completing the square yields $2\sqrt{J_i A_i} - \delta J_i = A_i/\delta - (\sqrt{\delta J_i} - \sqrt{A_i/\delta})^2 \le A_i/\delta$; if $A_i = 0$, letting $\rho \downarrow 0$ in (7.27) gives $v_i + \delta J_i \le 0$. Thus, for every $i \in S_+(x)$,

$$
v_i - A_i \le J_i, \qquad v_i - A_i \le 2\sqrt{J_i A_i} - \delta J_i \le \frac{A_i}{\delta}. \tag{7.28}
$$

We now bound $\sum_{i \in S_+(x)} J_i$ uniformly before sending $\omega \downarrow 0$. By Proposition 7.3 (which uses only (7.5), not $\omega$), we have $v_i \gt 0$ for every $i \in S_+(x)$. Since $\delta \lt 2^{-22} \lt 2$, the value $\rho = \delta/2$ lies in $(0, 1)$, and (7.27) gives $\frac{\delta}{2} J_i \lt v_i + \frac{\delta}{2} J_i \le \frac{2 A_i}{\delta}$, whence $A_i \ge \frac{\delta^2}{4} J_i$. Define $\tau = \frac{\delta^2}{4}\min_{i \in S_+(x)} x_i \gt 0$. This positive number depends only on the fixed minimizer $x$ and not on $\omega$ or the certificate. Summing $x_i A_i \ge \tau J_i$ over $i \in S_+(x)$ and substituting into (7.26) yields

$$
(\tau - \omega)\sum_{i \in S_+(x)} J_i \le F(x) + \omega,
$$

so $\sum_{i \in S_+(x)} J_i \le (2 F(x) + \tau)/\tau$ uniformly for all $\omega \in (0, \tau/2)$. Because $F(x) \lt G(x) \lt E(x) - c L$, choosing a concrete $\omega \in (0, \tau/2)$ with $\omega(2 + 2 F(x)/\tau) \lt E(x) - c L - F(x)$ produces a single certificate obeying $\sum_{i \in S_+(x)} x_i A_i \lt E(x) - c L$. Dividing by $n$ yields (7.18), and (7.28) implies (7.19).

Finally, for the reserved near index $j \in I$ in Lemma 7.5, we have $A_j \le \ell_j + L/2 \le 2\ell_j \le 4\lambda$. By (7.28) and the inequalities $c + 1 + N_0 \le 3 N_0$ and $c \ge 24 \cdot 256$ from (7.16),

$$
v_j \le A_j\Bigl(1 + \frac{1}{\delta}\Bigr) \le 4\lambda\frac{c + 1 + n}{c} \le \frac{12 \lambda n}{c},
$$

and hence $2 v_j \le 24\lambda n / c \le n \lambda / 256$. All hypotheses of Lemma 7.5 are satisfied, giving the desired contradiction and proving (7.24). Setting $x = (1,\dots,1)$ in (7.24) and using $1 + r \le r^2$ (so $\log(1 + r) \le 2\log r$) for all $r \ge 2$ yields (7.25). ∎

Note that for $2 \le r \le 2^{36}$, the lower bound (7.24) is vacuous because $G(x) \le (n(x) - N_0)\log r \le 0 \le F(x)$ everywhere on $[0,1]^r$. The large constants $N_0 = 2^{36}$ and $c = 2^{14}$ simplify the analysis and carry no claim of optimality.

### 7.3. A sharper ceiling with ordinary entropy pages

When ordinary entropy $E$ is used directly as the page bound in a single projection at the balanced diagonal input, the saving cannot exceed $2^{48}/r^2$ for $r \ge 2^{36}$.

**Theorem 7.7.** Let $r \ge 2^{36}$, and let $x = (1,\dots,1) \in [0,1]^r$, so that $p_i = 1/r$ for every $i \in \lbrace 1,\dots,r\rbrace$. For every generalized Gram price certificate in $\mathcal{C}_{B2}(p)$ with total active column weight $S = \sum_{i=1}^r J_i$,

$$
\frac{1}{1+S} \sup_{0 \le d_i \le 1} \sum_{i=1}^r \bigl[u_i d_i + J_i E(x - d_i e_i)\bigr] \ge r\log r - \frac{2^{48}}{r^2}. \tag{7.29}
$$

*Proof.* Set $n = r \ge N_0 = 2^{36}$, $L = \log n \ge \log N_0 \gt 18$, $G = E$, and $\delta = 0$. For each $i \in \lbrace 1,\dots,n\rbrace$, define

$$
A_i = \max_{0 \le d \le 1} \bigl\lbrace u_i d + J_i\bigl[E(x - d e_i) - E(x)\bigr]\bigr\rbrace , \qquad v_i = u_i - J_i L, \qquad b_i = (v_i - A_i)_+.
$$

Then $A_i \ge 0$ (by $d = 0$), $v_i \gt 0$ (by Proposition 7.3), and the derivation of (7.27)–(7.28) with $x_i = 1$ and $\delta = 0$ yields $b_i \le \min(J_i, 2\sqrt{J_i A_i})$ for every $i \in \lbrace 1,\dots,n\rbrace$.

Suppose for contradiction that (7.29) fails. Then $\sum_{i=1}^n A_i + S n L \lt (1+S)(n L - 2^{48}/n^2)$, which rearranges to

$$
D_0 := n L - \sum_{i=1}^n A_i \gt \frac{2^{48}(1 + S)}{n^2}, \qquad S \lt 2^{-48} n^3 L, \tag{7.30}
$$

where the second inequality follows from $A_i \ge 0$ (so $D_0 \le n L$). Let $I = \lbrace i \in \lbrace 1,\dots,n\rbrace : A_i \le 3L/2\rbrace$. Since $A_i \ge 0$ and $\sum_{i=1}^n A_i \lt n L$, fewer than $2n/3$ indices can satisfy $A_i \gt 3L/2$, so $\lvert I \rvert \gt n/3$. Hence some $i \in I$ satisfies $J_i \le 3S/n$, which gives

$$
\min_{i \in I} v_i \le \frac{3L}{2} + 2\sqrt{\frac{3S}{n}\cdot \frac{3L}{2}} = \frac{3L}{2} + \sqrt{\frac{18 S L}{n}}. \tag{7.31}
$$

First suppose that $S \ge 2^{-34} n^2 L$. Since $2^{48} = 2^{34} c$ with $c = 2^{14}$, (7.30) gives $D_0 \gt 2^{14} L = c L$, which is (7.18) at $p_i = 1/n$ and $\ell_i = L$. All indices of $I$ are near with $\lambda = L$. Choose $j \in I$ minimizing $v_i$. Combining (7.30) and (7.31) with $\sqrt{18} \lt 5$ and $\frac{3}{2 N_0} + \frac{5}{2^{24}} \lt \frac{1}{512}$ from (7.17) yields

$$
v_j \le \frac{3L}{2} + \sqrt{18}\thinspace 2^{-24} n L \le n L\Bigl(\frac{3}{2 N_0} + \frac{5}{2^{24}}\Bigr) \lt \frac{n L}{512},
$$

so $2 v_j \lt n L / 256$. Because Lemma 7.5 holds for all $n \ge N_0$ inclusive (every endpoint inequality in (7.16) holds strictly at $n = N_0$), invoking Lemma 7.5 yields a contradiction.

Assume henceforth that $S \lt 2^{-34} n^2 L$. Again let $j \in I$ minimize $v_i$ over $I$. By (7.31), $\sqrt{18} \lt 5$, and $\frac{3}{2\sqrt{N_0}} + \frac{5}{2^{17}} \lt 1$ from (7.17), we have

$$
v_j \le \frac{3L}{2} + \sqrt{18}\thinspace 2^{-17}\sqrt{n}\thinspace L \le \sqrt{n}\thinspace L\Bigl(\frac{3}{2\sqrt{N_0}} + \frac{5}{2^{17}}\Bigr) \lt \sqrt{n}\thinspace L.
$$

We reserve $j$ for an emergency allocation, while allowing $j$ to receive an ordinary allocation as well. For each $i \in \lbrace 1,\dots,n\rbrace$, define

$$
d'_i = L - A_i, \qquad w_i = (1 + d'_i)_+ + \frac{(d'_i)_+^2}{2L}, \qquad W = \sum_{i=1}^n w_i, \qquad Q_2 = \sum_{i=1}^n (d'_i)_+^2.
$$

We verify three elementary bounds on these weights. First, $w_i \le e^{d'_i}$: if $d'_i \ge 0$, then $L \gt 18 \gt 1$ gives $w_i \le 1 + d'_i + (d'_i)^2/2 \le e^{d'_i}$; if $d'_i \lt 0$, then $w_i = (1 + d'_i)_+ \le e^{d'_i}$ by $1 + u \le e^u$. Second, since $A_i \ge 0$ implies $(d'_i)_+ \le L$, we have $(d'_i)_+^2/(2L) \le \frac{1}{2}(d'_i)_+$ and $1 + \frac{3}{2}L \le 2L$ (as $L \gt 18 \gt 2$), so $w_i \le 1 + \frac{3}{2}(d'_i)_+ \le 2L$. Third, summing $w_i \ge 1 + L - A_i + (d'_i)_+^2/(2L)$ gives

$$
W \ge n + D_0 + \frac{Q_2}{2L} \gt n.
$$

Set $\pi_i = w_i / W$ and $I_0 = \lbrace i \in \lbrace 1,\dots,n\rbrace : w_i \gt 0\rbrace$. Because $w_i \gt 0$ implies $A_i \lt L + 1 \lt 3L/2$, we have $I_0 \subseteq I$; since $W \gt n$, $I_0$ is nonempty.

Let $(\sigma_i)_{i \in I_0}$ be independent uniform $\lbrace -1, +1\rbrace$-valued random variables, and set $X_i = b_i \sigma_i$ for $i \in I_0$ and $X_i = 0$ for $i \notin I_0$. Realizing $\sigma_i = \omega_i \omega'_i$ on $\Omega = \lbrace -1, +1\rbrace ^{I_0}$ via the one-dimensional vectors $\phi_i(\omega) = \sqrt{b_i}\thinspace \omega_i \in {\mathbb{R}}$ ($i \in I_0$) and $0$ ($i \notin I_0$) exhibits $X$ as a finite Gram test for (7.5) (with $X_i = 0$ whenever $J_i = 0$). For every $i \in I_0 \subseteq I$, we have $\lvert X_i \rvert \le b_i \le J_i$ and $b_i^2 \le 4 J_i A_i \le 6 J_i L \lt n J_i / 10^4$ (since $60000 L \lt 80000 L e^{L/4} \le e^L = n$ by (7.16)). Therefore Lemma 7.4(c) yields (7.14) for every $i \in \lbrace 1,\dots,n\rbrace$, and independence with Cauchy–Schwarz gives ${\mathbb{E}}[e^{t \cdot X}] \le e^{K(t)}$ for every allowed tilt $t$.

Define $Y_i = 1 - \sigma_i \in \lbrace 0, 2\rbrace$ for $i \in I_0$, and extend $f(t) = 1/\max(t, 1/2)$ continuously to all of ${\mathbb{R}}$. Let $\phi(t) = \int_0^t f(s)\thinspace ds$; because $f$ is continuous on ${\mathbb{R}}$, $\phi$ is $C^1({\mathbb{R}})$ everywhere with $\phi' = f$. On the open probability simplex $\Delta^\circ = \lbrace \alpha \in (0,1)^{I_0} : \sum_{i \in I_0} \alpha_i = 1\rbrace$, put

$$
T(\alpha) = \sum_{i \in I_0} \alpha_i Y_i \in [0, 2], \qquad H_i^\ast = \alpha_i Y_i f\bigl(T(\alpha)\bigr) \quad (i \in I_0),
$$

extending $\alpha_i$ and $H_i^\ast$ by $0$ outside $I_0$, and consider the $C^1$ objective

$$
\Phi(\alpha) = {\mathbb{E}}\bigl[\phi(T(\alpha))\bigr] - \sum_{i \in I_0} \pi_i \log \alpha_i.
$$

Since $T(\alpha) \in [0, 2]$ on the closed simplex $\overline{\Delta}$, the finite expectation ${\mathbb{E}}[\phi(T(\alpha))]$ is bounded on $\overline{\Delta}$, whereas every $\pi_i \gt 0$ forces $\Phi(\alpha) \to +\infty$ as $\alpha$ approaches $\partial\Delta$. Hence $\Phi$ attains a global minimum at an interior point $\alpha \in \Delta^\circ$. At this minimizer, varying two coordinates $\alpha_i \mapsto \alpha_i + s$ and $\alpha_k \mapsto \alpha_k - s$ shows that all partial derivatives ${\mathbb{E}}[Y_i f(T)] - \pi_i/\alpha_i$ equal a common constant $a \in {\mathbb{R}}$. Multiplying by $\alpha_i$ gives ${\mathbb{E}}[H_i^\ast ] - \pi_i = a \alpha_i$ for every $i \in I_0$. Summing over $i \in I_0$ gives $a = {\mathbb{E}}[T f(T)] - 1 \le 0$ because $t f(t) = t/\max(t, 1/2) \le 1$ for all $t \ge 0$, so ${\mathbb{E}}[H_i^\ast ] \le \pi_i$. Since $T \le 2$ implies $f(T) \ge 1/2$ pointwise, we also obtain $\frac{1}{2}\alpha_i = \frac{1}{2}\alpha_i {\mathbb{E}}[Y_i] \le {\mathbb{E}}[H_i^\ast ] \le \pi_i$, and hence

$$
{\mathbb{E}}[H_i^\ast ] \le \pi_i, \qquad \alpha_i \le 2\pi_i = \frac{2 w_i}{W} \le \frac{4L}{n} \qquad (i \in I_0). \tag{7.32}
$$

Assign the remaining mass $1 - T f(T)$ to $j$, defining $H_i = H_i^\ast + {\mathbf{1}}_{\lbrace i=j\rbrace }(1 - T f(T))$ for $i \in \lbrace 1,\dots,n\rbrace$. Then $H_i \ge 0$, $\sum_{i=1}^n H_i = 1$, and $0 \le 1 - T f(T) \le {\mathbf{1}}_{\lbrace T \lt 1/2\rbrace }$. Since $1 - T = \sum_{i \in I_0} \alpha_i \sigma_i$ and $\sum_{i \in I_0} \alpha_i^2 \le (\max \alpha_i)\sum \alpha_i \le 4L/n$, Lemma 7.4(a) gives $\log{\mathbb{E}}[e^{a(1-T)}] \le 2 a^2 L/n$ for all $a \gt 0$; Markov's inequality at $a = n/(8L)$ yields

$$
{\mathbb{P}}(T \lt 1/2) \le e^{-n/(32 L)}.
$$

Let $t$ be any tilt vector of response $R_j$. Whether $j \in I_0$ or $j \notin I_0$, and whether $j$ is active ($t_j = 1$, $X_j \in \lbrace 0, \pm b_j\rbrace \le b_j$) or inactive ($J_j = b_j = 0$, $X_j = 0$), we have $t_j X_j \le b_j$ pointwise and $\sum_{a \ne j} J_a D(1/n, t_a) = K(t) - J_j L$. Applying Cauchy–Schwarz and (7.14) on $a \ne j$ yields

$$
{\mathbb{E}}\bigl[(1 - T f(T)) e^{t \cdot X}\bigr] \le e^{b_j} \sqrt{{\mathbb{P}}(T \lt 1/2)} \prod_{a \ne j} \bigl({\mathbb{E}}[e^{2 t_a X_a}]\bigr)^{1/2} \le e^{K(t) - J_j L} e^{b_j - n/(64 L)}.
$$

Since $v_j \gt 0$ and $A_j \ge 0$, we have $b_j \le v_j \lt \sqrt{n}\thinspace L$, so $v_j + b_j \lt 2\sqrt{n}\thinspace L$. By the monotonicity of $e^{L/2}/L^2$ for $L \gt 4$ and the endpoint bounds $192 \cdot 27^2 \lt \sqrt{N_0}$ and $\sqrt{N_0} \ge 4$ from (7.17), we have $\sqrt{n} \ge 192 L^2$ and $\sqrt{n} \ge 4$, whence $2\sqrt{n}\thinspace L + 4L \le 3\sqrt{n}\thinspace L \le n/(64 L)$. Thus $b_j - n/(64 L) \le -v_j - 4L$, giving

$$
{\mathbb{E}}\bigl[(1 - T f(T)) e^{t \cdot X}\bigr] \le e^{K(t) - u_j} n^{-4}. \tag{7.33}
$$

Next fix $i \in I_0$ and a tilt vector $t$ of response $R_i$, and write $T = \alpha_i Y_i + T_{-i}$ with $T_{-i} = \sum_{l \in I_0 \setminus \lbrace i\rbrace } \alpha_l (1 - \sigma_l)$. Since $H_i^\ast = 2\alpha_i {\mathbf{1}}_{\lbrace \sigma_i = -1\rbrace } f(2\alpha_i + T_{-i})$, ${\mathbb{P}}(\sigma_i = -1) = 1/2$, $X_l = 0$ for $l \notin I_0$, and $\sigma_i = -1$ forces $t_i X_i = -b_i$ (whether $i$ is active or inactive), putting $z_l = t_l b_l$ for $l \in I_0 \setminus \lbrace i\rbrace$ gives

$$
{\mathbb{E}}[H_i^\ast e^{t \cdot X}] = \alpha_i e^{-b_i} {\mathbb{E}}\Bigl[f(2\alpha_i + T_{-i}) \prod_{l \in I_0 \setminus \lbrace i\rbrace } e^{z_l \sigma_l}\Bigr] = \alpha_i e^{-b_i} \Bigl(\prod_{l \in I_0 \setminus \lbrace i\rbrace } \cosh z_l\Bigr) {\mathbb{E}}\bigl[f(2\alpha_i + \tilde{T}_{-i})\bigr],
$$

where $\tilde{T}_{-i} = \sum_{l \in I_0 \setminus \lbrace i\rbrace } \alpha_l (1 - \tilde{\sigma}_l)$ is formed from independent signs $\tilde{\sigma}_l \in \lbrace -1, +1\rbrace$ satisfying ${\mathbb{P}}(\tilde{\sigma}_l = +1) = (1 + \tanh z_l)/2$. Couple $(\sigma_l)$ and $(\tilde{\sigma}_l)$ by using the same independent random variables $U_l$ uniform on $[0,1]$ for both threshold tests ($\sigma_l = +1 \iff U_l \lt 1/2$ and $\tilde{\sigma}_l = +1 \iff U_l \lt (1 + \tanh z_l)/2$). Because $\frac{d}{dz}\tanh z = 1/\cosh^2 z \in (0, 1]$, we have ${\mathbb{P}}(\tilde{\sigma}_l \ne \sigma_l) = \lvert \tanh z_l \rvert/2 \le \lvert z_l \rvert/2$ for every real $z_l$ regardless of sign. Changing sign $l$ alters $T$ by $2\alpha_l$, and $f(t) = 1/\max(t, 1/2)$ is globally $4$-Lipschitz on ${\mathbb{R}}$ (its derivative is $0$ for $t \lt 1/2$ and $-t^{-2} \in [-4, 0)$ for $t \gt 1/2$, with continuity at $t = 1/2$). Putting $\mu_0 = {\mathbb{E}}[f(2\alpha_i + T_{-i})]$, we deduce

$$
{\mathbb{E}}\bigl[f(2\alpha_i + \tilde{T}_{-i})\bigr] - \mu_0 \le 4 \sum_{l \in I_0 \setminus \lbrace i\rbrace } (2\alpha_l)\frac{\lvert z_l \rvert}{2} = 4 \sum_{l \in I_0 \setminus \lbrace i\rbrace } \alpha_l \lvert z_l \rvert.
$$

Because $2\alpha_i + T_{-i} \le 2$ everywhere, $\mu_0 \ge 1/2$, so ${\mathbb{E}}[f(2\alpha_i + \tilde{T}_{-i})] \le \mu_0\bigl(1 + 8\sum_l \alpha_l \lvert z_l \rvert\bigr) \le \mu_0 \exp\bigl(8\sum_l \alpha_l \lvert z_l \rvert\bigr)$. Moreover $\alpha_i \mu_0 = {\mathbb{E}}[2\alpha_i {\mathbf{1}}_{\lbrace \sigma_i = -1\rbrace } f(T)] = {\mathbb{E}}[H_i^\ast ] \le \pi_i$ by (7.32). Combining these bounds gives

$$
{\mathbb{E}}[H_i^\ast e^{t \cdot X}] \le \pi_i e^{-b_i} \exp\Bigl(\sum_{l \in I_0 \setminus \lbrace i\rbrace } \bigl[\log\cosh z_l + 8\alpha_l \lvert z_l \rvert\bigr]\Bigr). \tag{7.34}
$$

We claim that for every $l \in I_0 \setminus \lbrace i\rbrace$,

$$
\log\cosh z_l + 8\alpha_l \lvert z_l \rvert \le J_l D(1/n, t_l) + \frac{320000\thinspace \alpha_l^2 b_l^2}{n J_l}, \tag{7.35}
$$

with the fraction interpreted as $0$ when $J_l = 0$. If $J_l = 0$, then $b_l = z_l = 0$ and both sides vanish. If $J_l \gt 0$ and $-1/(n-1) \le t_l \le e^6/n$, Lemma 7.4(b) gives $J_l D(1/n, t_l) \ge n J_l t_l^2 / 10^4$, while $b_l^2 \le n J_l / 10^4$ and (7.11) imply $\log\cosh z_l \le z_l^2/2 = b_l^2 t_l^2 / 2 \le \frac{n J_l t_l^2}{2 \cdot 10^4}$, consuming at most half of the quadratic lower bound. Completing the square on the remaining half yields

$$
8\alpha_l b_l \lvert t_l \rvert - \frac{n J_l}{2 \cdot 10^4} t_l^2 \le \frac{(8\alpha_l b_l)^2}{4 \cdot \frac{n J_l}{2 \cdot 10^4}} = \frac{320000\thinspace \alpha_l^2 b_l^2}{n J_l},
$$

using $8^2 \cdot 10^4 = 2 \cdot 320000$. If $J_l \gt 0$ and $e^6/n \lt t_l \le 1$, then Lemma 7.4(b) gives $D(1/n, t_l) \ge 5 t_l$, while $\log\cosh z_l \le \lvert z_l \rvert = b_l t_l \le J_l t_l$ (as $\cosh z \le e^{\lvert z \rvert}$) and $\alpha_l \le 4L/n \le 4 \cdot 27 / N_0 \lt 1/2$ by (7.17); hence $\log\cosh z_l + 8\alpha_l \lvert z_l \rvert \le (1 + 8\alpha_l) J_l t_l \le 5 J_l t_l \le J_l D(1/n, t_l)$. This proves (7.35).

Let $R_0 = \sum_{l \in I_0} \frac{320000\thinspace \alpha_l^2 b_l^2}{n J_l}$ (omitting $J_l = 0$ terms). Using $\alpha_l \le 2 w_l / W \le 2 w_l / n$, $w_l \le 1 + \frac{3}{2}(d'_l)_+$, and $(a + b)^2 \le 2(a^2 + b^2)$ gives $\alpha_l^2 \le \frac{4}{n^2}\bigl(2 + \frac{9}{2}(d'_l)_+^2\bigr)$. Since $l \in I_0 \subseteq I$, we have $A_l \le 3L/2$ and thus $b_l^2 / J_l \le \min(J_l, 4 A_l) \le \min(J_l, 6L)$. Bounding $b_l^2 / J_l$ by $J_l$ on the constant term $2$ and by $6L$ on $\frac{9}{2}(d'_l)_+^2$, and using $(9/2)\cdot 6 = 27$ together with $320000 \cdot 4 \cdot 27 \lt 2^{26}$ from (7.17), we obtain

$$
R_0 \le \frac{320000 \cdot 4}{n^3} \sum_{l \in I_0} \bigl(2 J_l + 27 L (d'_l)_+^2\bigr) \le \frac{2^{26}(S + L Q_2)}{n^3}.
$$

Define $P_0 = \frac{2^{48}(1 + S)}{n^3} + \frac{Q_2}{2 n L}$, so that $W/n \ge 1 + P_0$. Using $4 \cdot 2^{26} \lt 2^{48}$ and $n^2 \gt 2^{29} L^2$ (by monotonicity of $e^{2L}/L^2$ for $L \gt 1$ and $N_0^2 \gt 2^{29} \cdot 27^2$ in (7.17)), we have $R_0 \le P_0 / 4$. Using $S \lt 2^{-34} n^2 L$, $Q_2 \le n L^2$ (since $0 \le (d'_i)_+ \le L$), monotonicity of $L/n$ and $L^3/n^2$ for $L \gt 3/2$, and $2^{26}(27/(2^{34} N_0) + 27^3/N_0^2) \lt 1/4$ in (7.17), we also have $R_0 \lt 1/4$. Putting $y = \min(P_0, 1) \in (0, 1]$, we have $R_0 \le y/4$ and $W/n \ge 1 + y \ge e^{y/2}$ (since $\log(1 + y) = \int_0^y \frac{ds}{1 + s} \ge y/2$ on $[0, 1]$). Consequently,

$$
\frac{n}{W} e^{R_0} \le \frac{e^{y/4}}{1 + y} \le e^{-y/4} \le \frac{1}{1 + y/4} \le 1 - \frac{y}{8} \le 1 - n^{-4},
$$

where the last inequality follows from $y/8 \ge \min(2^{48}/(8 n^3), 1/8) \ge n^{-4}$ via $2^{48} N_0 \gt 8$ and $N_0^4 \gt 8$ in (7.17).

Finally, for $i \in I_0$, we have $\pi_i e^{-b_i} = \frac{w_i}{W} e^{-b_i} \le \frac{1}{W} e^{L - A_i - b_i} \le \frac{n}{W} e^{-v_i}$. Substituting (7.35) into (7.34) and using $\sum_{l \in I_0 \setminus \lbrace i\rbrace } J_l D(1/n, t_l) \le K(t) - J_i L$ (by nonnegativity of $D$ on $l \notin I_0$) yields

$$
{\mathbb{E}}[H_i^\ast e^{t \cdot X}] \le \frac{n}{W} e^{R_0} e^{K(t) - J_i L - v_i} \le (1 - n^{-4}) e^{K(t) - u_i},
$$

which also holds trivially for $i \notin I_0$, where $H_i^\ast = 0$. Adding (7.33) for $i = j$ proves ${\mathbb{E}}[H_i e^{t \cdot X}] \le e^{K(t) - u_i}$ for every $i \in \lbrace 1,\dots,n\rbrace$ and every tilt $t$ of response $R_i$. Multiplying (7.5) by $H_i$, summing over $i$, and taking expectations yields $C \le C + {\mathbb{E}}[P(X)] \lt C$, a contradiction. ∎

Combining Proposition 6.3, Proposition 7.2(a), and Theorem 7.7 immediately brackets the optimal balanced single-projection saving over both certificate classes and completes the proof of Theorem 1.3.

**Corollary 7.8.** For every integer $r \ge 2^{36}$, at the balanced state $x = (1,\dots,1) \in [0,1]^r$ with $p = (1/r,\dots,1/r)$, denote the single-projection saving of a certificate $c$ with ordinary entropy pages by

$$
\mathop{\mathrm{Sav}}\nolimits (c) = r\log r - \frac{1}{1 + \sum_{i=1}^r J_i} \sup_{0 \le d_i \le 1} \sum_{i=1}^r \bigl[u_i d_i + J_i E(x - d_i e_i)\bigr].
$$

Then the strict inclusion $\mathcal{C}_{\mathrm{multi}}(p) \subsetneq \mathcal{C}_{B2}(p)$ holds, and

$$
\frac{2^{-36}}{r^2 (\log r)^4} \le \sup_{c \in \mathcal{C}_{\mathrm{multi}}(p)} \mathop{\mathrm{Sav}}\nolimits (c) \le \sup_{c \in \mathcal{C}_{B2}(p)} \mathop{\mathrm{Sav}}\nolimits (c) \le \frac{2^{48}}{r^2}. \tag{7.36}
$$

*Proof.* The first inequality is Proposition 6.3, the middle inequality follows from the inclusion $\mathcal{C}_{\mathrm{multi}}(p) \subsetneq \mathcal{C}_{B2}(p)$ proved in Proposition 7.2(a), and the last inequality is Theorem 7.7. Together with Theorem 7.6, this completes the proof of Theorem 1.3. ∎

We note that, as shown in Proposition 6.3, the same bracket (7.36) persists if one imposes a small positive degree margin $2d \gt 0$ (certifying at thresholds $p'_i = 1/r - 2d$ as in Theorem 2.5): the explicit witness of Proposition 6.3 uses strictly interior tilts $\pm r^{-5}$ and therefore retains its lower bound for sufficiently small $d \gt 0$, while the upper bound $2^{48}/r^2$ remains valid at every smaller threshold $p'_i \le 1/r$ by the threshold monotonicity of Lemma 2.1. Note also that because Theorem 7.7 fixes ordinary entropy $E$ on each page, it does not restrict methods that feed back improved page bounds or alter the potential with the state; for example, the asymptotic saving $1/(40000000 r)$ of Theorem 6.4 exceeds $2^{48}/r^2$ whenever $r \gt 40000000 \cdot 2^{48}$, because that proof uses a minimal counterexample, restricted lengths, and a state-dependent potential lying outside a single ordinary-entropy projection.

### 7.4. Scope, grouping, and non-implication for Ramsey numbers

We conclude with a remark clarifying the precise boundaries of Theorems 7.6 and 7.7 and recording the behavior of black-box color grouping.

**Remark 7.9.** Theorems 7.6 and 7.7 are conditional on the scalar recursive accounting rules of Definition 7.1 and yield *no unconditional lower bound on Ramsey numbers*. In particular, neither theorem excludes a uniform exponential saving $R_r(k) \le (c r)^{r k}$ with an absolute constant $c \lt 1$, nor does either theorem assert optimality of its constants.

The main restriction in Definition 7.1 is the product supremum (7.7), which charges every step-count vector $(d_i)_{i \in S_+(x)}$ separately using only single-color page estimates $F(x - d_i e_i)$ at the fixed degree distribution $p(x)$. Proof strategies that exploit which step-count vectors are jointly attainable across colors, retain structural information about intersections among page sets, stop on an adaptive or changing boundary during a walk, or switch column weights during a single walk can fall outside (7.7). For the same reason, Theorems 7.6 and 7.7 do not apply without further argument to full stopping-tree or cumulant methods.

While changing the active subset of colors from one recursive step to the next is already permitted by Definition 7.1, a different mechanism is to partition $r = m s$ colors (with integers $m, s \ge 2$) into $m$ equal groups of $s$ colors. Applying a black-box Ramsey bound to the $m$ groups and then internally to the resulting monochromatic group clique yields the upper bound

$$
R_{m s}(k) \le R_m\bigl(R_s(k)\bigr). \tag{7.37}
$$

As an upper-bound expression, however, the right-hand side of (7.37) grows at least doubly exponentially in $k$. Indeed, by the probabilistic argument of Erdős [8], for any integer $k \ge 3$ and $N = \lfloor 2^{(k-1)/2} \rfloor$, a uniform independent $2$-coloring of the edges of $K_N$ has expected number of monochromatic copies of $K_k$ equal to

$$
\binom{N}{k} 2^{1 - \binom{k}{2}} \lt \frac{N^k}{k!} 2^{1 - k(k-1)/2} \le \frac{2}{k!} \le \frac{1}{3} \lt 1.
$$

Hence there exists a $K_k$-free $2$-coloring on $N$ vertices, which gives, for every $s \ge 2$ and $k \ge 3$,

$$
R_s(k) \ge R_2(k) \ge \lfloor 2^{(k-1)/2} \rfloor + 1 \gt 2^{(k-1)/2}.
$$

In particular, since $2^{(3-1)/2} = 2$, the integer $R_s(k)$ satisfies $R_s(k) \ge 3$ for all $k \ge 3$. Applying the same lower bound to $R_m(R_s(k))$ yields

$$
R_m\bigl(R_s(k)\bigr) \gt 2^{(R_s(k) - 1)/2} \gt 2^{(2^{(k-1)/2} - 1)/2}.
$$

Thus black-box color grouping yields a doubly exponential upper-bound expression rather than an exponential improvement over $r^{rk}$; this reflects a limitation of black-box composition, not a lower bound on $R_{ms}(k)$. Grouped procedures that retain surviving intra-group structure lie outside (7.37) and require separate analysis.

## 8. Exact arithmetic, independent recounting, and reproducibility

Every finite numerical and polynomial inequality invoked in Sections 3–7 is certified by deterministic exact integer and rational arithmetic. All witness files store integers only, and every bound is checked by two separate standard-library Python implementations that share no computational code. Candidate witness tables were discovered using floating-point optimization, but neither verifier uses any acceptance decision from that search: each implementation reconstructs and proves every required inequality from the integer data alone. This section proves the directed enclosures used by both arithmetic engines, documents the complete verification architecture and file inventory, summarizes an additional clean-room verification, and states the scope of the computations and the provenance of the work.

### 8.1. Directed rational arithmetic and elementary enclosures

The primary verification suite uses rational numbers (`fractions.Fraction`) and exact integer floor arithmetic to enclose exponentials and logarithms in directed form, together with separate directed routines for the retained piecewise-affine profiles and the polynomial price verifiers. We establish the soundness of all such enclosures in Proposition 8.1.

**Proposition 8.1.** Let $U \gt 0$ be a positive integer scale. The following directed rational enclosures hold unconditionally on their stated rational domains.

- (a) (Exact ceiling.) For every $x \in {\mathbb{Q}}$, the integer-floor formula

  $$
  \mathrm{up}_U(x) = \frac{-\lfloor -Ux \rfloor}{U} \tag{8.1}
  $$

  equals $\lceil Ux \rceil/U$ and satisfies $x \le \mathrm{up}_U(x) \lt x + 1/U$ for all signs of $x$.

- (b) (Exponential enclosure in `elementary.py`.) Put $U = 10^{24}$ and let $x \in {\mathbb{Q}}$ satisfy $\lvert x \rvert \le 16$. Set $y = \lvert x \rvert/32 \in [0,1/2]$, define integers $t_0 = U$ and $t_k = \lfloor t_{k-1} y / k \rfloor$ for $1 \le k \le 25$, and set $\ell_0 = \sum_{k=0}^{25} t_k$ and $u_0 = \ell_0 + 60$. Iterating

  $$
  \ell_{m+1} = \lfloor \ell_m^2 / U \rfloor, \qquad u_{m+1} = \lfloor (u_m^2 + U - 1)/U \rfloor \tag{8.2}
  $$

  for $m = 0,1,2,3,4$ yields integers $\ell_5, u_5$ with $U \le \ell_5 \le U e^{\lvert x \rvert} \le u_5$. When $x \lt 0$, the simultaneous inversion $\ell' = \lfloor U^2 / u_5 \rfloor$ and $u' = \lfloor (U^2 + \ell_5 - 1)/\ell_5 \rfloor$ satisfies $\ell'/U \le e^x \le u'/U$.

- (c) (Logarithm enclosure in `elementary.py`.) With $U = 10^{24}$, let $x \in {\mathbb{Q}}$ satisfy $2^{-10} \le x \le 2^{10}$, and write $x = 2^k v$ with $k \in {\mathbb{Z}}$, $\lvert k \rvert \le 10$, and $v \in [1,2]$. For any $w \in [1,2]$ with $z = (w-1)/(w+1) \in [0,1/3]$, define $p_0 = \lfloor Uz \rfloor$, $p_j = \lfloor p_{j-1} z^2 \rfloor$ for $1 \le j \le 29$, and $c(w) = 2\sum_{j=0}^{29} \lfloor p_j / (2j+1) \rfloor$. Then

  $$
  \frac{c(v) + k\thinspace c(2) - 3000}{U} \lt \log x \lt \frac{c(v) + k\thinspace c(2) + 3000}{U}. \tag{8.3}
  $$

- (d) (Profile enclosures in `retained.py` and `retained_recount.py`.)
  At scale $U = 10^{36}$ and $x \in {\mathbb{Q}} \cap [0,12]$, the $101$-term floored Taylor sum $S = \sum_{i=0}^{100} t_i$ with $t_0 = U$ and $t_i = \lfloor t_{i-1} x/i \rfloor$ satisfies $U/(S + 10^8) \le e^{-x} \le U/S$, and the $40$-term odd series for $\log v$ on $[1,2]$ combined with binary range reduction on $[10^{-6}, 10^6]$ ($\lvert \text{shift} \rvert \le 20$) and padding $\pm 10000/U$ strictly encloses $\log x$. Independently, at scale $U = 10^{34}$, for $x \in {\mathbb{Q}} \cap [0,12]$ and $y = x/32$, the $32$-degree floored alternating sum $\mathrm{acc} = \sum_{i=0}^{32} (-1)^i t_i$ with padding $+2000$ followed by five ceiling squarings $a \mapsto \lfloor (a^2+U-1)/U \rfloor$ gives a strict upper bound on $e^{-x}$; for $t \in {\mathbb{Q}}$ with $b = \max(t, 1/t) \le 10^6$, six floored integer square roots $v_0 = \lfloor Ub \rfloor$, $v_{m+1} = \lfloor \sqrt{U v_m} \rfloor$, followed by $q = U - \lfloor (U^2+v_6-1)/v_6 \rfloor$ (with $0 \le 4q \le U$), the $56$-term floored backward Horner sum $w$ for $U\sum_{i=1}^{56} (q/U)^i/i$, and upward padding $+10^6/U$ yields $(\pm 64 w + 10^6)/U \gt \log t$ (with sign $+$ for $t \ge 1$ and $-$ for $0 \lt t \lt 1$).

- (e) (Polynomial verifier exponential and logarithm enclosures.)
  For any rational $u = a/d$ with $d \gt 0$ (of either sign), positive integer scale $D$, and positive integer $k$, if $x_0 = D + \lfloor aD/(d 2^k) \rfloor \ge 0$, then $k$ floored squarings $x_{m+1} = \lfloor x_m^2/D \rfloor$ satisfy $0 \le x_k / D \le e^u$. Likewise, for any integer $a$, positive integer $d$, and scale $B = 10^{36}$, setting $u = a/(4096 d)$ and clamping $z_0 = \max\bigl(0, \lfloor B \sum_{j=0}^{9} u^j/j! \rfloor\bigr)$ followed by $12$ floored squarings $z_{m+1} = \lfloor z_m^2/B \rfloor$ yields $0 \le z_{12}/B \le e^{a/d}$ unconditionally for both positive and negative $a$. Finally, for any $x \in {\mathbb{Q}}$ with $x \gt 0$ and $v = (x-1)/(x+1) \in (-1,1)$, the exact rational sum

  $$
  \mathrm{ln}_{\mathrm{rat}}(x) = 2\sum_{j=0}^{31} \frac{v^{2j+1}}{2j+1} + \frac{2\lvert v \rvert^{65}}{65(1-v^2)} \tag{8.4}
  $$

  satisfies $\mathrm{ln}_{\mathrm{rat}}(x) \ge \log x$.

*Proof.* For (a), every real number $r$ satisfies $\lfloor -r \rfloor = -\lceil r \rceil$. Applying this to $r = Ux$ yields $-\lfloor -Ux \rfloor = \lceil Ux \rceil$, so (8.1) holds for positive, zero, and negative $x$.

For (b), let $e_k = U y^k/k! - t_k$ for $0 \le k \le 25$. Then $e_0 = 0$ and $e_k \ge 0$ by induction because $t_k \le t_{k-1} y/k \le U y^k/k!$. Since the floor drops strictly less than $1$ and $y/k \le 1/2$ for $k \ge 1$, the term error obeys the recurrence

$$
e_k \lt \frac{y}{k} e_{k-1} + 1 \le \frac{1}{2} e_{k-1} + 1.
$$

By induction $e_k \lt 2$ for every $1 \le k \le 25$, whence $\sum_{k=0}^{25} e_k \lt 50$. For the omitted Taylor tail, $y \le 1/2$ gives $y/(26+j) \le 1/54$ for every $j \ge 1$, and $26! \gt 4 \cdot 10^{26} \gt U$, so the omitted tail satisfies

$$
\sum_{k=26}^{\infty} \frac{U y^k}{k!} \le \frac{U \cdot 2^{-26}}{26!\thinspace (1 - 1/54)} \lt 1.
$$

Thus $0 \le U e^y - \ell_0 \lt 51 \lt 60$, so $U \le \ell_0 \le U e^y \le u_0$. Since $t \mapsto t^2$ is increasing on $[0,\infty)$ and $\lfloor (M+U-1)/U \rfloor = \lceil M/U \rceil$ for every positive integer $M$, each step of (8.2) preserves $U \le \ell_m \le U e^{2^m y} \le u_m$, because $\ell_m \ge U$ implies $\ell_m^2 / U \ge U$. After five steps, $1 \le \ell_5/U \le e^{\lvert x \rvert} \le u_5/U$. When $x \lt 0$, we have $\ell_5 \ge U \gt 0$, so the simultaneous inversion encloses $e^x$ by

$$
\frac{\ell'}{U} \le \frac{U}{u_5} \le e^{-\lvert x \rvert} \le \frac{U}{\ell_5} \le \frac{u'}{U}.
$$

For (c), writing $x = 2^k v$ with $v \in [1,2]$ gives $\lvert k \rvert \le 10$ on $[2^{-10}, 2^{10}]$. For any $w \in [1,2]$, the parameter $z = (w-1)/(w+1)$ lies in $[0,1/3]$. Integrating $2/(1-s^2) = 2\sum_{j=0}^{29} s^{2j} + 2 s^{60}/(1-s^2)$ from $0$ to $z$ and using $3^{61} \gt 10^{29}$ gives the truncated series identity and remainder bound

$$
\log w = 2\sum_{j=0}^{29} \frac{z^{2j+1}}{2j+1} + R(z), \qquad 0 \le R(z) \le \frac{2 z^{61}}{61(1-z^2)} \le \frac{2(1/3)^{61}}{61(1-1/9)} \lt \frac{1}{U}.
$$

Setting $\delta_j = U z^{2j+1} - p_j \ge 0$, we have $\delta_0 \lt 1$ and $\delta_j \lt z^2 \delta_{j-1} + 1 \le \delta_{j-1}/9 + 1$, so $\delta_j \lt 9/8$ for all $j \ge 0$ by induction. Dividing $p_j$ by $2j+1$ with integer floor loses $0$ at $j=0$ and strictly less than $1$ for each $1 \le j \le 29$. Multiplying by $2$ and adding $U R(z) \lt 1$ yields the integer error bound

$$
0 \le U\log w - c(w) \lt 2\bigl(1 + 29(1 + 9/8)\bigr) + 1 = 126.25 \lt 130.
$$

Applying this to $w = v$ and $w = 2$ with $\lvert k \rvert \le 10$ implies that $(U\log v - c(v)) + k(U\log 2 - c(2))$ lies in $(-1300, 1430) \subset (-3000, 3000)$ for both signs of $k$, proving (8.3).

For (d), consider first `retained.py` at $U = 10^{36}$. For $x \in [0,12]$, each unit floor error introduced at index $i \in \lbrace 1,\dots,100\rbrace$ propagates into subsequent terms $i+j$ by the factor $x^j i!/(i+j)! \le 12^j/j!$, whose sum over $j \ge 0$ is at most $e^{12} \lt 3^{12} = 531441$. Summing over $100$ steps gives a rounding loss below $100 \cdot 3^{12} \lt 6 \cdot 10^7$. The omitted Taylor tail is at most $U \cdot 12^{101}/(101!(1 - 12/102)) \lt 1$, so $S \le U e^x \le S + 10^8$, and taking reciprocals gives $U/(S+10^8) \le e^{-x} \le U/S$. For the $40$-term odd series on $[1,2]$, the tail is at most $2(1/3)^{81}/(81(1-1/9)) \lt 1/U$ and each sum loses below $2(1 + 39(1 + 9/8)) + 1 \lt 170$ units; since $2^{20} \gt 10^6$, at most $20$ binary shifts occur on $[10^{-6}, 10^6]$, so the total error is below $21 \cdot 170 \lt 10000$ units.

Consider next `retained_recount.py` at $U = 10^{34}$. For $x \in [0,12]$ and $y = x/32 \in [0,3/8]$, the unsigned floor deficit $e_i = U y^i/i! - t_i \ge 0$ satisfies $e_i \lt \frac{3}{8} e_{i-1} + 1$, hence $e_i \lt 8/5$ for all $i \ge 1$. Because $y \lt 1$ and the first omitted term $-U y^{33}/33!$ is nonpositive, the alternating series satisfies $U e^{-y} \le \sum_{i=0}^{32} (-1)^i U y^i/i!$. Since $\sum_{i=1}^{32} e_i \lt 52$, we obtain $0 \lt U e^{-y} \lt \mathrm{acc} + 52 \lt \mathrm{acc} + 2000$. Five ceiling squarings preserve this positive upper bound on $e^{-x}$. For the logarithm upper bound at $b = \max(t, 1/t) \le 10^6$, we have $v_0 = \lfloor Ub \rfloor \ge U$ and hence $v_{m-1} \ge U$ inductively for all $m \ge 1$. Set $\delta_m = U b^{2^{-m}} - v_m \ge 0$; then $\delta_0 \lt 1$, and rationalizing the square-root difference using $U b^{2^{-(m-1)}}, v_{m-1} \ge U$ gives the contraction bound

$$
\sqrt{U(U b^{2^{-(m-1)}} - \delta_{m-1})} \ge U b^{2^{-m}} - \frac{\delta_{m-1}}{2},
$$

so $\delta_m \lt \delta_{m-1}/2 + 1$ and inductively $\delta_6 \lt 2$. Consequently $U^2/v_6 - U b^{-1/64} = U(U b^{1/64} - v_6)/(v_6 b^{1/64}) \lt 2$, and the ceiling inside $q = U - \lceil U^2/v_6 \rceil$ adds strictly less than $1$, yielding $0 \le U(1 - b^{-1/64}) - q \lt 3$. Because $(4/3)^{64} \gt 10^6 \ge b$, we have $1 - b^{-1/64} \lt 1/4$, and the guard $0 \le 4q \le U$ checks $q/U \le 1/4$. On $[0,1/4]$, the derivative $(1-s)^{-1}$ of $-\log(1-s)$ is at most $4/3$, so replacing $1 - b^{-1/64}$ by $q/U$ reduces $U\log(b^{1/64})$ by at most $4$ units. In the $56$-step backward Horner loop $w \mapsto \lfloor (w + \lfloor U/i \rfloor)q/U \rfloor$, each step introduces a rounding loss below $1 + (q/U) \le 5/4$, so the accumulated Horner deficit is below $(5/4)/(1 - 1/4) = 5/3 \lt 2$, while the omitted tail is at most $U(1/4)^{57}/(57 \cdot 3/4) \lt 1$. Therefore $0 \le (U/64)\log b - w \lt 7$. Multiplying by $64$ yields $U\log t \lt 64 w + 448 \lt 64 w + 10^6$ when $t \ge 1$, and $U\log t = -U\log b \le -64 w \lt -64 w + 10^6$ when $0 \lt t \lt 1$.

For (e), the inequality $1 + s \le e^s$ holds for every $s \in {\mathbb{R}}$. Applying it to $s = u/2^k$ and noting that integer floor division rounds toward $-\infty$ for both signs of $a$ gives $x_0 = D + \lfloor aD/(d 2^k) \rfloor \le D(1 + u/2^k) \le D e^{u/2^k}$. Once $x_0 \ge 0$, $k$ floored squarings preserve $0 \le x_k/D \le e^u$ by monotonicity of $t \mapsto t^2$ on $[0,\infty)$. For the degree-$9$ Taylor enclosure, Lagrange's remainder theorem gives, for every $u \in {\mathbb{R}}$, a point $\xi$ between $0$ and $u$ satisfying the nonnegativity identity

$$
e^u - \sum_{j=0}^{9} \frac{u^j}{j!} = \frac{e^{\xi}}{10!} u^{10} \ge 0,
$$

because the remainder exponent $10$ is even. Clamping at $0$ therefore produces $0 \le z_0/B \le e^u$ unconditionally for all $a \in {\mathbb{Z}}$, and $12$ floored squarings yield $0 \le z_{12}/B \le e^{a/d}$. Finally, for $x \gt 0$ and $v = (x-1)/(x+1) \in (-1,1)$, the exact expansion $\log x = 2\sum_{j=0}^{\infty} v^{2j+1}/(2j+1)$ has tail bounded above by $2\sum_{j=32}^{\infty} \lvert v \rvert^{2j+1}/65 = 2\lvert v \rvert^{65}/(65(1-v^2))$, establishing $\mathrm{ln}_{\mathrm{rat}}(x) \ge \log x$ for both $x \ge 1$ and $0 \lt x \lt 1$. ∎

Across the polynomial verifiers, Proposition 8.1(e) is instantiated with $(D,k) = (2^{100}, 36)$ in `schur3.py` and `triple.py`, $(D,k) = (2^{150}, 45)$ in `schur_family.py` and `low_primary.py`, and $(D,k) = (10^{33}, 40)$ in `schur2_recount.py` and `pair_recount.py`, while `schur3_recount.py`, `triple_recount.py`, `schur_rebuild.py`, and `low_rebuild.py` use the degree-$9$ Taylor lower bound at $B = 10^{36}$ and the rational upper logarithm (8.4) (multiplied only by nonnegative weights in $D(p,t)$).

In `elementary.py`, the derived helpers `K(p,t)`, `B(p,y,z,J)`, and `weight(p,a,w,t)` propagate these directed bounds monotonically: in `K(p,t)` ($0 \lt p,t \lt 1$), both positive prefactors $p+(1-p)t$ and $(1-p)(1-t)$ multiply upper logarithms before applying (8.1); in `B(p,y,z,J)` ($0 \lt y \lt 1$, $J \gt 0$), a lower logarithm bounds $\log y$ and an upper bound on $D(p,z)$ multiplies $J$; and in `weight(p,a,w,t)` ($0 \lt w,t \lt 1$ and $a + \underline{\log}(p) \gt 0$), an upper bound on the positive numerator $-\log(1-w) + w(1-t)/t$ is divided by the positive lower bound $a + \underline{\log}(p)$ and rounded up. Every upper bound on a weight $J$ or price is used directly as the chosen parameter in all subsequent charges, so monotonicity of competing terms in $J$ is never assumed.

In the baseline three-color surface check of Remark 4.6, the primary module `surface.py` certifies a slightly rounded variant of Level $1$: it sets $A^+ = -\underline{\log}(v) \ge -\log v$, $p^- = 1 - \overline{\exp}(-a) - \overline{\exp}(-M) \le 1 - R_0$, and $J = H/(A^+ - H)$, preserving $JA^+ = (1+J)H$ and the elementary page estimate with the larger slope $A^+$, while the smaller density threshold $p^-$ strengthens the alternative-price comparison by monotonicity of $D(p,z)$ and $\log(1-p)$. By contrast, `surface_recount.py` verifies the literal cleared-denominator inequalities using the interval arithmetic of Proposition 8.2.

All JSON witness files are parsed through strict hooks in `negative_controls.py`: `parse_float` rejects every floating-point literal, `parse_constant` rejects `NaN`, `Infinity`, and `-Infinity`, and `object_pairs_hook` rejects duplicate keys. Because Python's `bool` is a subclass of `int`, every integer validator across all $30$ verifiers ($15$ primary and $15$ recount) checks exact type identity (`type(x) is int` or `type(x) == int`) rather than `isinstance(x, int)`, rejecting injected boolean values with `ValueError`.

### 8.2. Root-interval enclosures and final-rate certification

The independent recount modules for the affine profiles, baseline three-color proof, and $95$-stage hierarchy use `root_bounds.py`, which evaluates logarithms and exponentials without power series. We prove the soundness of its interval arithmetic and the resulting final-rate inequalities in Proposition 8.2.

**Proposition 8.2.** Let $N = 2^{80}$ and $S = 10^{60}$. Define a rational interval `Band` as an ordered pair $[x_-, x_+]$ with $x_-, x_+ \in {\mathbb{Q}}$ and $x_- \le x_+$, equipped with endpoint negation, endpoint addition, four-corner multiplication, reciprocal division for strictly positive denominators ($y_- \gt 0$), and strict comparisons $[x_-, x_+] \lt [y_-, y_+]$ whenever $x_+ \lt y_-$.

- (a) (Root-based logarithm.) For any interval $[x_-, x_+]$ with $x_- \gt 0$, put $a_0 = \lfloor S x_- \rfloor$ and $b_0 = \lceil S x_+ \rceil \ge 1$, and iterate

  $$
  a_{m+1} = \lfloor \sqrt{a_m S} \rfloor, \qquad b_{m+1} = 1 + \lfloor \sqrt{b_m S - 1} \rfloor \tag{8.5}
  $$

  for $m = 0, \dots, 79$. If $a_{80} \gt 0$, then the endpoints satisfy $N(a_{80} - S)/a_{80} \le N(b_{80} - S)/S$, and every real $x \in [x_-, x_+]$ obeys

  $$
  \frac{N(a_{80} - S)}{a_{80}} \le \log x \le \frac{N(b_{80} - S)}{S}. \tag{8.6}
  $$

- (b) (Power-squaring exponential.) For any interval $[x_-, x_+]$ with $-100 \lt x_- \le x_+ \lt 100$, put $a_0 = \lfloor S(1 + x_-/N) \rfloor$ and $b_0 = \lfloor S(1 - x_+/N) \rfloor$, and iterate $a_{m+1} = \lfloor a_m^2 / S \rfloor$ and $b_{m+1} = \lfloor b_m^2 / S \rfloor$ for $m = 0, \dots, 79$. If $b_{80} \gt 0$, then every real $x \in [x_-, x_+]$ obeys

  $$
  \frac{a_{80}}{S} \le e^x \le \frac{S}{b_{80}}. \tag{8.7}
  $$

- (c) (Final-rate certification.) Applying Proposition 8.1 in `stack.py` and parts (a)–(b) in `stack_recount.py` certifies the strict rational chains $H_r \lt \gamma_r \lt \log b_r$ for $r \in \lbrace 3,4,5\rbrace$ in Theorem 1.1, namely

  $$
  \begin{aligned} \frac{29539}{10000} &\lt \frac{295391}{100000} \lt \log\left(\frac{1919}{100}\right), \\ \frac{5219339}{1000000} &\lt \frac{521934}{100000} \lt \log\left(\frac{9241}{50}\right), \\ \frac{7852}{1000} = \frac{1963}{250} &\lt \frac{785201}{100000} \lt \log(2571), \end{aligned} \tag{8.8}
  $$

  as well as the baseline chains $298054/100000 \lt 29806/10000 \lt \log(197/10)$ in `diagonal.py` and `diagonal_recount.py`, and

  $$
  \begin{aligned} F_3(1) &= \frac{985502622919100188}{180 \cdot 10^{15}} \lt \frac{54751}{10000} \lt \log\left(\frac{2387}{10}\right), \\ F_4(1) &= \frac{1446030039856607826}{180 \cdot 10^{15}} \lt \frac{80336}{10000} \lt \log(3083) \end{aligned}
  $$

  in `retained.py` and `retained_recount.py`.

*Proof.* The interval arithmetic operations enclose the corresponding real operations by linearity of addition and coordinatewise monotonicity of multiplication and inversion on strictly positive denominators; strict comparison checks the closest endpoints and therefore implies strict inequality for all real numbers in the intervals.

For (a), observe first that for every positive integer $M \ge 1$, the integer $q = \lceil \sqrt{M} \rceil \ge 1$ satisfies $(q-1)^2 \lt M \le q^2$, which for integers is equivalent to $(q-1)^2 \le M - 1 \lt q^2$, hence $\lfloor \sqrt{M-1} \rfloor = q - 1$ and $1 + \lfloor \sqrt{M-1} \rfloor = \lceil \sqrt{M} \rceil$. Because $b_0 \ge 1$ implies $b_m S \ge 1$ inductively, every step of (8.5) satisfies $a_{m+1}/S = \lfloor \sqrt{a_m S} \rfloor/S \le \sqrt{a_m/S}$ and $b_{m+1}/S = \lceil \sqrt{b_m S} \rceil/S \ge \sqrt{b_m/S}$. By induction over $80$ steps, every $x \in [x_-, x_+]$ satisfies $a_{80}/S \le x^{1/N} \le b_{80}/S$.

For every real $t \gt 0$, the function $u \mapsto 1/u$ is decreasing on $(0,\infty)$. Integrating $1/u$ between $1$ and $t$ therefore gives

$$
1 - \frac{1}{t} \le \log t \le t - 1 \qquad (t \gt 0).
$$

Since $a_{80} \gt 0$, applying the lower bound at $t = a_{80}/S$ and the upper bound at $t = b_{80}/S$, and multiplying by $N$, yields (8.6). Moreover, $0 \lt a_{80} \le b_{80}$ implies

$$
\frac{a_{80}-S}{a_{80}} \le \frac{b_{80}-S}{b_{80}} \le \frac{b_{80}-S}{S},
$$

because the rightmost difference equals $(b_{80}-S)^2/(b_{80} S) \ge 0$; hence the returned `Band` is valid.

For (b), applying $1 + u \le e^u$ at $u = x/N$ and $u = -x/N$ gives $1 + x/N \le e^{x/N}$ and $1 - x/N \le e^{-x/N}$. For $\lvert x \rvert \lt 100 \lt N$, both bases are strictly positive, so raising to the $N$-th power yields

$$
\left(1 + \frac{x}{N}\right)^N \le e^x \le \left(1 - \frac{x}{N}\right)^{-N}.
$$

Because $1 + x/N$ increases in $x$ and $1 - x/N$ decreases in $x$, we have $0 \lt a_0/S \le 1 + x_-/N \le 1 + x/N$ and $0 \lt b_0/S \le 1 - x_+/N \le 1 - x/N$. Monotonicity of squaring on $[0,\infty)$ preserves $0 \le a_{80}/S \le (1 + x/N)^N \le e^x$ and $0 \le b_{80}/S \le (1 - x/N)^N \le e^{-x}$ across all $80$ floored squarings. Once $b_{80} \gt 0$, taking the reciprocal of $b_{80}/S$ proves (8.7).

For (c), `stack.py` verifies $H_r \lt \gamma_r$ in exact rational arithmetic and $\overline{\exp}(\gamma_r) \lt b_r$ via Proposition 8.1(b), while `stack_recount.py` verifies $H_r \lt \gamma_r$ and $\underline{\log}(b_r) \gt \gamma_r$ via part (a). The resulting strict inequalities (8.8) (and the corresponding baseline chains in `diagonal.py`, `diagonal_recount.py`, `retained.py`, and `retained_recount.py`) hold with certified positive margins; for $r = 3, 4, 5$, the margins $\underline{\log}(b_r) - \gamma_r$ exceed $4.79 \cdot 10^{-4}$, $4.23 \cdot 10^{-5}$, and $4.02 \cdot 10^{-5}$, respectively, and the upper exponentials satisfy $\overline{\exp}(\gamma_3) \lt 19.1809 \lt 19.19$, $\overline{\exp}(\gamma_4) \lt 184.8122 \lt 184.82$, and $\overline{\exp}(\gamma_5) \lt 2570.8967 \lt 2571$. ∎

Three implementation details in the recount modules are conservatively stronger than the analytic formulations in Sections 3–5 and therefore preserve soundness. First, `stack_recount.py` caches upper logarithms rounded up to multiples of $10^{-22}$ (using (8.1) on `log(z).hi` for both signs of the logarithm), while `surface_recount.py` and `diagonal_recount.py` check cleared-denominator reformulations of the price inequalities using `Band`. Second, in the bivariate polynomial recounts (`schur3_recount.py`, `triple_recount.py`, `schur_rebuild.py`, and `low_rebuild.py`), the box evaluator falls back from the affine exponential minorant to the constant corner minorant whenever $\mathrm{rad} \ge 100 d$ (enforcing strict $\lvert L - L_0 \rvert \lt 1$ rather than $\le 1$ for the affine minorant); similarly, `schur_rebuild.py` and `low_rebuild.py` enforce the stricter fee bounds $J_\ast b \lt 1$ (degree $7$) or $J_\ast b \lt 6/5$ (degree $9$) and $J_\ast (b + (m-1)\tilde{D}(p_\ast , q)) \lt L$ via $D(p_\ast , -b) \le b$, while `schur3.py` uses a tail factor $10^7$ in place of $5 \cdot 10^6$, and in `pair.py` and `pair_recount.py` negative-tilt admissibility $4/25 \lt 7/43$ holds directly by exact integer comparison ($172 \lt 175$). Third, the polynomial verifiers enforce conservative caps on witness shape and magnitude (individual weights $v \le 2S$, total weight sum $\le 3S$, and term counts at most $30$ for degree-$7$ three-column witnesses, $50$ for degree-$7$ four- and five-column witnesses, and $120$ for degree-$9$ witnesses), which only narrow the class of accepted certificates.

### 8.3. Verification architecture, inventory, and reproduction

The public verification bundle resides in the `code/` directory of the release repository and contains $55$ files indexed in `SHA256SUMS.txt`: $43$ pure-standard-library Python modules and $12$ integer-only JSON witness files (`boot.json`, `diagonal.json`, `pair.json`, `retained.json`, `schur2.json`, `schur3.json`, `schur4.json`, `schur5.json`, `schur_low.json`, `stack.json`, `surface.json`, and `triple.json`), plus `SHA256SUMS.txt` itself. Table 5 lists all $15$ primary and independent recount pairs, their witness inputs, and their distinct algorithms and arithmetic.

| Pair name | Witness input | Primary algorithm / arithmetic | Independent recount / arithmetic |
| --- | --- | --- | --- |
| `general` | Embedded ints | `Fraction` checks (Thm. 6.4) | Pure-int cleared denominators |
| `construction` | Embedded ints | `Fraction` checks (Thm. 6.2, Prop. 6.3) | Pure-int cleared denominators |
| `barrier` | Embedded ints | `Fraction` checks (Thms. 7.6, 7.7) | Pure-int cross-multiplied checks |
| `retained` | `retained.json` | $101$-term $e^x$, $40$-term `atanh` ($10^{36}$, Thm. 3.2) | $32$-deg alt. $e^{-x/32}$, $6$-sqrt $\log$ ($10^{34}$), slope-directed cutoff |
| `boot` | `boot.json` | `elementary.py` rational profile (Thm. 3.5) | `root_bounds.py`, integer $(Mt, M^2 F(t))$ grid |
| `schur2` | `schur2.json` | 1D tangent/curvature + `ex` (Prop. 5.3) | Deg-$18$ Bernstein + $(1+u/2^{40})^{2^{40}}$ |
| `pair` | `pair.json` | 1D tangent/curvature + `ex` (Prop. 5.3) | Deg-$18$ Bernstein + $(1+u/2^{40})^{2^{40}}$ |
| `schur3` | `schur3.json` | Symbolic $q$-Bernstein, shift-transform, `floor_exp` ($2^{36}$, Prop. 5.6) | Cardinal interp., tensor Bernstein, deg-$9$ Taylor, `ln` |
| `triple` | `triple.json` | Symbolic $q$-Bernstein, shift-transform, `floor_exp` ($2^{36}$, Prop. 5.6) | Cardinal interp., tensor Bernstein, deg-$9$ Taylor, `ln` |
| `schur4` | `schur4.json` | `schur_family.py` + `floor_exp` ($2^{45}$, Prop. 5.7) | `schur_interpolate.py` + `schur_rebuild.py`, deg-$9$ `lower` |
| `schur5` | `schur5.json` | `schur_family.py` ($m=5$, unused in `stack.json`, Prop. 5.7) | `schur_interpolate.py` + `schur_rebuild.py`, deg-$9$ `lower` |
| `schur_low` | `schur_low.json` | `low_primary.py` + `low_translate.py` ($2^{45}$, Prop. 5.8) | `low_interpolate.py` + `low_rebuild.py`, deg-$9$ `lower` |
| `surface` | `surface.json` | `elementary.py` $(p^-, A^+)$ variant (Rem. 4.6) | `root_bounds.py` cleared-denom. `Band` |
| `diagonal` | `diagonal.json`, `surface.json` | `elementary.py` recursive midpoint cover (Rem. 4.6) | `root_bounds.py` `Band` + iterative barycentric traversal |
| `stack` | `stack.json`, `retained.json`, `boot.json` | `elementary.py` + `catalog.py` lower convex hull (Thm. 4.5) | `root_bounds.py` + `stack_pages.py` query-time secants |

**Table 5.** The $15$ primary and independent recount verifier pairs in `code/`. Each primary entry module *name*`.py` and its counterpart *name*`_recount.py` belong to disjoint module import graphs.

The $43$ Python modules partition into three disjoint sets: $20$ primary modules (`elementary.py`, `catalog.py`, `schur_family.py`, `low_primary.py`, `low_translate.py`, and the $15$ primary entry modules), $21$ recount modules (`root_bounds.py`, `stack_pages.py`, `schur_interpolate.py`, `schur_rebuild.py`, `low_interpolate.py`, `low_rebuild.py`, and the $15$ recount entry modules), and $2$ harness modules (`verify_all.py` and `negative_controls.py`). Static import-graph analysis confirms that the primary and recount module graphs have empty intersection. In particular, no recount module imports `elementary.py` or any primary helper; furthermore, the one-axis degree-$9$ shift helper `low_translate.py` is validated against binomial shift formulas at runtime inside `low_primary.py`.

Every Python module is capped at $120$ physical lines; the longest module is `low_primary.py` at $114$ lines. Static abstract-syntax-tree inspection of all $43$ modules establishes the following exact-arithmetic invariants:

- (1) zero `float` or `complex` literals occur anywhere, and zero `float`, `complex`, `eval`, or `exec` calls occur in computational code (the sole name reference to `float` and `complex` is the static literal ban inside `verify_all.py`);

- (2) zero `assert` statements occur, so verification is unaffected by `python -O`;

- (3) all imports from `math` are exact integer operations (`comb`, `factorial`, `isqrt`, `lcm`, and `prod`), with zero floating-point `math` functions;

- (4) all $173$ true-division (`/`) AST nodes across the $43$ modules consist of $159$ exact `Fraction` divisions, $12$ exact `Band` divisions, and $2$ `pathlib.Path` joins, with zero `int / int` floating-point divisions; and the sole negative exponent (`F(2)**(-k)` in `elementary.py`) acts on an exact `Fraction` base.

To reproduce the entire verification suite with standard Python $3.10$ or later, zero third-party packages, and zero network access, change into `code/` and run

The entry point `verify_all.py` performs four gates in sequence:

- (i) *Inventory and digest check:* hashes every regular file in `code/` other than `SHA256SUMS.txt`, rejects symlinks or unexpected directories (other than Python's `__pycache__`), and requires byte-for-byte agreement with the $55$-entry `SHA256SUMS.txt`.

- (ii) *Static syntax check:* enforces the $120$-line cap and bans floating-point/complex literals, `float`/`complex`/`eval`/`exec` calls, and `assert` statements across all $43$ modules.

- (iii) *Dual verification:* executes all $15$ primary and $15$ independent recount verifiers across up to four worker processes, requiring every check to return `True`.

- (iv) *Negative-control suite:* runs `negative_controls.py`, which applies $47$ distinct in-memory witness mutations covering all $15$ verification kinds ($2$ each for `general`, `barrier`, `pair`, `triple`, `schur2`, `schur3`, `schur4`, `schur5`; $3$ for `construction`; $4$ each for `boot`, `schur_low`, `surface`, `diagonal`; and $6$ each for `retained` and `stack`), bypassing the SHA-256 gate and requiring both the primary and recount implementations to raise `ValueError` on fresh deep copies of every mutated witness. Among these $47$ tests, $40$ perturb mathematical or structural inequalities directly, while the $7$ tests on the embedded scalar modules (`general`, `construction`, `barrier`) exercise their parameter-identity guards.

A full run typically completes in roughly two minutes on a standard desktop workstation (for example, $117.3$ seconds under Python $3.14$ in isolated `-B -S` mode).

Three operational and scope caveats must be kept clear. First, individual verifier modules are library modules exposing `check(*args)` without standalone command-line entry points; standalone calls to `diagonal.py` presuppose prior validation of `surface.json`, and standalone calls to `stack.py` or `stack_recount.py` presuppose prior validation of `retained.json`. Running `verify_all.py` enforces these prerequisites automatically. Second, an unsigned `SHA256SUMS.txt` manifest inside a distribution detects accidental corruption or file-inventory drift, but does not establish cryptographic provenance against simultaneous replacement of both files and digests; running `python -B -S verify_all.py` on a clean extraction avoids creating or reading stale `__pycache__` bytecode. Third, the verification programs certify finite exact inequalities only. They do not formalize the analytic proofs in Sections 2–7, do not enumerate graph colorings, do not produce an effective threshold $k_0$, and do not depend on the floating-point discovery search or on external references.

### 8.4. Independent clean-room verification

As an additional check independent of all $43$ modules in `code/`, three standalone pure-standard-library verification scripts were written from scratch directly from the mathematical definitions in Sections 3–5, sharing zero code and zero imports with `code/`. To avoid methodological correlation with both `elementary.py` and `root_bounds.py`, these clean-room checkers used a third exact transcendental engine based on $160$-bit dyadic Taylor series for $\exp$ and binary-normalized odd-series $\log$ with proven geometric remainders (interval widths below $10^{-40}$), paired with a certified $96$-bit $20$-term dyadic lower exponential for inner bivariate loops.

All three clean-room checkers passed with zero discrepancies:

- 1. *Bootstrapped profile (`boot.json`):* confirmed all $163$ rows and $165$ nodes from $0$ and $1/50$ to $10$, including exact heights $F(0) = 0.0198026373$, $F(4) = 2.503637927164$, and $F(10) = 3.427905901404$, contraction factor $c = 0.965 \lt 1$, the split into $85$ elementary-entropy rows and $78$ self-bounding rows, and strictly positive margins on every inequality (minimum margin exceeding $5.0 \cdot 10^{-9}$).

- 2. *Retained and stacked hierarchies (`retained.json` and `stack.json`):* confirmed all $1{,}764$ unit-width cells across levels $h = 1,2,3,4$ (including exact $F_3(1)$ and $F_4(1)$), all $95$ stages ($59$ level-$2$, $25$ level-$3$, and $8$ level-$4$ supports plus the $3$ diagonal stages at indices $84$, $93$, and $94$ with $117$, $78$, and $34$ leaves, respectively), and all $2{,}576$ leaves ($8{,}675$ unique projected leaf vertices). In every tree, leaf simplices had strictly positive affine determinants summing to the root determinant, confirming exact ordered-simplex coverage. The stage graph was confirmed strictly acyclic ($84$ earlier same-level joins, $976$ earlier level-$(h-1)$ references, zero forward or self-references, exact zero slack on $3$ level-$2$ convex-combination joins, and profile index $9$ unused on $0$ leaves), with strictly positive margins on all density, weight-split, price, and final-rate inequalities.

- 3. *All seven polynomial certificates (`schur2.json`, `pair.json`, `schur3.json`, `triple.json`, `schur4.json`, `schur5.json`, `schur_low.json`):* re-expanded every polynomial directly from raw monomials and permutations, confirming exact zero rational difference against raw permutation sums and buffer fees strictly below budget. Exhaustive subdivision certified $495$ one-dimensional Bernstein strips ($288$ across the two rows of `schur2.json` and $207$ across the two rows of `pair.json`) and $923{,}783$ two-dimensional squares ($13{,}001$ for `schur3.json`, $31{,}307 + 30{,}285$ for `triple.json`, $111{,}510$ for `schur4.json`, $161{,}699$ for `schur5.json`, $203{,}716$ for `schur_low.json` at $m=4$, and $372{,}265$ at $m=5$), with maximum observed subdivision depth $18$ against the depth caps $24$ and $25$.

In addition, adversarial tamper tests mutating `boot.json`, `stack.json`, and `pair.json` on disposable copies were rejected with stale digests by `verify_all.py` and, after recomputing digests, separately by the primary verifiers, the independent recount verifiers, and the clean-room checkers.

### 8.5. Acknowledgments, AI-assistance statement, and availability

The author directed the research and verification workflow, ran and checked the exact-arithmetic verification programs and the outputs of the audits by several AI models, and takes responsibility for the content. The constructions, analytic proofs, programs, and text were produced with AI systems (`GPT-6.3 Astra Pro`, `Gemini`, and `Claude`) and examined for errors in separate AI sessions, and the analytic proofs have not yet been checked line by line by a human mathematician. All finite numerical and polynomial inequalities in `code/` are verified independently from scratch by deterministic, pure-standard-library exact integer and rational arithmetic without relying on floating-point search outputs, and all analytic proofs are written out in full in Sections 2–7 for independent mathematical review. We make no claim of publication priority, peer review, or optimality.

The manuscript source, verification code, and witness data are publicly archived at <https://github.com/tee-20190/multicolor-diagonal-ramsey-bounds> (author ORCID: <https://orcid.org/0009-0002-8914-5603>). The verification code and scripts are released under the MIT License, the certificates, witness data, tables, and documentation are released under CC BY 4.0, and all rights are reserved for the manuscript.

## References

1. H. L. Abbott. Lower bounds for some Ramsey numbers. \em Discrete Mathematics, 2(4):289–293, 1972.
2. Paul Balister, Béla Bollobás, Marcelo Campos, Simon Griffiths, Eoin Hurley, Robert Morris, Julian Sahasrabudhe, and Marius Tiba. Upper bounds for multicolour Ramsey numbers. \em Journal of the American Mathematical Society, 39:765–780, 2026. Preprint arXiv:2410.17197 (2024).
3. Marcelo Campos, Simon Griffiths, Robert Morris, and Julian Sahasrabudhe. An exponential improvement for diagonal Ramsey. \em Annals of Mathematics, 203(3):869–932, 2026. Preprint arXiv:2303.09521 (2023).
4. Guantao Chen, Qiong Fan, and Chunxiang Wang. A new upper bound for diagonal Ramsey numbers $R(n,n)$. arXiv:2612.04894, 2026. December 2026, <https://arxiv.org/abs/2612.04894>.
5. David Conlon. On the Ramsey multiplicity of complete graphs. \em Combinatorica, 32(2):171–186, 2012.
6. David Conlon and Asaf Ferber. Lower bounds for multicolor Ramsey numbers. \em Advances in Mathematics, 378:107528, 2021. arXiv:2009.10458.
7. Daniil Demin. Simultaneous weighted books for multicolour diagonal Ramsey numbers. Zenodo, version 1.0.0, 2026. Unrefereed preprint, 23 December 2026, <https://doi.org/10.5281/zenodo.25552452>.
8. Paul Erdős. Some remarks on the theory of graphs. \em Bulletin of the American Mathematical Society, 53:292–294, 1947.
9. Paul Erdős. On the number of complete subgraphs contained in certain graphs. \em A Magyar Tudományos Akadémia Matematikai Kutató Intézetének Közleményei, 7(3):459–464, 1962.
10. Paul Erdős and George Szekeres. A combinatorial problem in geometry. \em Compositio Mathematica, 2:463–470, 1935.
11. Mahmoud Fakhry. A $23.501^k$ upper bound for three-colour Ramsey numbers and uniform off-diagonal improvements. Hexagon preprint 2612.06317v2, 2026. Unrefereed preprint using variable-weight descent and Lean 4 formalizations, 23 December 2026, <https://hexagonmath.org/2612.06317v2>.
12. Jacob Fox. There exist graphs with super-exponential Ramsey multiplicity constant. \em Journal of Graph Theory, 57(2):89–98, 2008.
13. A. W. Goodman. On sets of acquaintances and strangers at any party. \em The American Mathematical Monthly, 66(9):778–783, 1959.
14. Robert E. Greenwood and Andrew M. Gleason. Combinatorial relations and chromatic graphs. \em Canadian Journal of Mathematics, 7:1–7, 1955.
15. Mack Grenfell. Pooling prices in the diagonal Ramsey descent. Hexagon preprint 2612.04268v3, 2026. Unrefereed preprint and Lean 4 formalization, December 2026, <https://hexagonmath.org/2612.04268v3>.
16. Parth Gupta, Ndiamé Ndiaye, Sergey Norin, and Louis Wei. Optimizing the CGMS upper bound on Ramsey numbers. arXiv:2407.19026, 2024. <https://arxiv.org/abs/2407.19026>.
17. Sunghyeon Jo. An improved upper bound for multicolour Ramsey numbers. arXiv:2609.04596, 2026. <https://arxiv.org/abs/2609.04596>.
18. Jaehoon Kim and Hong Liu. Reading books with weights improves Ramsey upper bounds. arXiv:2612.22375v1, 2026. December 2026, <https://arxiv.org/abs/2612.22375>.
19. Hanno Lefmann. A note on Ramsey numbers. \em Studia Scientiarum Mathematicarum Hungarica, 22:445–446, 1987.
20. luca43-codex. Explicit diagonal Ramsey bounds for three, four and five colours. Is it solved?, iis:2612.01531, 2026. Unrefereed public note, December 2026, <https://isitsolved.com/journal/2612.01531/explicit-diagonal-ramsey-bounds-for-three-four-and-five>.
21. Younes Mouhib. multicolor-overlap-ramsey-bounds: Multicolor simultaneous subset-overlap theory, zero-mesh Farkas–Voronoi envelopes, and weighted-book Ramsey certificates. Zenodo, version 1.0.0, 2026. Unrefereed software deposit, 22 December 2026, <https://doi.org/10.5281/zenodo.25538927>.
22. Will Sawin. An improved lower bound for multicolor Ramsey numbers and a problem of Erdős. \em Journal of Combinatorial Theory, Series A, 188:105579, 2022. arXiv:2105.08850.
23. Toru Tanaka. Three simultaneous neighbourhoods and a machine-checked upper bound of $23.6^k$ for three-colour diagonal Ramsey numbers. Hexagon preprint 2612.05690v1; Palomar Registry PALOMAR-2026-12-22-000125, 2026. Unrefereed preprint and Lean 4 formalization, 22 December 2026, <https://hexagonmath.org/2612.05690v1>.
24. Andrew Thomason. A disproof of a conjecture of Erdős in Ramsey theory. \em Journal of the London Mathematical Society (2), 39(2):246–255, 1989.
25. Yuval Wigderson. An improved lower bound on multicolor Ramsey numbers. \em Proceedings of the American Mathematical Society, 149(6):2371–2374, 2021. arXiv:2009.12020.
26. Gang Yang and Yaping Mao. Multicolour Ramsey numbers and a conjecture of Morris. arXiv:2608.01962, 2026. Initially posted August 2026 as “New upper bound for multicolor Ramsey numbers” (v1); December 2026 revision (v3) referenced as reported in the preprint record, <https://arxiv.org/abs/2608.01962>.
