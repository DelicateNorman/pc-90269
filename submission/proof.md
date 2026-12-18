# Trails and the high-temperature exclusion for blue-cluster imbalance

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Physics Commons PC-90269 — Partial result

## 1. Result

For the fair unit couplings of the question, in **every** selected periodic joint limit,
$$
 (2d-1)\beta^2\le 7/10 \quad\Longrightarrow\quad D_+=D_- \ \text{almost surely}.
$$
Here $D_\pm$ are the spatial densities of all sites in infinite blue clusters with the indicated overlap sign, in Pei's formulation [1, Hypothesis 6.5]. This extends the range $309/500$ in our proposal [2]. It does not decide whether imbalance occurs somewhere outside the exclusion region.

We prove a finite graph bound. For a finite loopless graph $G$ (distinct parallel edges allowed), zero field and independent symmetric unit couplings, let
$$
 c_G(S)=\mathbb E_J\langle\sigma_S\rangle_{G,J}^2,\qquad
 \sigma_S=\prod_{x\in S}\sigma_x ,
$$
where the Ising weight is proportional to $\exp(\beta\sum_{ij}J_{ij}\sigma_i\sigma_j)$. Fix a degree bound $\Delta\ge4$, put $D=\Delta-1$, $\alpha=999/1000$. If $D\beta^2\le7/10$ then for distinct $x,y$,
$$
 c_G(\{x,y\})\le 3\sum_{\gamma:x\to y\ {\rm trail}}
        (\alpha/D)^{|\gamma|} .\tag{1}
$$
A trail here is a walk without edge repetition, allowed to revisit vertices. The same estimate holds for any fixed symmetric iid coupling law with $\mathbb E\exp(\eta|J|)<\infty$ for some $\eta>0$ and $s_2=\mathbb E J^2>0$, for all sufficiently large $\Delta$ depending on that law and $D\beta^2 s_2\le7/10$.

Pei's vertex expansion [1, (33)–(34)] sums over odd subsets of a star. In [2] we improved the single-edge coefficient using a projection, but still paid the full sum of the odd coefficients at every step. Here a branch of size $2j+1$ can cost $2^j$ times the product bound for its edges. We pay for this by counting the different Euler traversals of a **completed** expansion. This change in how the recursion is summed is essential to the new bound.

## 2. From a star to a trail

Delete a vertex $u$ of an induced graph $H$. Suppose for every odd $B$ away from $u$ we have
$$
 c_H(\{u\}\cup B)\le
 \sum_{|A|\ \mathrm{odd}}w_{|A|}\,c_{H-u}(B\triangle\partial A),\tag{2}
$$
where $A$ ranges over subsets of incident edges and $\partial A$ consists of neighbors occurring with odd multiplicity. At the initial step assume $w_k\le3(\alpha/D)^k$ for degrees at most $\Delta$. At subsequent steps, for degrees at most $D$, require only
$$
 w_k\le 2^{(k-1)/2}(\alpha/D)^k . \tag{3}
$$
All weights are nonnegative. We show these assumptions give (1).


Start with sources $\{x,y\}$, deleting $x$ first. Thereafter, whenever the current source set is nonempty, delete its first member other than $y$ in a fixed total order. The set stays even by (2), so this is always possible. A branch with no available odd choice contributes zero. Stop at the empty set, with value one.

In a completed history record only the selected edges, labeling parallel copies. They are distinct since their star center is deleted at selection. The current sources on undeleted vertices are the original sources toggled by incidences of selected edges. Each deleted vertex finishes with the required parity, so the final edge set has exactly $x,y$ odd. It is connected on its incident vertices: each deletion after $x$ is at a new vertex with at least one previously selected edge reaching it. This also explains the residual degree bound $D$. Given the final support we can reconstruct the history: at the prescribed vertex take all support edges to still present neighbors and update the sources. Thus there is no extra multiplicity of histories.

Suppose there are $p$ deletions and $m=p+2h$ selected edges, so $h$ is the sum of $(k-1)/2$ over the choices. Direct edges as selected, away from the deleted vertex. The $p-1$ later deleted vertices each receive at least one edge, as does $y$. Every other incident but never deleted vertex receives at least two, since its degree is even. Their number $j$ is thus at most $h$. With $V=p+1+j$ incident vertices,
$$
 m-V+1=2h-j\ge h.
$$

**Counting lemma.** A connected $m$-edge graph on $V$ vertices with just $x,y$ odd has at least $2^{m-V+1}$ different Euler trails from $x$ to $y$.

Add one distinguished edge from $y$ back to $x$ to get a connected even multigraph. We count pairings of edge ends at each vertex that form a single circuit. Each gives a distinct ordered trail by following the distinguished edge in the specified direction and deleting it from the tour.

Until all degrees are two, pick deterministically a vertex $v$ of degree at least four and a particular incident end. Pair it with a second end at $v$, splicing the two edges into one between their other endpoints. Loops are allowed during this procedure and their ends are distinguished. At most **one** partner is forbidden if we insist on keeping a connected graph on the same vertices and not closing a separate circuit. Indeed the incident ends are grouped by components of the graph with $v$ removed, with each loop forming its own group of size two. Each component group is nonempty and even by the degree sum. Joining ends from different groups attaches their outside parts to each other, and each still has a connection to $v$ (for a loop, its remaining end is at $v$). Within one group connectivity is preserved unless it has just two ends. In that case the other end of the group is the only forbidden choice. This includes pairing a loop to itself, which would close that loop.

At least two choices thus remain. Each step lowers the edge count by one, keeping all degrees even and positive. There are $m+1-V$ steps until a connected graph of degree two, which has the single circuit pairing. Spliced ends that remain available retain their original labels, so distinct branches of this procedure prescribe distinct pairings. This proves the lemma.

By (3) the weight for the support is at most $3\cdot2^h(\alpha/D)^m$. The counting lemma pays the factor $2^h$, and different supports have disjoint sets of trails. Summing gives (1).


## 3. Projection with a padded star

For a star of size $d_0$ represent the incident couplings as independent signs $\epsilon_i$ times magnitudes $W_i$. Write $y_i$ for the other endpoints and $\mu$ for the cavity Gibbs expectation on $H-u$. Put $a_i=\beta W_i$, $h=\sum_i a_i\epsilon_i\sigma_{y_i}$. Summing $\sigma_u$ gives, as in [1],
$$
 \langle\sigma_u\sigma_B\rangle_H
 =\frac{f(\epsilon)}{\mu(\cosh h)},\qquad
 f=\sum_{|A|\ \mathrm{odd}}\epsilon_A s_A\mu(\sigma_{B\triangle\partial A}),
 \quad s_A=\prod_{i\in A}\sinh a_i\prod_{i\notin A}\cosh a_i .
$$
By orthogonality and $\mu(\cosh h)\ge1$, one choice of coefficients in (2) is
$$
 w_k=a^k b^{d_0-k},\qquad
 a=\mathbb E\sinh^2(\beta W),\quad b=\mathbb E\cosh^2(\beta W)=1+a . \tag{4}
$$


At a noninitial step pad the degree from $d_0\le D$ to $D$ with fresh private leaves and independent couplings of the same law. This does not change the correlation for any fixed realization: summing a leaf gives $2\cosh(\beta W)$ independent of its parent's spin. After deleting $u$, an odd-set choice containing any new edge gives zero correlation since its free leaf occurs once. Discard these terms. Thus we may use bounds obtained at exactly $D$, including their sign averages, for every residual star.

We adapt [2, star.md]. Put
$$
 T=1200/421,\qquad K(v)=(1+v+v^2/3)^{-1},\qquad
 M=\mathbb E_\epsilon\frac{\epsilon\epsilon^{\mathsf T}}
  {T-K((\sum_i a_i\epsilon_i)^2)},\qquad
 q=T-\frac{1}{\lambda_{\max}(M)} .
$$
Here $0\le q\le1$ by sign orthogonality and $0<K\le1$. Given the magnitudes, we can multiply the singleton squared coefficients by $q$ and all higher ones by $T$. Indeed
$$
 [\mu(\cosh h)]^{-2}\le\mu(\operatorname{sech}^2 h)\le\mu(K(h^2))
$$
by Jensen and the positive series for $\cosh^2$. For each fixed cavity-spin configuration change the signs by $\epsilon_i\mapsto\epsilon_i\sigma_{y_i}$, preserving uniform measure and the linear sign subspace. For any function $F$ of the signs after this change and any unit vector $b'$ use Cauchy–Schwarz with $p=T-K((\sum a_i\epsilon_i)^2)$:
$$
 |\mathbb E_\epsilon F(b'\cdot\epsilon)|^2
 \le \mathbb E_\epsilon(pF^2)\,{b'}^{\mathsf T} M b'.
$$
The supremum on the left gives the squared norm of the linear projection. Subtract its lower bound on $\mathbb E_\epsilon(pF^2)$ from $T\mathbb E_\epsilon F^2$, taking $F$ to be the transformed $f$. Now average the cavity spins, then magnitudes and remaining couplings. Thus (2) holds with
$$
 w_1=\mathbb E_W[q\,s_{\{1\}}^2],\qquad
 w_k=T a^k b^{D-k}\quad(k\ge3\text{ odd}). \tag{5}
$$
The exchangeability used here is only that of the star magnitudes, not of neighboring spins.

## 4. Unit couplings

Write $x=D\beta^2\le x_*=7/10$. Formula (4) at the initial step is at most
$e^{(D+1)\beta^2}\beta^{2k}\le3(\alpha/D)^k$
since $D\ge3$, $\cosh t\le e^{t^2/2}$ and $\tanh t\le t$ for $t\ge0$. Similarly the higher coefficients of (5) satisfy
$$
 D^k w_k\le T e^{x_*} x_*^k\le 2^{(k-1)/2}\alpha^k\quad(k\ge3)
$$
by $T e^{x_*}x_*^3<2\alpha^3$ and $x_*<\alpha$.


### The singleton is worst at the stated endpoint

For equal magnitudes $M$ has constant diagonal and constant nonpositive off-diagonal: with $S_j$ a sum of $j$ independent fair signs, the off-diagonal is
$$
 \frac{\mathbb E[(S_D^2-D)/(T-K(x S_D^2/D))]}{D(D-1)}\le0
$$
by negative covariance. So the direction $(1,-1,0,\ldots)/\sqrt2$ attains the top eigenvalue. Its squared linear form selects opposite first signs, giving
$$
 \lambda_{\max}(M)=m_D(x)=\mathbb E\frac1{T-K(x S_{D-2}^2/D)},\qquad q_D(x)=T-1/m_D(x).
$$
We need $D w_1=Dq_D(x)\sinh^2\beta\cosh^{2D-2}\beta$. This is nondecreasing in $x$. To prove it, put $v=xS_{D-2}^2/D$ and $Y=1/(T-K(v))$. First $q_D=\mathbb E[YK]/\mathbb E Y\ge\mathbb E K(v)\ge K(x_*)$ by positive covariance and Jensen ($K$ is decreasing and convex on the positive axis). Also $-vK'(v)\le2K(v)(1-K(v))\le1/2$. Hence, for $a_0=1/T,b_0=1/(T-1)$,
$$
 -x q_D'(x)\le\frac{\mathbb E Y^2}{2(\mathbb E Y)^2}
 \le\frac{(a_0+b_0)^2}{8a_0 b_0}<K(x_*).
$$
Use $(Y-a_0)(Y-b_0)\le0$ and maximize the resulting rational function of $\mathbb E Y$. Thus $xq_D(x)$ is increasing. The other factor $(\sinh\beta/\beta)^2\cosh^{2D-2}\beta$ is increasing too, with the value at zero by continuity.


### A rational certificate for all degrees

At $x=x_*$ we have
$$
 D w_1\le \frac{q_D(x_*) x_* e^{x_*}}{1+y+y^2/2},
 \qquad y=\frac{2x_*}{3D}.
$$
Indeed $\sinh t/t\le e^{t^2/6}$ by coefficient comparison and $e^y\ge1+y+y^2/2$. By partial fractions with this choice of $T$,
$$
 m_D=\frac1T+\frac{30}{11T^2}\left(R_{19/20}-R_{41/20}\right),
 \qquad R_a=\mathbb E (a+x_* S_{D-2}^2/D)^{-1}.
$$
As in [2, certificate.md], $R_a$ is the fraction with successive denominators $a,1,a,1,\ldots$ and positive-sign numerators
$$
 b_j=x_* j\max(0,1-(j+1)/D),\qquad
 R_a=\frac1{a+\dfrac{b_1}{1+\dfrac{b_2}{a+\cdots}}}.
$$
Indeed on symmetric sign functions the multiplication matrix for $\sqrt{x_*/D}S_{D-2}$ has off-diagonals $\sqrt{b_j}$ and diagonal zero in the orthonormal basis of normalized level sums of distinct sign products. This follows by counting additions and deletions of one index. Call this matrix $L$. The top-left entry of $(\sqrt a\,I+iL)^{-1}$ is $\sqrt a\,R_a$ by symmetry. Elimination from the bottom gives the fraction with plus signs after rescaling alternate levels.


In **bound.py** start at $l=3$, take $h=\min(4999,l+\lfloor l/20\rfloor)$, cover $[l,h]$ then start at $h+1$ until reaching 5000; include $[5000,\infty)$. For the first resolvent use 24 numerators (upper truncation), with odd $j$ evaluated at $l$ and even $j$ at $h$. For the second use 23 (lower truncation), reversing endpoints. This follows from alternation of monotonicity at each reciprocal, including the omitted nonnegative tail. Use $1/\infty=0$. The resulting upper bound on $m_D$ gives an upper bound on $q_D$; evaluate $y$ at $h$ and bound $e^{x_*}$ by its degree-16 Taylor sum plus twice the next term. The largest bound in these 122 boxes is below $.9989<\alpha$. This proves (3) and hence (1) for the given couplings.


## 5. Symmetric iid couplings at high degree

Fix the law in Section 1. We prove uniformity by considering arbitrary sequences $D\to\infty$, $D\beta^2 s_2\le x_*$, passing to a subsequence on which $D\beta^2 s_2\to x\in[0,x_*]$. We have $Da\to x$, $b^D\to e^x$ by Taylor expansion with the exponential moment. Thus (4) at the root and (5) for $k\ge3$ give the required bounds eventually, even when $k$ grows: $D a/b<\alpha$, $b^{D+1}<3$ and $T b^D(D a/b)^3<2\alpha^3$ hold eventually by the strict endpoint inequalities. It remains to bound $D w_1$.

First consider deterministic triangular arrays of magnitudes with
$\sum_i a_i^2\to x$ and $\max_i a_i\to0$. Define $F(s)=1/(T-K(s^2))$. The diagonal of $M$ converges to
$$
 m(x)=\mathbb E F(\sqrt x Z),\qquad Z\text{ standard normal},
$$
by the triangular array central limit theorem (or by expanding the product of characteristic functions $\prod_i\cos(t a_i)$, also valid at $x=0$). For $i\ne j$,
$$
 M_{ij}=a_i a_j\left(\mathbb E F''(\sqrt x Z)+o(1)\right)
$$
uniformly in the pair. In fact averaging first over those signs gives the centered mixed difference divided by four; integrate $F''$ over $[-a_i,a_i]\times[-a_j,a_j]$ with argument the remaining sum plus the two integration variables. Since $F''$ is bounded and uniformly continuous, the expectation in the integrand differs uniformly by $o(1)$ from its value for the full sign sum. The formula also holds for zero entries.

For $x>0$ the limiting second derivative expectation is
$\mathbb E[(Z^2-1)F(\sqrt x Z)]/x\le0$ by Gaussian integration by parts and negative covariance. For $x=0$ it is nonpositive by the maximum at zero. The error matrix with entries bounded by $o(1)|a_i a_j|$ has norm $o(1)$ by Cauchy–Schwarz. The diagonal of the indicated rank-one correction is negligible too, by the maximum assumption. Thus $\lambda_{\max}(M)\to m(x)$: the rank-one term is negative semidefinite and the diagonal alone gives the matching lower bound.


For the random magnitudes both array conditions hold in probability by the law of large numbers and the exponential tail. Hence $q\to q_\infty(x)=T-1/m(x)$ in probability, for example by the almost sure subsequence criterion. There is no independence assumption between $q$ and $s_{\{1\}}^2$: the latter after multiplication by $D$ is bounded in $L^2$ along the tail since
$$
 D^2\mathbb E\sinh^4(\beta W)\,\big(\mathbb E\cosh^4(\beta W)\big)^{D-1}
 =D^2 O(\beta^4)(1+O(\beta^2))^{D-1}=O(1).
$$
Here the exponential moment supplies all needed domination for small $\beta$. Therefore
$$
 D w_1\longrightarrow q_\infty(x)\, x e^x\le .9989.
$$
For the last inequality simply take the unit-coupling estimate of Section 4 at $\beta=\sqrt{x/D}$ and pass to the limit using the deterministic-array calculation. The strict gap to $\alpha$ rules out every sequence of violations. This argument gives no explicit degree threshold for the general law.

## 6. Susceptibility and balance

At most $\Delta D^{m-1}$ trails of length $m\ge1$ start at a given point, since immediate reversal is forbidden. Hence for $1\le\lambda<1/\alpha$, in the ranges of Section 1,
$$
 \sup_x\sum_y \lambda^{\operatorname{dist}(x,y)} c_G(\{x\}\triangle\{y\})
 \le 1+3\frac{\Delta}{D}\frac{\alpha\lambda}{1-\alpha\lambda}.
$$
Work by connected components since correlations between components vanish. In particular we may take $\lambda=2001/2000$.


On the nearest-neighbor torus use $\Delta=2d$ for $d\ge2$. For $d=1$ use the same trail expansion with the elementary bound (4) at **every** step: residual degree at most one, singleton weight at most $\sinh^2\sqrt{.7}<1$ (also from the exponential series), so the weighted row is bounded for some $\lambda>1$. There is only a bounded cost at the first step. This handles the unit-coupling statement in all dimensions.

In finite volume, for independent replicas at the same disorder,
$$
 \mathbb E[q_x q_y]=\mathbb E_J\langle\sigma_x\sigma_y\rangle^2\ge0,\qquad
 q_x=\sigma_x\tau_x .
$$
Local convergence along any chosen subsequence preserves these identities as limits of the correlations; no conditional independence is required after passing to the limit. Sum first over fixed boxes, then increase them to get finite susceptibility. The expected square of the mean overlap in any cube is bounded by the row bound divided by the volume. Thus the spatial overlap vanishes almost surely by the ergodic theorem. Pei [1, Corollary 6.4] gives $D_+=D_-$ almost surely (see also [3, Theorem 1]); this does not require passing infinite-cluster indicators through local convergence. This finishes the proof.

## References

1. Y. R. Pei, [Towards the spin-glass transition in finite dimensions via blue percolation](https://arxiv.org/pdf/2609.22301v2), Section 5, especially Proposition 5.1 and (33)–(34); Corollary 6.4 and Hypothesis 6.5.
2. X. Zhang and Z. Cui, [PC-90269 proposal #2628](https://github.com/OpenRSI-Foundation/physics-commons/issues/2628), [pinned earlier materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/cee71e0dc40252702162e8a7f2ac8de4db7bdb62/bluebalance), especially star.md, certificate.md and balance.md.
3. Y. R. Pei, [Blue-Cluster Density Imbalance Characterizes Overlap Order in the Edwards–Anderson Spin Glass](https://doi.org/10.5281/zenodo.24455534), Theorem 1.

