---
title: 'Randomized Methods in Linear Algebra'
---

A calculation may require only a sum of matrix entries or a few dominant directions. Computing an entire inverse or a full SVD can then do much more work than is needed. Random vectors let us estimate selected quantities through products and solves. We must specify what is random and how its error is measured.

We first estimate traces and diagonals from random probe vectors. We then compute low-rank approximations from the range of $\bA\boldsymbol{\Omega}$ for a random matrix $\boldsymbol{\Omega}$. Finally, we show how random sampling limits fill during Gaussian elimination on graph Laplacians, which produces a preconditioner for the conjugate gradient method.

# Trace and Diagonal Estimation

The trace of $\bA^{-1}$ and the diagonal of $\bA^{-1}$ appear as sums of variances in statistics, as effective resistances in graphs, and as sensitivities of linear models. Computing $\operatorname{diag}(\bA^{-1})$ exactly requires solving $\bA\bx=\be_i$ for every $i$. The estimators below use only products $\bz\mapsto\bA\bz$, or solves with $\bA$, applied to a few random vectors $\bz$.

Recall that for a real random variable $X$, its *expectation* $\mathbb{E}[X]$ is its probability-weighted mean and its *variance* is $\operatorname{Var}(X)=\mathbb{E}[(X-\mathbb{E}[X])^2]=\mathbb{E}[X^2]-\mathbb{E}[X]^2$; expectation is linear, and independent variables satisfy $\mathbb{E}[XY]=\mathbb{E}[X]\mathbb{E}[Y]$ and $\operatorname{Var}(X+Y)=\operatorname{Var}(X)+\operatorname{Var}(Y)$. For independent signs $z_i=\pm1$ with equal probability, $z_i^2=1$ whereas $\mathbb E[z_iz_j]=0$ for $i\neq j$. In a quadratic form, the diagonal contributions therefore survive averaging and the off-diagonal contributions cancel in expectation. A finite average still has random error. *Unbiased* means its expectation is correct, not that every sample is accurate.

::: {.exercise .check}
For $\bA=\begin{pmatrix}2&c\\c&3\end{pmatrix}$, list the values of $\bz^T\bA\bz$ for all four sign vectors. Compute their mean and variance. Explain why the mean is independent of $c$ although the uncertainty is not.
:::

::: {#thm-hutchinson name="Hutchinson’s Trace Estimator"}
Let $\bA\in\fR^{n\times n}$ be symmetric, and let $\bz\in\fR^n$ have independent entries with mean zero and variance one. Then $\mathbb{E}[\bz^T\bA\bz]=\operatorname{tr}(\bA)$. If the entries of $\bz$ are $\pm1$ with equal probability, then
$$
\operatorname{Var}(\bz^T\bA\bz)=2\Big(\|\bA\|_F^2-\sum_{i=1}^na_{ii}^2\Big).
$$
If the entries of $\bz$ are standard normal, then $\operatorname{Var}(\bz^T\bA\bz)=2\|\bA\|_F^2$.
:::

::: proofmap
Expand $\bz^T\bA\bz$ for unbiasedness; pair off-diagonal terms for $\pm 1$ variance, and use orthogonal invariance of Gaussians for normal variance.
:::

::: proof
Since $\mathbb{E}[z_i z_j] = \delta_{ij}$ by independence, zero mean, and unit variance,
$$
\mathbb{E}[\bz^T\bA\bz] = \sum_{i,j} a_{ij}\,\mathbb{E}[z_i z_j] = \sum_i a_{ii} = \operatorname{tr}(\bA).
$$

For independent $\pm 1$ entries ($z_i^2 = 1$), symmetry of $\bA$ gives the centered form $Z = \bz^T\bA\bz - \operatorname{tr}(\bA) = 2\sum_{i<j} a_{ij} z_i z_j$. Distinct unordered pairs $\{i,j\} \neq \{k,l\}$ satisfy $\mathbb{E}[z_i z_j z_k z_l] = 0$ (whether disjoint or sharing one index whose square is $1$, the remaining independent factors have zero mean), so
$$
\operatorname{Var}(Z) = \mathbb{E}[Z^2] = 4\sum_{i<j} a_{ij}^2 = 2\sum_{i\neq j} a_{ij}^2 = 2\Bigl(\|\bA\|_F^2 - \sum_{i=1}^n a_{ii}^2\Bigr)
$$
(see @hutchinson1990).

For standard normal $\bz$, diagonalize $\bA = \bQ\boldsymbol\Lambda\bQ^T$ and set $\bg = \bQ^T\bz$. Because the Gaussian density $\propto e^{-\|\bz\|_2^2/2}$ is orthogonally invariant, $\bg$ also has independent standard normal entries with $\mathbb{E}[g_i^2] = 1$ and $\mathbb{E}[g_i^4] = 3$ (by integration by parts), so $\operatorname{Var}(g_i^2) = 2$ and
$$
\operatorname{Var}(\bz^T\bA\bz) = \operatorname{Var}\!\Bigl(\sum_i \lambda_i g_i^2\Bigr) = 2\sum_i \lambda_i^2 = 2\|\bA\|_F^2.
$$
:::

::: {.exercise .check}
Show that Hutchinson’s estimator with $\pm1$ entries (@thm-hutchinson) is exact for every diagonal matrix. Then show that, for every symmetric matrix, its variance is at most that of the Gaussian estimator, with equality exactly when the diagonal of $\bA$ is zero.
:::

Averaging $k$ independent samples divides the variance by $k$. For a nonzero symmetric positive semidefinite matrix $\bA \neq \bzero$, $\operatorname{tr}(\bA) > 0$ and $\|\bA\|_F^2=\sum_i\lambda_i^2\leq(\sum_i\lambda_i)^2=\operatorname{tr}(\bA)^2$, so with Gaussian probes the relative standard deviation of the averaged estimate is at most $\sqrt{2/k}$. The error decreases like $k^{-1/2}$, independently of $n$, which is the usual Monte Carlo rate. One hundred probes therefore give a relative standard deviation of at most about fourteen percent, and the estimator is most useful when this accuracy is sufficient or when $\|\bA\|_F$ is much smaller than $\operatorname{tr}(\bA)$ [@hutchinson1990].

::: {#prp-diagonal-estimator name="Diagonal Estimator"}
Let $\bz_1,\dots,\bz_k$ be independent vectors with independent $\pm1$ entries, and let $\odot$ denote the entrywise product. Then
$$
\bd_k=\frac1k\sum_{l=1}^k\bz_l\odot(\bA\bz_l)
$$
satisfies $\mathbb{E}[\bd_k]=\operatorname{diag}(\bA)$.
:::

::: {.exercise .derive}
Expand entry $i$ of $\bz\odot(\bA\bz)$ in @prp-diagonal-estimator. Separate the diagonal term, use $z_i^2=1$, and take expectations. Derive the variance of this entry and show that averaging $k$ independent probes divides it by $k$.
:::

To estimate $\operatorname{diag}(\bA^{-1})$, we replace $\bA\bz_l$ by $\bA^{-1}\bz_l$ [@bekas2007]. One sparse factorization of $\bA$ is computed once, and each probe then costs one pair of triangular solves. For $k\ll n$, this replaces $n$ solves by $k$ solves. Bekas, Kokiopoulou, and Saad also use structured probe vectors that are orthogonal on blocks of the matrix, which removes the error from entries within those blocks.

# Randomized Low-Rank Approximation

By @thm-eckart-young, the best rank-$k$ approximation of $\bA$ is given by its truncated SVD. Computing the full SVD of a large matrix in order to keep a few singular triplets wastes almost all of the work. If the singular values decay, the dominant left singular vectors span most of the range of $\bA$. A product $\bA\boldsymbol{\omega}$ with a random vector $\boldsymbol{\omega}$ is a random combination of the columns of $\bA$, and it lies mostly in that dominant subspace. A few such products therefore span most of the dominant range.

::: {#def-randomized-svd name="Randomized SVD"}
Let $\bA\in\fR^{m\times n}$, let $k$ be the target rank, and let $p\geq 0$ be an oversampling parameter with $k+p\leq\min(m,n)$. If the sample matrix is rank deficient, retain only its independent orthonormal columns and adjust the reduced dimensions below.

1.  Draw $\boldsymbol{\Omega}\in\fR^{n\times(k+p)}$ with independent standard normal entries.

2.  Form $\bY=\bA\boldsymbol{\Omega}$ and compute its thin QR factorization $\bY=\bQ\bR$.

3.  Form $\bB=\bQ^T\bA\in\fR^{(k+p)\times n}$ and compute its SVD $\bB=\tilde{\bU}\bsigma\bV^T$.

4.  Return the approximate SVD $\bA\approx(\bQ\tilde{\bU})\bsigma\bV^T$, truncated to rank $k$ if required.
:::

::: {.exercise .derive}
Assume $\bA$ has rank exactly $k$ and the columns of $\bY$ in @def-randomized-svd span its range. Show that $\bQ\bQ^T\bA=\bA$, so the reduced SVD recovers the matrix exactly in exact arithmetic. For a matrix of larger rank, derive $\bA-\bQ\bB=(\bI-\bQ\bQ^T)\bA$. What error remains before any singular values of $\bB$ are discarded?
:::

The algorithm touches $\bA$ only through the two products $\bA\boldsymbol{\Omega}$ and $\bQ^T\bA$. For a dense matrix these cost $O(mn(k+p))$ flops, and for a sparse matrix $O(\operatorname{nnz}(\bA)(k+p))$. The QR factorization and the small SVD cost $O((m+n)(k+p)^2)$. Before the final truncation, the approximation error is $\|\bA-\bQ\bQ^T\bA\|$, because $\bQ\tilde{\bU}\bsigma\bV^T=\bQ\bQ^T\bA$. For Gaussian $\boldsymbol{\Omega}$ and oversampling $p \geq 2$, Halko, Martinsson, and Tropp prove that
$$
\mathbb{E}\,\|\bA-\bQ\bQ^T\bA\|_F
    \leq\Big(1+\frac{k}{p-1}\Big)^{1/2}\Big(\sum_{j>k}\sigma_j^2\Big)^{1/2}
$$
[@halko2011]. The second factor is the error of the truncated SVD, so the randomized method loses at most the first factor in expectation. With $p=k+1$, that factor is $\sqrt2$.

::: {.remark name="Slowly decaying singular values"}
When the singular values decay slowly, the range of $\bA\boldsymbol{\Omega}$ contains significant components from the trailing singular vectors. Replacing $\bY=\bA\boldsymbol{\Omega}$ by $\bY=(\bA\bA^T)^q\bA\boldsymbol{\Omega}$ multiplies the $j$th singular direction by $\sigma_j^{2q+1}$ and suppresses the trailing directions, exactly as in power iteration (@def-power-iteration). In floating-point arithmetic, the columns are orthonormalized after each multiplication, because the powers otherwise become numerically dependent [@halko2011].
:::

# Random Sampling in Gaussian Elimination

[Symmetric Positive Definite Matrices](positive-definite.md) showed that eliminating a vertex joins all of its neighbors into a clique, and that the resulting fill makes sparse Cholesky expensive on large meshes. For an undirected graph with symmetric nonnegative edge weights $w_{ij}=w_{ji}$ ($w_{ii}=0$) and degrees $d_i=\sum_j w_{ij}$, the graph Laplacian $\bL=\bD-\bW$ satisfies $\bL\mathbf{1}=\bzero$ and the positive semidefinite quadratic form $\bx^T\bL\bx=\sum_{i<j}w_{ij}(x_i-x_j)^2$ (studied systematically in [Spectral Graph Theory, Diffusion Maps, and Graph Laplacians](graphs.md)). For such a Laplacian, the elimination clique has an explicit form, and random sampling can replace it by a sparse graph that is correct on average.

::: {#prp-laplacian-elimination name="Elimination in a Graph Laplacian"}
Let $\bL=\bD-\bW$ be the Laplacian of a connected undirected graph on $n\geq 2$ vertices with symmetric nonnegative weights $w_{ij}=w_{ji}$, zero diagonal $w_{ii}=0$, and degrees $d_i=\sum_j w_{ij}$. Eliminating vertex $v$ produces a Schur complement that is again a graph Laplacian. Its graph is the graph of $\bL$ with $v$ removed, plus an edge of weight $w_{iv}w_{jv}/d_v$ between each pair of neighbors $i,j$ of $v$.
:::

::: proof
Order vertex $v$ first and partition $\bL = \begin{pmatrix}d_v & \br^T \\ \br & \bB\end{pmatrix}$ with $r_i = -w_{iv}$. Connectivity and $n \geq 2$ ensure $d_v > 0$, so the Schur complement $\bS = \bB - \br\br^T/d_v$ is well-defined and symmetric. For distinct remaining vertices $i,j$,
$$
s_{ij} = -w_{ij} - \frac{(-w_{iv})(-w_{jv})}{d_v} = -\left(w_{ij} + \frac{w_{iv}w_{jv}}{d_v}\right) \leq 0,
$$
which adds weight $w_{iv}w_{jv}/d_v$ to every neighbor pair of $v$ (and $0$ otherwise).

Removing column $v$ from row $i$ of $\bL$ leaves row sum $w_{iv}$ in $\bB$, while
$$
\sum_j \frac{r_i r_j}{d_v} = \frac{w_{iv}}{d_v} \sum_j w_{jv} = w_{iv},
$$
so every row of $\bS$ sums to zero. Hence each diagonal entry equals the sum of its incident edge weights, making $\bS$ the claimed graph Laplacian.
:::

::: {#prp-sampled-clique name="An Unbiased Sparse Replacement for the Clique"}
Let vertex $v$ have neighbors $1,\dots,\delta$ with weights $w_i=w_{iv}$ and $d=\sum_iw_i$. For each neighbor $i$, draw one neighbor $j$ with probability $w_j/d$ and, if $j\neq i$, add an edge between $i$ and $j$ with weight $w_i/2$. The Laplacian of the resulting graph of at most $\delta$ edges has expected value equal to the Laplacian of the clique in @prp-laplacian-elimination.
:::

::: proof
Set $\bL_{ij} = (\be_i - \be_j)(\be_i - \be_j)^T = \bL_{ji}$ for $i \neq j$ and $\bL_{ii} = \bzero$ (matching self-selection). Draw $i$ selects $j$ with probability $w_j/d$, contributing $(w_i/2)\bL_{ij}$. By linearity of expectation, the expected total Laplacian is
$$
\sum_{i=1}^\delta \sum_{j=1}^\delta \frac{w_j}{d}\cdot\frac{w_i}{2}\bL_{ij}
    = \sum_{i<j} \frac{w_i w_j}{d}\bL_{ij},
$$
since $i = j$ terms vanish and each unordered pair $i < j$ receives equal contributions from draws $i$ and $j$. This matches the elimination clique of @prp-laplacian-elimination, with at most $\delta$ sampled edges.
:::

::: {.exercise .check}
Verify @prp-sampled-clique for a vertex with three neighbors of weights $1$, $2$, and $3$ by listing every outcome of the sampling and its probability.
:::

An unbiased clique replacement does not by itself control the accumulated error or guarantee a useful preconditioner. A single sample may even disconnect the graph. A full approximate-elimination solver therefore needs concentration estimates—probabilistic bounds showing that a random sum stays close to its expectation with high probability—and a carefully designed sampling scheme. For a connected Laplacian, the solve is restricted to the subspace orthogonal to $\mathbf1$, or one vertex is grounded, since the full matrix is singular. Kyng and Sachdeva use a refinement of this sampling, eliminate the vertices in random order, and prove that the resulting solver reaches relative accuracy $\varepsilon$ in $O(m\log^3n\log(1/\varepsilon))$ expected time for a graph with $m$ edges [@kyngsachdeva2016]. Practical implementations eliminate vertices in minimum-degree order, which reduces fill further but is not covered by the proof.

# Further Exercises

::: {.exercise .compute}
Let $\bA$ be the one-dimensional Poisson matrix (@def-discrete-laplacian-1d) with $n=1000$. Estimate $\operatorname{tr}(\bA^{-1})$ with $k=10,100,1000$ probes using @thm-hutchinson and one Cholesky factorization. Plot the relative error against $k$ on logarithmic axes and compare the slope with $-1/2$.
:::

::: {#exr-randomized-exercises .compute}
Construct a $1000\times500$ matrix with singular values $\sigma_j=2^{-j}$ and random singular vectors. Apply @def-randomized-svd with $k=20$ and $p=0,5,20$, and compare $\|\bA-\bQ\bQ^T\bA\|_2$ with $\sigma_{21}$. Repeat with $\sigma_j=j^{-1/2}$, with and without one step of the power iteration in the remark.
:::

::: reading
Halko, Martinsson, and Tropp provide a comprehensive survey of randomized algorithms for low-rank matrix approximation [@halko2011]. Hutchinson introduced the sign-probe trace estimator [@hutchinson1990], and Kyng and Sachdeva develop approximate Gaussian elimination for graph Laplacians [@kyngsachdeva2016].
:::
