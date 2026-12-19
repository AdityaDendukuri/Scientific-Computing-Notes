---
title: 'Spectral Graph Theory, Diffusion Maps, and Graph Laplacians'
---

A graph records which pairs of vertices interact and how strongly. A scalar value at each vertex can describe a temperature, a signal, or a quantity attached to an observation. The graph Laplacian compares each value with those of its neighbors, and its quadratic form sums squared differences across edges.

This single algebraic structure unifies four tools used across data analysis and physical modeling: algebraic connectivity and spectral clustering from the Laplacian’s lowest eigenvectors, nonlinear manifold coordinates from a normalized random walk (diffusion maps), permutation- and isometry-invariant spectral fingerprints for particle configurations, and log-slope diagnostics for choosing the Gaussian affinity bandwidth.

# Graph Matrices and the Laplacian

::: {#def-graph-adjacency-degree name="Adjacency and Degree Matrices"}
For a weighted undirected graph $G=(V,E)$ with vertex set $V=\{1,\dots,n\}$ ($n\geq2$), take the edge set $E$ to consist of unordered pairs $\{i,j\}$ ($i\neq j$) carrying strictly positive weights $w_{ij}=w_{ji}>0$:

- **Adjacency $\bA$:** $A_{ij} = w_{ij} > 0$ if $\{i,j\} \in E$, and $A_{ij} = 0$ otherwise (in particular, $A_{ii} = 0$).

- **Degree $\bD$:** Diagonal matrix with entries $D_{ii} = d_i = \sum_{j=1}^n A_{ij}$.
:::

::: {#def-graph-laplacian name="Unnormalized Graph Laplacian"}
Using $\bA$ and $\bD$ from @def-graph-adjacency-degree, the unnormalized graph Laplacian is
$$
\bL = \bD - \bA.
$$
For any signal $\bx \in \fR^n$ on the vertices, $\bL$ acts as a discrete Laplace operator:
$$
(\bL \bx)_i = \sum_{j:\,\{i,j\}\in E} w_{ij} (x_i - x_j).
$$
The associated quadratic form satisfies
$$
\bx^T \bL \bx = \frac{1}{2} \sum_{i,j=1}^n A_{ij} (x_i - x_j)^2 = \sum_{\{i,j\} \in E} w_{ij} (x_i - x_j)^2.
$$
:::

::: example
For the path $1$–$2$–$3$ with unit edge weights ($E = \{\{1,2\},\{2,3\}\}$), the middle vertex has degree two and the endpoints have degree one. By @def-graph-laplacian, its Laplacian is
$$
\bL=\begin{pmatrix}1&-1&0\\-1&2&-1\\0&-1&1\end{pmatrix}.
$$
For values $\bx=(a,b,c)^T$, its quadratic form is $(a-b)^2+(b-c)^2$. A constant signal has zero energy. A jump across either edge has positive energy.
:::

::: {.exercise .check}
Derive this quadratic form by multiplying out $\bx^T\bL\bx$. Replace the weight of edge $\{2,3\}$ by $\varepsilon>0$ and repeat. Evaluate the form on $(1,1,-2)^T$. How does the energy change as the second edge becomes weak?
:::

::: {#prp-graph-laplacian-psd name="Laplacian Positive Semidefinite"}
For an undirected graph with positive edge weights (@def-graph-adjacency-degree), the Laplacian $\bL$ of @def-graph-laplacian is symmetric positive semidefinite, and $\bL\mathbf{1}=\bzero$.
:::

::: proof
Since $\bA = \bA^T$ and $\bD$ is diagonal, $\bL = \bD - \bA = \bL^T$. By @def-graph-adjacency-degree and @def-graph-laplacian, splitting $\sum_i d_i x_i^2 = \sum_{i,j} A_{ij}x_i^2$ into halves and swapping indices in one half (using $A_{ij} = A_{ji}$) gives
$$
\bx^T \bL \bx
    = \frac{1}{2}\sum_{i,j=1}^n A_{ij}(x_i^2 + x_j^2 - 2x_i x_j)
    = \frac{1}{2}\sum_{i,j=1}^n A_{ij}(x_i - x_j)^2
    = \sum_{\{i,j\}\in E} w_{ij}(x_i - x_j)^2 \geq 0,
$$
as $w_{ij} > 0$ and each unordered edge appears twice in the double sum. Thus $\bL$ is positive semidefinite. Finally, $(\bL\mathbf{1})_i = d_i - \sum_{j=1}^n A_{ij} = 0$ for every $i$, so $\bL\mathbf{1} = \bzero$.
:::

::: {#thm-graph-spectral-properties name="Spectral Properties of the Graph Laplacian"}
Let the eigenvalues of the graph Laplacian $\bL$ (@def-graph-laplacian) be ordered as $0 = \lambda_1 \leq \lambda_2 \leq \dots \leq \lambda_n$.

1.  $\lambda_1 = 0$ with eigenvector $\bv_1 = \mathbf{1}$.

2.  The multiplicity of eigenvalue $0$ equals the number of connected components of $G$.

3.  The second smallest eigenvalue $\lambda_2$ is the algebraic connectivity (Fiedler value). It satisfies $\lambda_2 > 0$ if and only if $G$ is connected.
:::

::: proof
By @prp-graph-laplacian-psd, $\bL$ is real symmetric positive semidefinite with $\mathbf{1} \in \ker(\bL)$, so its eigenvalues are real and nonnegative with $\lambda_1 = 0$, and algebraic and geometric multiplicities coincide.

If $\bx \in \ker(\bL)$, then
$$
0 = \bx^T\bL\bx = \sum_{\{i,j\}\in E} w_{ij}(x_i - x_j)^2.
$$
Since every $w_{ij} > 0$, $x_i = x_j$ across every edge, so $\bx$ is constant on each connected component. Conversely, any vector constant on each component satisfies $(\bL\bx)_i = 0$ for all $i$ and lies in $\ker(\bL)$. The component indicator vectors have disjoint nonempty supports and span all such vectors, so they form a basis of $\ker(\bL)$. Hence the multiplicity of $0$ equals the number of connected components, and $\lambda_2 > 0$ iff $\dim\ker(\bL) = 1$, i.e., iff $G$ is connected.
:::

::: {.exercise .check name="Path graph Laplacian spectrum"}
For a three-node unweighted path graph $1$–$2$–$3$, write down $\bA$ and $\bL$. Compute the eigenvalues and eigenvectors of $\bL$ by hand. Verify that $\lambda_1 = 0$ with $\bv_1 = (1, 1, 1)^T$, and compute the algebraic connectivity $\lambda_2$.
:::

::: {#cor-graph-algebraic-connectivity name="Rayleigh Characterization of Algebraic Connectivity"}
For a connected undirected graph,
$$
\lambda_2
    =\min_{\bx\perp\mathbf{1},\,\bx\neq\bzero}
    \frac{\bx^T\bL\bx}{\bx^T\bx}
    =\min_{\bx\perp\mathbf{1},\,\bx\neq\bzero}
    \frac{\sum_{\{i,j\}\in E}w_{ij}(x_i-x_j)^2}{\sum_{i=1}^n x_i^2}.
$$
:::

::: proof
Since $G$ is connected, @thm-graph-spectral-properties gives $\ker(\bL) = \operatorname{span}\{\mathbf{1}\}$. Complete $\bq_1 = \mathbf{1}/\sqrt{n}$ to an orthonormal eigenbasis $\bq_1,\dots,\bq_n$ of $\bL$ with $0 = \lambda_1 < \lambda_2 \leq \cdots \leq \lambda_n$. Any nonzero $\bx \perp \mathbf{1}$ expands as $\bx = \sum_{i=2}^n c_i\bq_i$, so
$$
\frac{\bx^T\bL\bx}{\bx^T\bx}
    = \frac{\sum_{i=2}^n \lambda_i c_i^2}{\sum_{i=2}^n c_i^2}
    \geq \lambda_2,
$$
with equality at $\bx = \bq_2 \perp \mathbf{1}$. Substituting $\bx^T\bL\bx = \sum_{\{i,j\}\in E} w_{ij}(x_i - x_j)^2$ (@prp-graph-laplacian-psd) yields the second identity.
:::

::: {.exercise .derive name="Rayleigh quotient for algebraic connectivity"}
For the path graph in the preceding exercise, minimize the quotient in @cor-graph-algebraic-connectivity over vectors of the form $(a,b,-a-b)^T$. Verify that the minimum equals the computed value of $\lambda_2$. Then evaluate the numerator on a two-level vector that is constant on each side of a proposed cut and explain how weak cross-cut weights lower its energy.
:::

::: {#def-normalized-laplacians name="Normalized Laplacians"}
Assume every vertex has positive degree ($d_i > 0$ for all $i$). Normalized Laplacians account for heterogeneous vertex degrees:

- **Symmetric Normalized Laplacian:** $\bL_{\text{sym}} = \bD^{-1/2} \bL \bD^{-1/2} = \bI - \bD^{-1/2} \bA \bD^{-1/2}$. Its spectrum lies in $[0, 2]$.

- **Random Walk Laplacian:** $\bL_{\text{rw}} = \bD^{-1} \bL = \bI - \bD^{-1} \bA$. It is similar to $\bL_{\text{sym}}$ (since $\bL_{\text{rw}} = \bD^{-1/2}\bL_{\text{sym}}\bD^{1/2}$) and shares its eigenvalues.
:::

::: {.exercise .derive}
Write $\by=\bD^{-1/2}\bx$ and use $(y_i-y_j)^2\leq2y_i^2+2y_j^2$ to prove $0\leq\bx^T\bL_{\text{sym}}\bx\leq2\|\bx\|_2^2$. Deduce the spectral interval $[0,2]$, and verify the similarity between the two normalized Laplacians in @def-normalized-laplacians. What convention must be added if isolated vertices ($d_i=0$) are allowed?
:::

# Spectral Clustering

A cut divides the vertices into nonempty disjoint sets $A$ and $B$ ($A \cup B = V$). Let $\operatorname{cut}(A,B)=\sum_{i\in A,\,j\in B}A_{ij}$ and $\operatorname{vol}(A)=\sum_{i\in A}d_i$. The normalized cut divides the cross-edge weight by the volume on each side and adds the two ratios:
$$
\operatorname{Ncut}(A,B)
 =\operatorname{cut}(A,B)
 \left(\frac1{\operatorname{vol}(A)}+\frac1{\operatorname{vol}(B)}\right).
$$
The denominators discourage cutting off a set with tiny total degree. The discrete problem selects vertex sets $A,B$. A continuous relaxation permits real-valued vertex assignments and yields a lower bound on the optimal discrete normalized cut. Assume positive degrees and a connected graph below.

::: {#thm-spectral-clustering name="Spectral Relaxation of 2-Way Normalized Cut"}
Let $G$ be a connected undirected graph with positive vertex degrees, and let $\bL_{\text{rw}} = \bD^{-1}\bL$ and $\bL_{\text{sym}} = \bD^{-1/2}\bL\bD^{-1/2}$ be its normalized Laplacians (@def-normalized-laplacians). Then for every partition $(A,B)$ of $V$,
$$
\operatorname{Ncut}(A,B)
    \;\geq\;
    \min_{\bx \perp \bD\mathbf{1},\, \bx \neq \bzero} \frac{\bx^T \bL \bx}{\bx^T \bD \bx}
    \;=\;
    \lambda_2(\bL_{\text{rw}}) = \lambda_2(\bL_{\text{sym}}).
$$
The continuous minimum is attained by a Fiedler eigenvector $\bv_2$ of the generalized eigenvalue problem $\bL \bv = \lambda \bD \bv$ (an eigenvalue problem weighted by the symmetric positive definite matrix $\bD$), equivalently satisfying $\bL_{\text{rw}}\bv_2 = \lambda_2(\bL_{\text{rw}})\bv_2$.
:::

::: proof
Given a partition $(A,B)$ with $v_A = \operatorname{vol}(A)$ and $v_B = \operatorname{vol}(B)$, set $x_i = 1/v_A$ for $i \in A$ and $x_i = -1/v_B$ for $i \in B$. Then $\bx^T\bD\mathbf{1} = v_A/v_A - v_B/v_B = 0$, while
$$
\bx^T\bL\bx = \operatorname{cut}(A,B)\left(\frac{1}{v_A}+\frac{1}{v_B}\right)^2, \qquad
    \bx^T\bD\bx = \frac{v_A}{v_A^2} + \frac{v_B}{v_B^2} = \frac{1}{v_A}+\frac{1}{v_B},
$$
so $\bx^T\bL\bx / (\bx^T\bD\bx) = \operatorname{Ncut}(A,B)$. Relaxing to all nonzero $\bx \perp \bD\mathbf{1}$ gives the lower bound.

Since every $d_i > 0$, $\bz = \bD^{1/2}\bx$ is invertible, maps $\bx \perp \bD\mathbf{1}$ to $\bz \perp \bD^{1/2}\mathbf{1}$, and transforms the quotient to $\bz^T\bL_{\text{sym}}\bz / (\bz^T\bz)$. By @thm-graph-spectral-properties, connectedness gives $\ker(\bL) = \operatorname{span}\{\mathbf{1}\}$, so $\bL_{\text{sym}}$ is symmetric positive semidefinite with simple eigenvalue $0$ and eigenvector $\bD^{1/2}\mathbf{1}$. By @thm-courant-fischer, the minimum equals $\lambda_2(\bL_{\text{sym}})$ and is attained at an eigenvector $\bz_2$; setting $\bv_2 = \bD^{-1/2}\bz_2$ yields $\bL\bv_2 = \lambda_2\bD\bv_2$, i.e., $\bL_{\text{rw}}\bv_2 = \lambda_2\bv_2$, with $\lambda_2 = \lambda_2(\bL_{\text{rw}}) = \lambda_2(\bL_{\text{sym}})$.
:::

::: {.remark name="Multi-way spectral clustering and NP-hardness"}
Minimizing the discrete normalized cut over all vertex partitions is NP-hard [@shimalik2000]. For a two-way partition, rounding the relaxed eigenvector $\bv_2$ of @thm-spectral-clustering (for instance by thresholding at $0$ or searching over sweep cuts ordered by $\bv_2$) converts the continuous solution into a discrete cut. To partition a graph into $k \geq 2$ clusters, spectral clustering embeds each vertex $i$ into $\fR^k$ using row $i$ of the matrix whose columns are the first $k$ eigenvectors of $\bL_{\text{rw}}$ (or into $\fR^{k-1}$ using the $k-1$ nontrivial eigenvectors $\bv_2,\dots,\bv_k$), and then partitions those embedded points using $k$-means—a heuristic that assigns points to $k$ groups to minimize within-cluster squared Euclidean distance.
:::

::: {.exercise .compute}
Consider a four-vertex graph formed by two strong edges $\{1,2\}$ and $\{3,4\}$ of weight $1$ joined by a weak bridge $\{2,3\}$ of weight $\varepsilon = 0.1$.

1.  Enumerate all partitions $(A,B)$ of $\{1,2,3,4\}$ and find the exact minimum $\operatorname{Ncut}(A,B)$.

2.  Compute $\lambda_2(\bL_{\text{rw}})$ and the Fiedler eigenvector $\bv_2$ of @thm-spectral-clustering. Verify the lower bound $\lambda_2(\bL_{\text{rw}}) \leq \min_{A,B}\operatorname{Ncut}(A,B)$ and check whether thresholding $\bv_2$ at zero recovers the optimal discrete cut.

3.  Repeat for $\varepsilon = 1$ (a uniform path) and explain why rounding $\bv_2$ back into a discrete cut is a separate step from solving the relaxation.
:::

# Diffusion Maps and Nonlinear Manifolds

::: {.remark name="From graphs to manifolds"}
When data points $\bx_1, \dots, \bx_N \in \fR^D$ lie on a low-dimensional manifold—a smooth curved surface of intrinsic dimension $d \ll D$ embedded in ambient space $\fR^D$—ambient Euclidean distances can obscure intrinsic connectivity or create shortcuts across the curved surface. Diffusion maps define a random walk on a weighted graph built from the point cloud; under suitable sampling and small-bandwidth limits, the walk approximates diffusion generated by the Laplace–Beltrami operator, the intrinsic generalization of the Laplacian to a curved manifold [@coifmanlafon2006].
:::

::: {#def-diffusion-operator name="Diffusion Operator and Random Walk"}
Given a point cloud $\{\bx_i\}_{i=1}^N \subset \fR^D$ ($N \geq 2$), construct a pairwise affinity matrix $\bK \in \fR^{N \times N}$ using a Gaussian kernel with bandwidth $\delta > 0$:
$$
K_{ij} = \exp\left(-\frac{\|\bx_i - \bx_j\|_2^2}{2\delta^2}\right).
$$
Let $d_i = \sum_{j=1}^N K_{ij}$ denote the row sums, and define $\bD = \operatorname{diag}(d_1, \dots, d_N)$. The **row-stochastic** diffusion matrix is
$$
\bM = \bD^{-1} \bK.
$$
The entry $M_{ij} = K_{ij}/d_i$ defines the transition probability from point $\bx_i$ to point $\bx_j$ in a single diffusion step.
:::

::: {.remark name="Row-stochastic versus column-stochastic convention"}
In @def-diffusion-operator, $\bM = \bD^{-1}\bK$ is *row-stochastic*: each row sums to $1$, $M_{ij} = \Pr(i \to j)$, and $\bM$ acts on vertex functions (column vectors) from the left while propagating row distributions from the right. By contrast, [Markov Chains, Continuous Generators, and the CME](markov.md) uses the *column-stochastic* convention $\bP = \bM^T$, where column $j$ sums to $1$ and $P_{ij} = \Pr(j \to i)$. Keep track of the transpose when comparing formulas between the two sections.
:::

::: {#thm-diffusion-spectral-decomp name="Spectral Decomposition of the Diffusion Operator"}
Let $\bM = \bD^{-1}\bK$ be the diffusion matrix of @def-diffusion-operator on $N \geq 2$ points. Then $\bM$ is similar to the real symmetric positive semidefinite matrix
$$
\bS = \bD^{-1/2} \bK \bD^{-1/2} = \bD^{1/2} \bM \bD^{-1/2}.
$$
Let $\bS = \bV \boldsymbol{\Lambda} \bV^T$ be an eigendecomposition of $\bS$ with orthonormal eigenvectors $\bV = [\bv_0, \bv_1, \dots, \bv_{N-1}]$ and eigenvalues
$$
1 = \lambda_0 > \lambda_1 \geq \lambda_2 \geq \dots \geq \lambda_{N-1} \geq 0,
$$
choosing the positive sign $\bv_0 = \bD^{1/2}\mathbf{1}/\sqrt{\sum_{i=1}^N d_i}$. Then $\bM$ has real eigenvalues $\lambda_k$ with right eigenvectors $\boldsymbol{\psi}_k = \bD^{-1/2}\bv_k$ and left eigenvectors $\boldsymbol{\phi}_k = \bD^{1/2}\bv_k$, satisfying $\bM \boldsymbol{\psi}_k = \lambda_k \boldsymbol{\psi}_k$, $\boldsymbol{\phi}_k^T \bM = \lambda_k \boldsymbol{\phi}_k^T$, $\boldsymbol{\phi}_j^T \boldsymbol{\psi}_k = \delta_{jk}$, and $\boldsymbol{\psi}_0 = \mathbf{1}/\sqrt{\sum_{i=1}^N d_i}$.
:::

::: proofmap
Symmetrize $\bM$ via $\bD^{1/2}$, prove $\bK \succeq 0$ by power-series expansion, bound $\lambda_k$ via maximum-entry analysis, and transform eigenvectors back.
:::

::: proof
Since every $K_{ij}>0$, all $d_i>0$, so $\bD^{\pm 1/2}$ exist; $\bK=\bK^T$ makes $\bS=\bD^{-1/2}\bK\bD^{-1/2}=\bD^{1/2}\bM\bD^{-1/2}$ symmetric and similar to $\bM$.

Write $K_{ij}=a_i a_j\exp(\bx_i^T\bx_j/\delta^2)$ with $a_i=\exp(-\|\bx_i\|_2^2/(2\delta^2))$. For every $l\geq 0$ and $\bc\in\fR^N$,
$$
\sum_{i,j=1}^N c_i c_j (\bx_i^T\bx_j)^l
    = \sum_{s_1,\dots,s_l=1}^D \left(\sum_{i=1}^N c_i x_{i,s_1}\cdots x_{i,s_l}\right)^2 \geq 0.
$$
Weighting by $1/(l!\delta^{2l})$, summing over $l\geq 0$, and replacing $c_i$ by $a_i c_i$ gives $\bc^T\bK\bc\geq 0$; hence $\bK$ and $\bS$ are positive semidefinite, and $\bS$ has an orthonormal eigenbasis $\bv_0,\dots,\bv_{N-1}$ with eigenvalues $\lambda_k\geq 0$.

Row-stochasticity gives $\bM\mathbf{1}=\mathbf{1}$. For any eigenpair $(\lambda,\boldsymbol{\psi})$ of $\bM$, taking $|\psi_i|=\max_j|\psi_j|>0$ yields $|\lambda||\psi_i|\leq\sum_j M_{ij}|\psi_j|\leq|\psi_i|$, so $|\lambda|\leq 1$. If $\bM\boldsymbol{\psi}=\boldsymbol{\psi}$ ($\boldsymbol{\psi}\in\fR^N$), a maximal entry $\psi_i=\sum_j M_{ij}\psi_j$ is a strictly positive convex combination of all entries, forcing constant $\boldsymbol{\psi}$; similarity to $\bS$ makes $\lambda_0=1$ algebraically simple, giving $1=\lambda_0>\lambda_1\geq\dots\geq\lambda_{N-1}\geq 0$.

From $\bM=\bD^{-1/2}\bS\bD^{1/2}$, $\boldsymbol{\psi}_k=\bD^{-1/2}\bv_k$ and $\boldsymbol{\phi}_k=\bD^{1/2}\bv_k$ satisfy
$$
\bM\boldsymbol{\psi}_k = \bD^{-1/2}\bS\bv_k = \lambda_k\boldsymbol{\psi}_k, \qquad
    \boldsymbol{\phi}_k^T\bM = \bv_k^T\bS\bD^{1/2} = \lambda_k\boldsymbol{\phi}_k^T,
$$
with $\boldsymbol{\phi}_j^T\boldsymbol{\psi}_k=\bv_j^T\bv_k=\delta_{jk}$. Since $\bS(\bD^{1/2}\mathbf{1})=\bD^{1/2}\mathbf{1}$ with norm $\sqrt{\sum_{i=1}^N d_i}$, choosing $\bv_0=\bD^{1/2}\mathbf{1}/\sqrt{\sum_{i=1}^N d_i}$ gives $\boldsymbol{\psi}_0=\mathbf{1}/\sqrt{\sum_{i=1}^N d_i}$ [@coifmanlafon2006].
:::

::: {#def-diffusion-distance name="Diffusion Distance and Diffusion Map Coordinates"}
Let $\bM^t$ be the $t$-step diffusion operator ($t \geq 1$), and write $\bM^t(i,:)^T \in \fR^N$ for its $i$th row (the $t$-step transition distribution starting from $\bx_i$). Define the inverse-degree weighted norm $\|\br\|_{\bD^{-1}}^2 = \sum_{l=1}^N r_l^2 / d_l$. The **diffusion distance** at time $t$ between $\bx_i$ and $\bx_j$ is
$$
D_t(\bx_i, \bx_j)^2
    =
    \|\bM^t(i, :) - \bM^t(j, :)\|_{\bD^{-1}}^2.
$$
(Using the inverse stationary probabilities $\pi_l = d_l / \sum_r d_r$ multiplies $D_t^2$ by the constant $\sum_r d_r$.) For $1 \leq m \leq N-1$, the $m$-dimensional **diffusion map embedding** of $\bx_i$ is
$$
\Psi_t(\bx_i) = \begin{pmatrix} \lambda_1^t \psi_1(i) \\ \lambda_2^t \psi_2(i) \\ \vdots \\ \lambda_m^t \psi_m(i) \end{pmatrix} \in \fR^m,
$$
using the eigenvalues and right eigenvectors of @thm-diffusion-spectral-decomp.
:::

::: {#thm-diffusion-distance-spectral name="Spectral Identity for Diffusion Distance"}
Under the spectral decomposition of @thm-diffusion-spectral-decomp, the diffusion distance of @def-diffusion-distance satisfies
$$
D_t(\bx_i, \bx_j)^2
    =
    \sum_{k=1}^{N-1} \lambda_k^{2t} \big(\psi_k(i) - \psi_k(j)\big)^2.
$$
In particular, Euclidean distance in the diffusion map coordinates $\Psi_t(\bx_i) \in \fR^m$ ($1 \leq m \leq N-1$) equals the truncated diffusion distance,
$$
\|\Psi_t(\bx_i) - \Psi_t(\bx_j)\|_2^2
    = \sum_{k=1}^{m} \lambda_k^{2t} \big(\psi_k(i) - \psi_k(j)\big)^2
    \leq D_t(\bx_i, \bx_j)^2,
$$
with exact equality when $m = N-1$.
:::

::: proof
By @thm-diffusion-spectral-decomp, $\bS^t = \sum_{k=0}^{N-1}\lambda_k^t \bv_k\bv_k^T$, so
$$
\bM^t = \bD^{-1/2}\bS^t\bD^{1/2}
    = \sum_{k=0}^{N-1} \lambda_k^t (\bD^{-1/2}\bv_k)(\bD^{1/2}\bv_k)^T
    = \sum_{k=0}^{N-1} \lambda_k^t \boldsymbol{\psi}_k \boldsymbol{\phi}_k^T.
$$
Hence $\bM^t(i,:)^T = \sum_{k=0}^{N-1}\lambda_k^t \psi_k(i)\boldsymbol{\phi}_k$. Since $\boldsymbol{\psi}_0$ is constant, the $k = 0$ term cancels in $\bM^t(i,:)^T - \bM^t(j,:)^T = \sum_{k=1}^{N-1}\lambda_k^t\big(\psi_k(i)-\psi_k(j)\big)\boldsymbol{\phi}_k$. Because $\boldsymbol{\phi}_k^T\bD^{-1}\boldsymbol{\phi}_l = \bv_k^T\bv_l = \delta_{kl}$, taking the squared $\bD^{-1}$-norm gives $D_t(\bx_i,\bx_j)^2 = \sum_{k=1}^{N-1}\lambda_k^{2t}\big(\psi_k(i)-\psi_k(j)\big)^2$, whose leading $m$ terms equal $\|\Psi_t(\bx_i) - \Psi_t(\bx_j)\|_2^2$.
:::

::: {.remark name="Diffusion time as a geometric low-pass filter"}
By @thm-diffusion-distance-spectral, the factor $\lambda_k^{2t}$ in the diffusion distance acts as an exponential low-pass filter on manifold coordinates. Because $0 \leq \lambda_k < 1$ for all $k \geq 1$, increasing $t$ rapidly suppresses high-frequency modes associated with small eigenvalues, leaving only the dominant macroscopic geometric coordinates.
:::

::: {.remark name="Density normalization"}
The random walk of @def-diffusion-operator depends on how densely the points sample the manifold as well as on its geometry. Coifman and Lafon separate the two effects by renormalizing the kernel before forming the random walk [@coifmanlafon2006]. For a parameter $\alpha\in[0,1]$, they replace $K_{ij}$ by $K_{ij}/(d_i^\alpha d_j^\alpha)$ and then compute new row sums and the row-stochastic matrix as before. In the limit of many points and small bandwidth, $\alpha=0$ gives the classical normalized graph Laplacian, whose limit depends on the sampling density; $\alpha=1/2$ gives the generator of a Fokker–Planck diffusion; and $\alpha=1$ recovers the Laplace–Beltrami operator independently of the sampling density. The renormalized kernel remains symmetric positive semidefinite, so @thm-diffusion-spectral-decomp and @thm-diffusion-distance-spectral apply with the new row sums.
:::

# Permutation Invariance and Graph Spectra

::: {.remark name="Comparing configurations of identical particles"}
In molecular systems and particle clusters with $N$ identical atoms, the state is specified by atomic positions in $\fR^{3N}$. Comparing coordinate vectors requires deciding which atom in one configuration corresponds to which in the other, as well as accounting for rotations, reflections, and translations. An exhaustive assignment search has $N!$ candidates and becomes expensive quickly. Distance-based graph quantities avoid choosing a coordinate alignment, although a graph spectrum does not uniquely identify every configuration.
:::

::: {#thm-permutation-invariance-spectra name="Permutation and Isometry Invariance of Graph Spectra"}
Let $\br_1,\dots,\br_N \in \fR^3$ be atomic positions, and let $\boldsymbol{\Delta} \in \fR^{N \times N}$ be the pairwise interatomic distance matrix with entries $\Delta_{ij} = \|\br_i - \br_j\|_2$. For any atom permutation $\sigma \in S_N$, define the permutation matrix $\bP_\sigma$ by $(\bP_\sigma)_{kl} = \delta_{k,\sigma(l)}$, so that relabeling atom $i$ to $\sigma(i)$ transforms the distance matrix to
$$
\boldsymbol{\Delta}_\sigma = \bP_\sigma \boldsymbol{\Delta} \bP_\sigma^T.
$$
Let $\bL = \bD - \bW$ be the graph Laplacian (@def-graph-laplacian) with degree matrix $\bD$ and edge weights $W_{ij} = f(\Delta_{ij}) \geq 0$ for $i \neq j$ and $W_{ii} = 0$. Then the permuted Laplacian is
$$
\bL_\sigma = \bP_\sigma \bL \bP_\sigma^T.
$$
Because $\bP_\sigma$ is orthogonal, $\bL_\sigma$ is orthogonally similar to $\bL$. Therefore, the sorted eigenvalue spectrum
$$
\operatorname{spec}(\bL) = (\lambda_1, \lambda_2, \dots, \lambda_N)
$$
is invariant under all atomic permutations $\sigma \in S_N$ and all rigid Euclidean isometries $\mathrm{E}(3)$ (rotations, reflections, and translations).
:::

::: proof
Under any isometry $\br_i \mapsto \bR\br_i + \boldsymbol{t}$ in $\mathrm{E}(3)$ ($\bR^T\bR = \bI$, covering rotations and reflections), translations cancel and
$$
\|\bR(\br_i - \br_j)\|_2^2 = (\br_i - \br_j)^T \bR^T \bR (\br_i - \br_j) = \|\br_i - \br_j\|_2^2,
$$
so $\boldsymbol{\Delta}$, $\bW$, and $\bL$ are $\mathrm{E}(3)$-invariant.

For $\sigma \in S_N$, $(\bP_\sigma \bW \bP_\sigma^T)_{\sigma(i),\sigma(j)} = \sum_{l,m}\delta_{\sigma(i),\sigma(l)} W_{lm} \delta_{\sigma(j),\sigma(m)} = W_{ij} = (\bW_\sigma)_{\sigma(i),\sigma(j)}$, so $\bW_\sigma = \bP_\sigma \bW \bP_\sigma^T$. Likewise, $(\bD_\sigma)_{\sigma(i),\sigma(i)} = \sum_k (\bW_\sigma)_{\sigma(i),k} = \sum_j W_{ij} = D_{ii}$ gives $\bD_\sigma = \bP_\sigma \bD \bP_\sigma^T$, whence $\bL_\sigma = \bD_\sigma - \bW_\sigma = \bP_\sigma \bL \bP_\sigma^T$. Since $\bP_\sigma^T = \bP_\sigma^{-1}$,
$$
\det(\bL_\sigma - \lambda \bI)
    = \det(\bP_\sigma)\det(\bL - \lambda \bI)\det(\bP_\sigma^T)
    = \det(\bL - \lambda \bI),
$$
preserving the sorted spectrum with multiplicities (invariance only; non-isometric graphs may still be cospectral).
:::

# Affinity Scaling and Bandwidth Selection

::: {.remark name="Sigmoidal behavior of the affinity sum"}
The Gaussian affinity kernel $K_{ij} = \exp(-\|\bx_i - \bx_j\|_2^2 / (2\delta^2))$ of @def-diffusion-operator requires selecting the bandwidth parameter $\delta$. If $\delta$ is too small, points are isolated and $K_{ij} \approx 0$ for $i \neq j$. If $\delta$ is too large, points are fully connected and $K_{ij} \approx 1$.

Following Coifman et al. [@coifman2008], define the total affinity sum
$$
S(\delta) = \sum_{i=1}^N \sum_{j=1}^N \exp\left(-\frac{\|\bx_i - \bx_j\|_2^2}{2\delta^2}\right).
$$
For distinct data points, $\ln S(\delta)$ transitions between two limiting plateaus; under adequate sampling of a smooth $d$-dimensional manifold, an intermediate range may exhibit power-law scaling:

1.  As $\delta \to 0$, $K_{ij} \to 0$ for $i \neq j$, so $S(\delta) \to N$ and $\ln S(\delta) \to \ln N$.

2.  As $\delta \to \infty$, $K_{ij} \to 1$ for all $i,j$, so $S(\delta) \to N^2$ and $\ln S(\delta) \to 2\ln N$.

3.  In an intermediate range where the continuum integral dominates the diagonal terms, $S(\delta)$ scales approximately as $\delta^d$, where $d$ is the intrinsic manifold dimension, so the log-slope $\frac{d\ln S(\delta)}{d\ln \delta} \approx d$ estimates dimension.

An intermediate scaling regime is a useful diagnostic for choosing $\delta$, but does not guarantee recovery of manifold geometry. Sampling density, finite sample size, and graph connectivity must also be checked.
:::

# Further Exercises

::: {.exercise .check name="Permutation invariance of graph spectra"}
Consider four identical atoms in $\fR^3$ at $\br_1=(0,0,0)^T$, $\br_2=(1,0,0)^T$, $\br_3=(0,1,0)^T$, and $\br_4=(0,0,2)^T$, with edge weights $W_{ij} = \exp(-\Delta_{ij}^2/2)$ for $i \neq j$ and $W_{ii}=0$.

1.  Explain why a direct comparison of coordinate vectors in $\fR^{12}$ must test $4!=24$ atom relabelings (in addition to rigid motions in $\mathrm{E}(3)$).

2.  Compute the pairwise distance matrix $\boldsymbol{\Delta}$ and graph Laplacian $\bL$. For the permutation $\sigma = (1\ 3\ 4\ 2)$ (sending $1\mapsto 3\mapsto 4\mapsto 2\mapsto 1$), write down $\bP_\sigma$ and $\bL_\sigma$ explicitly, verify $\bL_\sigma = \bP_\sigma \bL \bP_\sigma^T$ (@thm-permutation-invariance-spectra), and confirm numerically that $\operatorname{spec}(\bL_\sigma) = \operatorname{spec}(\bL)$.

3.  Reflect the cluster across the $xy$-plane ($\br_i \mapsto \operatorname{diag}(1,1,-1)\br_i$) and verify that $\boldsymbol{\Delta}$ and $\operatorname{spec}(\bL)$ are unchanged. Why does this show that $\operatorname{spec}(\bL)$ cannot distinguish chiral enantiomers?
:::

::: {.exercise .check name="Diffusion time as a geometric low-pass filter"}
Let a diffusion operator on a data manifold have leading nontrivial eigenvalues $\lambda_1 = 0.98$ and $\lambda_2 = 0.80$.

1.  Compute the ratio of modal contributions $(\lambda_2 / \lambda_1)^{2t}$ in @thm-diffusion-distance-spectral for diffusion times $t = 1$, $t = 5$, and $t = 20$.

2.  Explain why increasing $t$ contracts local high-frequency fluctuations while preserving macroscopic manifold geometry.

3.  What happens to the diffusion distance $D_t(\bx_i, \bx_j)$ as $t \to \infty$?
:::

::: {#exr-spectral-graph-diffusion .compute name="Sigmoidal bandwidth selection"}
Let $N = 100$ data points be sampled uniformly from a circle of radius $R = 1$ in $\fR^2$.

1.  Write down the formula for the affinity sum $S(\delta) = \sum_{i,j} \exp(-\|\bx_i - \bx_j\|_2^2 / (2\delta^2))$.

2.  Evaluate the asymptotic limits of $\ln S(\delta)$ as $\delta \to 0$ and $\delta \to \infty$.

3.  For $\delta\in[0.1,0.5]$, estimate the slope $d\ln S(\delta)/d\ln\delta$ numerically. Identify where it is near $d=1$ and where diagonal contributions or the curvature of the circle affect it. Repeat for two sample sizes and explain why a finite interval of exact scaling is not guaranteed.
:::

::: reading
Chung develops spectral graph theory from the graph-Laplacian side [@chung1997], and Shi and Malik introduce the normalized-cut relaxation for segmentation [@shimalik2000]. Belkin and Niyogi introduce Laplacian eigenmaps, while Coifman and Lafon develop diffusion maps and the density normalization described above, and Coifman et al. analyze the affinity-sum bandwidth diagnostic [@belkinniyogi2003; @coifmanlafon2006; @coifman2008].
:::
