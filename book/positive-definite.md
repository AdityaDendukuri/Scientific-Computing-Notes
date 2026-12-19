---
title: 'Symmetric Positive Definite Matrices'
---

# Positive Quadratic Energy

The expression $\bx^T\bA\bx$ is called a *quadratic form*. For a symmetric matrix of order two, it is
$$
\bx^T\bA\bx=a_{11}x_1^2+2a_{12}x_1x_2+a_{22}x_2^2.
$$
Positive diagonal entries alone do not ensure positivity of this expression, because the mixed term can have either sign. We require positivity in every direction.

::: {.exercise .check}
Expand the quadratic forms for $\begin{pmatrix}2&1\\1&2\end{pmatrix}$ and $\begin{pmatrix}1&2\\2&1\end{pmatrix}$. For the first, express the result as a sum of positive multiples of squares. For the second, find a vector that makes the result negative. Both matrices have positive diagonal entries. What distinguishes them?
:::

::: {#def-positive-definite name="Symmetric Positive Definite Matrix"}
A real matrix $\bA\in\fR^{n\times n}$ is **symmetric positive definite**, abbreviated SPD, if $\bA=\bA^T$ and
$$
\bx^T\bA\bx>0
    \qquad\text{for every }\bx\neq\bzero.
$$
It is **symmetric positive semidefinite** if the strict inequality is replaced by $\bx^T\bA\bx\geq 0$.
:::

Given a matrix $\bA\in\fR^{n\times n}$ and a subset of distinct indices $1 \leq i_1 < \dots < i_k \leq n$, the $k\times k$ **principal submatrix** $\bA_{I,I}$ (with $I = (i_1,\dots,i_k)$) is obtained by keeping rows and columns $i_1, \dots, i_k$.

::: {#thm-spd-first-consequences name="First Consequences of Positive Definiteness"}
If $\bA$ is SPD, then every diagonal entry is positive, every principal submatrix is SPD, and $\bA$ is nonsingular.
:::

::: proof
1.  Since $\be_i\neq\bzero$, $a_{ii}=\be_i^T\bA\be_i>0$.

2.  For $I=(i_1,\dots,i_k)$ and $\bB=\bA_{I,I}$, symmetry follows from $a_{i_p i_q}=a_{i_q i_p}$. Given $\by\in\fR^k\setminus\{\bzero\}$, pad $\by$ with zeros into $\bx\in\fR^n\setminus\{\bzero\}$ (putting $y_p$ at index $i_p$); then $\by^T\bB\by=\sum_{p,q=1}^k y_p a_{i_p i_q} y_q=\bx^T\bA\bx>0$.

3.  If $\bA\bx=\bzero$, then $\bx^T\bA\bx=0$, forcing $\bx=\bzero$; hence $\bA$ is nonsingular by @cor-square-invertibility.
:::

::: {.exercise .derive}
Let $\bA$ be SPD and let $\bP$ be a permutation matrix. Prove directly that $\bP\bA\bP^T$ is SPD. Then consider $\bD\bA\bD$ for a nonsingular diagonal matrix $\bD$. Explain why changing the order or scale of the unknowns in this way preserves positive definiteness.
:::

::: {#def-a-norm name="The $\bA$-Inner Product and Energy Norm"}
By @def-weighted-inner-product, every SPD matrix $\bA\in\fR^{n\times n}$ defines the **$\bA$-inner product** and its induced **energy norm** (or **$\bA$-norm**)
$$
\langle\bx,\by\rangle_{\bA}=\bx^T\bA\by,
    \qquad
    \|\bx\|_{\bA}=\sqrt{\bx^T\bA\bx}.
$$
The scalar $\bx^T\bA\bx$ is often called the **energy** of $\bx$. By @cor-inner-product-triangle, $\|\cdot\|_{\bA}$ satisfies the triangle inequality.
:::

::: {.exercise .derive}
Referring to @def-weighted-inner-product, identify precisely where symmetry and positive definiteness are used in verifying the inner-product axioms for $\langle\bx,\by\rangle_{\bA}$, and confirm how the triangle inequality follows from @cor-inner-product-triangle. Which axiom fails if $\bA$ is only symmetric positive semidefinite?
:::

::: example
For the non-diagonal SPD matrix
$$
\bA=\begin{pmatrix}2&1\\1&2\end{pmatrix},
$$
the unit-energy ellipse is $2x_1^2 + 2x_1x_2 + 2x_2^2 = 1$, which rewrites as $\frac{3}{2}(x_1+x_2)^2 + \frac{1}{2}(x_1-x_2)^2 = 1$. The off-diagonal coupling tilts the principal axes to $(1,1)^T$ and $(1,-1)^T$: a unit Euclidean step along $(1,1)^T/\sqrt{2}$ has energy $3$, whereas a unit step along $(1,-1)^T/\sqrt{2}$ has energy $1$. Choosing this norm therefore weights coupled directions differently rather than merely rescaling coordinates.
:::

# Cholesky Factorization

::: {#thm-cholesky name="Cholesky Factorization"}
Every SPD matrix $\bA\in\fR^{n\times n}$ has a unique factorization
$$
\bA=\bL\bL^T,
$$
where $\bL$ is lower triangular with positive diagonal entries.
:::

::: proofmap
Induct on $n$: peel off the first column, verify the Schur complement $\bS=\bB-\br\br^T/\alpha$ is SPD, then equate blocks for uniqueness.
:::

::: proof
Induct on $n$ (for $n=1$, $\bA=(\alpha)$ with $\alpha>0$ uniquely gives $\bL=(\sqrt\alpha)$). For $n>1$, partition
$$
\bA = \begin{pmatrix} \alpha & \br^T \\ \br & \bB \end{pmatrix}.
$$
By @thm-spd-first-consequences, $\alpha > 0$, so $\ell_{11} = \sqrt{\alpha} > 0$, $\boldsymbol{\ell} = \br / \ell_{11}$, and the symmetric **Schur complement** $\bS = \bB - \br\br^T/\alpha = \bB - \boldsymbol{\ell}\boldsymbol{\ell}^T$ are well defined. For any $\by \in \fR^{n-1}\setminus\{\bzero\}$, setting $\bx = (-\boldsymbol{\ell}^T\by / \ell_{11}, \by^T)^T \neq \bzero$ gives
$$
0 < \bx^T\bA\bx
    = \alpha\left(\frac{\boldsymbol{\ell}^T\by}{\ell_{11}}\right)^2 - 2\frac{(\boldsymbol{\ell}^T\by)(\br^T\by)}{\ell_{11}} + \by^T\bB\by
    = \by^T(\bB - \boldsymbol{\ell}\boldsymbol{\ell}^T)\by = \by^T\bS\by,
$$
so $\bS$ is SPD. By the induction hypothesis, $\bS = \bK\bK^T$ for a unique lower triangular $\bK$ with positive diagonal. Setting $\bL = \begin{pmatrix} \ell_{11} & \bzero^T \\ \boldsymbol{\ell} & \bK \end{pmatrix}$ yields
$$
\bL\bL^T = \begin{pmatrix} \ell_{11}^2 & \ell_{11}\boldsymbol{\ell}^T \\ \ell_{11}\boldsymbol{\ell} & \boldsymbol{\ell}\boldsymbol{\ell}^T + \bK\bK^T \end{pmatrix}
             = \begin{pmatrix} \alpha & \br^T \\ \br & \bB \end{pmatrix} = \bA.
$$
If also $\bA = \tilde{\bL}\tilde{\bL}^T$ with $\tilde{\bL} = \begin{pmatrix} \tilde{\ell}_{11} & \bzero^T \\ \tilde{\boldsymbol{\ell}} & \tilde{\bK} \end{pmatrix}$ having positive diagonal, equating blocks forces $\tilde{\ell}_{11} = \sqrt\alpha = \ell_{11}$, $\tilde{\boldsymbol{\ell}} = \br/\ell_{11} = \boldsymbol{\ell}$, and $\tilde{\bK}\tilde{\bK}^T = \bS$, whence $\tilde{\bK} = \bK$ by induction and $\tilde{\bL} = \bL$.
:::

::: {.exercise .check}
**Cholesky existence and breakdown.**

1.  For which real values of $t$ is $\bA(t) = \begin{pmatrix} 4 & t \\ t & 9 \end{pmatrix}$ SPD? Compute its Cholesky factor $\bL(t)$ for those $t$, and observe what happens to $\ell_{22}(t)$ as $|t| \to 6$.

2.  Apply the block step of @thm-cholesky to the symmetric matrix $\bM = \begin{pmatrix} 1 & 2 & 0 \\ 2 & 3 & 1 \\ 0 & 1 & 2 \end{pmatrix}$ to detect that $\bM$ is not SPD, and exhibit a vector $\bx$ with $\bx^T\bM\bx < 0$.
:::

::: {#thm-spd-equivalences name="Equivalent Characterizations of Positive Definiteness"}
For a real symmetric matrix $\bA\in\fR^{n\times n}$, the following statements are equivalent:

1.  $\bx^T\bA\bx>0$ for every nonzero $\bx$.

2.  $\bA=\bL\bL^T$ for a lower triangular $\bL$ with positive diagonal.

3.  $\bA=\bW^T\bW$ for a nonsingular matrix $\bW$.

4.  Every **leading principal minor** $\det(\bA_j)$ ($j=1,\dots,n$, where $\bA_j$ is the leading $j\times j$ principal submatrix of $\bA$) is positive.
:::

::: proofmap
Cycle $(1)\Rightarrow(2)\Rightarrow(3)\Rightarrow(1)$ via @thm-cholesky and $\|\bW\bx\|_2^2$; connect $(1)\Leftrightarrow(4)$ via Cholesky determinants and Schur-complement induction.
:::

::: proof
$(1)\Rightarrow(2)$ is @thm-cholesky; $(2)\Rightarrow(3)$ sets $\bW=\bL^T$ (nonsingular by @def-determinant-recap); $(3)\Rightarrow(1)$ follows because $\bx\neq\bzero$ implies $\bW\bx\neq\bzero$ (@cor-square-invertibility), so $\bx^T\bA\bx=\|\bW\bx\|_2^2>0$.

$(1)\Rightarrow(4)$: Each leading submatrix $\bA_j$ is SPD (@thm-spd-first-consequences) with Cholesky factor $\bL_j$, so $\det(\bA_j)=\det(\bL_j)^2=\prod_{i=1}^j\ell_{ii}^2>0$.

$(4)\Rightarrow(1)$ (Sylvester’s criterion [@meyer2000; @hornjohnson2012]): Induct on $n$ (trivial for $n=1$ since $a_{11}=\det\bA_1>0$). For $n>1$, write $\bA=\begin{pmatrix}\alpha&\br^T\\\br&\bB\end{pmatrix}$ and $\bS=\bB-\br\br^T/\alpha$, where $\alpha=\det\bA_1>0$. Eliminating column 1 below row 1 in $\bA_{j+1}$ ($j=1,\dots,n-1$) preserves the determinant and yields diagonal blocks $\alpha$ and $\bS_j$, so $\det(\bS_j)=\det(\bA_{j+1})/\alpha>0$. Thus symmetric $\bS$ is SPD by induction. Completing the square for $(s,\by^T)^T\neq\bzero$,
$$
\begin{pmatrix}s\\\by\end{pmatrix}^T\bA\begin{pmatrix}s\\\by\end{pmatrix}
    =\alpha\left(s+\frac{\br^T\by}{\alpha}\right)^2+\by^T\bS\by>0,
$$
since $\by^T\bS\by>0$ if $\by\neq\bzero$ and $\alpha s^2>0$ if $\by=\bzero$ ($s\neq 0$).
:::

::: {.exercise .derive}
Let $\bX\in\fR^{m\times n}$ with $m\geq n$. Prove that $\bX^T\bX$ is SPD exactly when the columns of $\bX$ are linearly independent. State what remains true when they are dependent.
:::

::: {.remark name="Eigenvalue characterization preview"}
After the spectral theorem is available, one more characterization follows directly: a real symmetric matrix is SPD exactly when all its eigenvalues are positive. The Cholesky argument does not need this fact, so we postpone it and keep the present argument self-contained.
:::

# The Cholesky Algorithm

::: {#thm-cholesky-algorithm name="The Cholesky Algorithm"}
Let $\bA \in \fR^{n \times n}$ be SPD. The entries of its Cholesky factor $\bL$ in $\bA=\bL\bL^T$ are computed column by column for $j = 1, \dots, n$:
$$
\begin{align*}
    \ell_{jj}
    &=\sqrt{a_{jj}-\sum_{k=1}^{j-1}\ell_{jk}^2},\\
    \ell_{ij}
    &=\frac{a_{ij}-\sum_{k=1}^{j-1}\ell_{ik}\ell_{jk}}{\ell_{jj}},
    \qquad i=j+1,\dots,n.
\end{align*}
$$
For an SPD matrix every expression under a square root is positive. A nonpositive radicand signals that the input is not positive definite, apart from the effects of rounding.
:::

::: proof
From $\bA=\bL\bL^T$ (@thm-cholesky) and lower triangularity ($\ell_{jk}=0$ for $k>j$), every $i\geq j$ satisfies
$$
a_{ij}=\sum_{k=1}^{j}\ell_{ik}\ell_{jk}.
$$
For $i=j$, solving $a_{jj}=\sum_{k=1}^{j-1}\ell_{jk}^2+\ell_{jj}^2$ with $\ell_{jj}>0$ yields $\ell_{jj}=\sqrt{a_{jj}-\sum_{k=1}^{j-1}\ell_{jk}^2}$, with strictly positive radicand by @thm-cholesky. For $i>j$, isolating $\ell_{ij}\ell_{jj}$ and dividing by $\ell_{jj}>0$ yields the column update using only prior columns and $\ell_{jj}$.
:::

::: example
For
$$
\bA=\begin{pmatrix}4&2&-2\\2&10&2\\-2&2&6\end{pmatrix},
$$
the algorithm gives
$$
\begin{align*}
    \ell_{11}=2,&\quad \ell_{21}=1,\quad \ell_{31}=-1,\\
    \ell_{22}=3,&\quad \ell_{32}=1,\quad \ell_{33}=2.
\end{align*}
$$
Thus
$$
\bL=\begin{pmatrix}2&0&0\\1&3&0\\-1&1&2\end{pmatrix},
    \qquad \bL\bL^T=\bA.
$$
To solve $\bA\bx=\bb$, first solve $\bL\by=\bb$ and then $\bL^T\bx=\by$.
:::

# Cost and Stability

::: {#thm-cholesky-complexity name="Flop Count and Storage"}
Dense Cholesky factorization requires $\frac{1}{3}n^3+O(n^2)$ floating-point operations. Only one triangular half of the matrix and factor need be stored. The two triangular solves for one right-hand side require exactly $2n^2$ further operations.
:::

::: proof
In column $j$ of @thm-cholesky-algorithm, each of the $n-j+1$ entries on or below the diagonal uses $2(j-1)$ multiply-subtract flops. Setting $k=j-1$ gives
$$
2\sum_{j=1}^n(n-j+1)(j-1)
    = 2\sum_{k=0}^{n-1}(n-k)k
    = n^2(n-1)-\frac{(n-1)n(2n-1)}{3}
    = \frac{n^3-n}{3}.
$$
Adding $n$ square roots and $\sum_{j=1}^n(n-j)=n(n-1)/2$ divisions totals $\frac{1}{3}n^3+\frac{1}{2}n^2+\frac{1}{6}n=\frac{1}{3}n^3+O(n^2)$ flops. Storing only the lower triangle takes $n(n+1)/2$ entries. Solving $\bL\by=\bb$ (non-unit diagonal) and $\bL^T\bx=\by$ each cost $\sum_{i=1}^n(2i-1)=n^2$ flops, totaling $2n^2$.
:::

::: {.remark name="No pivoting and backward stability"}
Cholesky needs no pivoting for an SPD matrix. Moreover, the identity
$$
a_{ii}=\sum_{k=1}^i\ell_{ik}^2
$$
implies $|\ell_{ik}|\leq\sqrt{a_{ii}}$, so the factor cannot exhibit the element growth possible in general elimination. In standard floating-point arithmetic, absent overflow or underflow and provided Cholesky runs to completion without encountering a nonpositive radicand, the computed factor $\hat{\bL}$ is the exact Cholesky factor of a nearby symmetric matrix $\bA+\Delta\bA$ [@higham2002]. This is the appropriate backward-stability statement; it does not say that an ill-conditioned system has an accurate forward solution.
:::

::: {.remark name="Condition number of the Cholesky factor"}
Once singular values are available, @cor-svd-spd gives
$$
\kappa_2(\bA)=\frac{\lambda_{\max}(\bA)}{\lambda_{\min}(\bA)},
    \qquad
    \kappa_2(\bL)=\sqrt{\kappa_2(\bA)}.
$$
These are spectral interpretations of structure already visible in the energy and the factorization.
:::

# Sparse Cholesky and the Elimination Graph

For a sparse SPD matrix, the Cholesky factor can have many more nonzero entries than the matrix itself. These new entries are called **fill**. Fill determines the memory and the arithmetic of a sparse factorization, and it depends strongly on the order in which the unknowns are eliminated. A graph associated with the matrix predicts the fill before any arithmetic is done.

::: {#def-matrix-graph name="Graph of a Symmetric Matrix"}
The graph of a symmetric matrix $\bA\in\fR^{n\times n}$ has vertices $1,\dots,n$ and an edge $\{i,j\}$ for each pair $i\neq j$ with $a_{ij}\neq 0$. The neighbors of a vertex $v$ are the vertices joined to $v$ by an edge, and the degree of $v$ is the number of its neighbors.
:::

::: {#thm-elimination-graph name="Elimination as a Graph Operation"}
Let $\bA$ be SPD with graph $G$, and partition $\bA$ as in the proof of @thm-cholesky, with first column $(\alpha,\br^T)^T$ and trailing block $\bB$, indexing the entries of $\br$ and the rows and columns of $\bB$ and $\bS$ by $\{2,\dots,n\}$. The strictly subdiagonal entries of the first column of $\bL$ are nonzero exactly in the rows of the neighbors of vertex $1$ (with diagonal entry $\ell_{11}=\sqrt{\alpha}>0$). Apart from exact numerical cancellation, the graph of the Schur complement $\bS=\bB-\br\br^T/\alpha$ is obtained from $G$ by deleting vertex $1$ and joining every pair of its neighbors by an edge.
:::

::: proof
Indexing $\br$, $\bB$, and $\bS$ by $\{2,\dots,n\}$, we have $\ell_{11}=\sqrt{\alpha}>0$ and $\ell_{i1}=r_i/\sqrt{\alpha}$, so $\ell_{i1}\neq 0 \iff r_i=a_{i1}\neq 0$, i.e., $i$ neighbors vertex $1$ in $G$. In the Schur complement
$$
s_{ij}=b_{ij}-\frac{r_ir_j}{\alpha}\qquad (i,j\in\{2,\dots,n\}),
$$
whenever distinct $i,j$ both neighbor vertex $1$, $r_ir_j\neq 0$, so (absent exact cancellation) $s_{ij}\neq 0$ even if $b_{ij}=0$—turning the neighbors of $1$ into a **clique**. If either $i$ or $j$ does not neighbor $1$, $r_ir_j=0$ and $s_{ij}=b_{ij}$, adding no edge [@davis2006].
:::

::: {.exercise .check}
Consider an SPD matrix of order five whose only off-diagonal nonzeros lie in its first row and column. Its graph is a star. Draw the elimination graphs with the center first and with the center last; count the nonzeros of $\bL$ in each case, assuming no cancellation.
:::

Applying @thm-elimination-graph repeatedly describes the whole factorization. Eliminating a vertex turns its remaining neighbors into a clique, and the strictly subdiagonal nonzero pattern of column $k$ of $\bL$ is the set of neighbors of vertex $k$ at the moment it is eliminated. Reordering the unknowns by a permutation $\bP$ and factoring $\bP\bA\bP^T$ changes the elimination order and therefore the fill, without changing the solution.

::: {.example name="An arrow matrix"}
Let $\bA$ be SPD with nonzero entries only on the diagonal and in the first row and column. Its graph is a star with center $1$. If the center is eliminated first, its $n-1$ neighbors become a clique, the Schur complement is full, and $\bL$ has about $n^2/2$ nonzero entries. If the center is eliminated last, every leaf has the center as its only neighbor, no edges are added, and $\bL$ has $2n-1$ nonzero entries. The two orders give the same solution at costs of $O(n^3)$ and $O(n)$ flops.
:::

::: {.remark name="Fill-reducing orderings"}
Finding the ordering with the least fill is NP-complete [@yannakakis1981], so practical codes use heuristics. The **minimum degree** heuristic always eliminates a vertex of smallest current degree $d$, bounding the number of new edges created at that step by $\binom{d}{2} = d(d-1)/2$; practical implementations track dynamic vertex degrees efficiently using degree-indexed buckets [@davis2006]. **Nested dissection** instead removes a small set of vertices that separates the graph into two parts, orders the separator last, and recurses on the parts.
:::

Nested dissection determines the cost of sparse Cholesky for the two-dimensional five-point Poisson matrix (@def-poisson-2d in [Linear Operators and the Poisson Equation](operators.md)). On an $N\times N$ grid with $n=N^2$ unknowns, the natural row-by-row order gives a factor with bandwidth $N$, so $\bL$ has about $n^{3/2}$ nonzero entries and the factorization costs about $n^2$ flops. Nested dissection with grid lines as separators reduces these to $O(n\log n)$ nonzero entries and $O(n^{3/2})$ flops [@george1973]. On an $N\times N\times N$ grid, separators are planes with $n^{2/3}$ vertices, and nested dissection leaves $O(n^{4/3})$ nonzero entries and $O(n^2)$ flops. The growth of the factor with $n$ is the reason that large three-dimensional problems are solved by the iterative methods of [Iterative Methods for Linear Systems](iterative.md).

# Further Exercises

::: {.exercise .check}
Compute the Cholesky factor of
$$
\bA=\begin{pmatrix}9&3&-6\\3&26&-7\\-6&-7&9\end{pmatrix}
$$
by hand, then use it to solve $\bA\bx=(6,44,2)^T$.
:::

::: {.exercise .derive}
Prove that the largest entry of an SPD matrix in absolute value lies on the main diagonal. Begin with a $2\times 2$ principal submatrix (@thm-spd-first-consequences) and choose a useful vector, or use its positive determinant.
:::

::: {.exercise .derive}
Use @thm-elimination-graph to prove that, apart from cancellation, $\ell_{ij}\neq 0$ for $i>j$ exactly when $G$ contains a path from $i$ to $j$ whose interior vertices all precede $j$ in the elimination order.
:::

::: {.exercise .compute}
Assemble the five-point Poisson matrix (@def-poisson-2d in [Linear Operators and the Poisson Equation](operators.md)) on an $N\times N$ grid for $N=20,40,80$. Factor it with a sparse direct solver using the natural order and a minimum degree order, and report the number of nonzero entries in the factors and the factorization times.
:::

::: {#exr-spd-exercises .explore}
Show that $\|\bx\|_{\bA}=\|\bL^T\bx\|_2$. Use this identity to interpret the $\bA$-unit sphere as the inverse image of the Euclidean unit sphere, without mentioning eigenvalues.
:::
