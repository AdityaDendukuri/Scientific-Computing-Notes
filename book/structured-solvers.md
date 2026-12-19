---
title: 'Factorization Updates'
---

We derive the low-rank reduction for changes of rank one and then for changes of rank $r$. A separate construction uses neighboring block interactions to keep elimination local. In both cases, the amount of work saved depends on which entries change and on the conditioning of the remaining solves.

# Rank-One Changes and the Sherman–Morrison Formula

Let a factorization of a nonsingular matrix $\bA$ already be available. Suppose the matrix changes to $\bA+\bu\bv^T$. A fresh dense factorization costs $O(n^3)$ operations. The rank-one formula replaces it by solves with the old factors and a few inner products.

For a solution of $(\bA+\bu\bv^T)\bx=\bb$, let $\gamma=\bv^T\bx$. The system then reads $\bA\bx=\bb-\gamma\bu$. If $\by$ and $\bz$ solve $\bA\by=\bb$ and $\bA\bz=\bu$, respectively, then $\bx=\by-\gamma\bz$. Taking the inner product with $\bv$ gives a scalar equation,
$$
(1+\bv^T\bz)\gamma=\bv^T\by.
$$
Thus two solves with the old matrix and one scalar division determine the correction, provided the coefficient of $\gamma$ is nonzero. The following theorem states the same calculation as an identity for the inverse.

::: {#thm-sherman-morrison name="Sherman–Morrison Formula"}
Let $\bA\in\fR^{n\times n}$ be nonsingular, and let $\bu,\bv\in\fR^{n}$. The updated matrix $\bA+\bu\bv^T$ is nonsingular if and only if
$$
1+\bv^T\bA^{-1}\bu\neq 0.
$$
When this condition holds,
$$
(\bA+\bu\bv^T)^{-1}
    =\bA^{-1}-\frac{\bA^{-1}\bu\bv^T\bA^{-1}}
    {1+\bv^T\bA^{-1}\bu}.
$$
:::

::: proof
Set $\bz=\bA^{-1}\bu$ and $\alpha=1+\bv^T\bz$. Note that $(\bA+\bu\bv^T)\bz=\bu+\bu(\bv^T\bz)=\alpha\bu$.

If $\alpha=0$, then $\bu\neq\bzero$ (else $\alpha=1$), so $\bz=\bA^{-1}\bu\neq\bzero$ satisfies $(\bA+\bu\bv^T)\bz=\bzero$, making $\bA+\bu\bv^T$ singular. If $\alpha\neq 0$, setting $\bB=\bA^{-1}-\bz\bv^T\bA^{-1}/\alpha$ gives
$$
(\bA+\bu\bv^T)\bB
    =(\bI+\bu\bv^T\bA^{-1})-\frac{\alpha\bu\bv^T\bA^{-1}}{\alpha}
    =\bI.
$$
By @cor-square-invertibility, $\bA+\bu\bv^T$ is nonsingular with inverse $\bB$ [@shermanmorrison1950].
:::

::: {.exercise .check}
**A nearly singular correction.** Let $\bA=\bI$, $\bu=-(1-\delta)\be_1$, and $\bv=\be_1$. Compute the Sherman–Morrison denominator and the updated inverse. Explain why the correction amplifies roundoff as $\delta\to 0$, even though solving with the base matrix is perfectly conditioned.
:::

::: {#def-sherman-morrison-solve name="Sherman–Morrison Solve"}
To solve $(\bA+\bu\bv^T)\bx=\bb$ from stored factors of $\bA$:

1.  Solve $\bA\bz=\bu$ once for the update.

2.  Compute $\alpha=1+\bv^T\bz$. Refactor the updated matrix if $\alpha$ is zero or so small that division by it would magnify roundoff.

3.  For each right-hand side, solve $\bA\by=\bb$.

4.  Compute
    $$
    \bx=\by-\bz\frac{\bv^T\by}{\alpha}.
    $$

The algorithm never forms $\bA^{-1}$.
:::

::: example
Let
$$
\bA=\begin{pmatrix}2&0\\0&3\end{pmatrix},\qquad
    \bu=\begin{pmatrix}1\\1\end{pmatrix},\qquad
    \bv=\begin{pmatrix}1\\-1\end{pmatrix},\qquad
    \bb=\begin{pmatrix}1\\0\end{pmatrix}.
$$
The two solves with $\bA$ give $\bz=(1/2,1/3)^T$ and $\by=(1/2,0)^T$. Since $\alpha=1+1/2-1/3=7/6$,
$$
\bx=\by-\bz\frac{1/2}{7/6}
       =\begin{pmatrix}2/7\\-1/7\end{pmatrix}.
$$
Multiplication by $\bA+\bu\bv^T=\begin{pmatrix}3&-1\\1&2\end{pmatrix}$ verifies the solution.
:::

::: {.exercise .check}
**Sherman–Morrison by hand.** Repeat the worked example above with $\bb=(0,1)^T$. Compute the corrected solution from @def-sherman-morrison-solve, and verify it by multiplying with $\bA+\bu\bv^T$.
:::

::: {.remark name="Cost of a rank-one change"}
With a dense LU factorization, preparing the correction requires one $O(n^2)$ solve. Each new right-hand side requires one further solve and $O(n)$ correction work. A fresh $O(n^3)$ factorization is avoided. For a sparse factorization, the same comparison uses the measured cost of a triangular solve rather than the dense estimate.
:::

# Low-Rank Updates and the Woodbury Formula

A change described by $r$ pairs of vectors has the form $\bA+\bU\bV^T$, where $\bU$ and $\bV$ have $r$ columns and $r\ll n$. The correction requires an $r\times r$ system. This small system determines both the cost and the reliability of the update.

::: {#thm-woodbury name="Woodbury Formula"}
Let $\bA\in\fR^{n\times n}$ be nonsingular, and let $\bU,\bV\in\fR^{n\times r}$. Define
$$
\bG=\bI_r+\bV^T\bA^{-1}\bU.
$$
The matrix $\bA+\bU\bV^T$ is nonsingular if and only if $\bG$ is nonsingular. In that case,
$$
(\bA+\bU\bV^T)^{-1}
    =\bA^{-1}-\bA^{-1}\bU\bG^{-1}\bV^T\bA^{-1}.
$$
:::

::: proofmap
Map null vectors between $\bG$ and $\bA+\bU\bV^T$ to apply @cor-square-invertibility, then verify the inverse by direct right-multiplication.
:::

::: proof
If $\bG\bc=\bzero$ with $\bc\neq\bzero$, then $\bU\bc\neq\bzero$ (else $\bG\bc=\bc$), so $\bx=\bA^{-1}\bU\bc\neq\bzero$ satisfies $(\bA+\bU\bV^T)\bx=\bU(\bI_r+\bV^T\bA^{-1}\bU)\bc=\bU\bG\bc=\bzero$. Conversely, if $(\bA+\bU\bV^T)\bx=\bzero$ with $\bx\neq\bzero$, then $\bc=\bV^T\bx\neq\bzero$ (else $\bA\bx=\bzero$) and $\bx=-\bA^{-1}\bU\bc$, so
$$
\bG\bc=\bc+\bV^T\bA^{-1}\bU\bc=\bV^T\bx-\bV^T\bx=\bzero.
$$
By @cor-square-invertibility, $\bA+\bU\bV^T$ is nonsingular iff $\bG$ is nonsingular. When $\bG$ is nonsingular,
$$
\begin{align*}
    (\bA+\bU\bV^T)\left(\bA^{-1}-\bA^{-1}\bU\bG^{-1}\bV^T\bA^{-1}\right)
    &= \bI_n + \bU\left(\bI_r - (\bI_r + \bV^T\bA^{-1}\bU)\bG^{-1}\right)\bV^T\bA^{-1} \\
    &= \bI_n + \bU(\bI_r - \bG\bG^{-1})\bV^T\bA^{-1} = \bI_n,
\end{align*}
$$
which identifies the inverse by @cor-square-invertibility [@woodbury1950].
:::

::: {.exercise .derive}
**Matrix determinant lemma.** Under the hypotheses of @thm-woodbury, prove
$$
\det(\bA+\bU\bV^T)=\det(\bA)\det(\bI_r+\bV^T\bA^{-1}\bU).
$$
Begin with $\bA+\bU\bV^T=\bA(\bI+\bA^{-1}\bU\bV^T)$ and prove the needed identity $\det(\bI+\bX\bY)=\det(\bI+\bY\bX)$ using a block determinant in two different orders.
:::

::: {#def-woodbury-solve name="Woodbury Solve"}
Let stored factors of $\bA$ be available.

1.  Solve the block system $\bA\bW=\bU$.

2.  Form $\bG=\bI_r+\bV^T\bW$ and factor the small matrix $\bG$.

3.  For a right-hand side matrix $\bB$, solve $\bA\bY=\bB$.

4.  Solve $\bG\bC=\bV^T\bY$ and return
    $$
    \bX=\bY-\bW\bC.
    $$

When several right-hand sides are available, solve them together. This is usually faster than solving one column at a time.
:::

The setup requires $r$ solves with the old factors, the product $\bV^T\bW$, and one factorization of order $r$. Each later right-hand side requires one old solve, two products involving an $n\times r$ matrix, and one small solve. For dense factors, the setup costs $O(rn^2+nr^2+r^3)$ rather than $O(n^3)$. This comparison favors Woodbury only when $r$ remains small.

::: {.remark name="Transpose solves"}
The same retained factors also solve the transposed updated system $(\bA+\bU\bV^T)^T\bx=\bb$. Compute $\bZ=\bA^{-T}\bV$ and form
$$
\bG^T=\bI_r+\bU^T\bZ.
$$
The transpose solve then follows the same four steps of @def-woodbury-solve, replacing solves with $\bA$ by solves with $\bA^T$, replacing $\bG$ by $\bG^T$, and interchanging the roles of $\bU$ and $\bV$. No factorization of the full transpose is needed when the base factor already supports a transpose solve.
:::

::: {.remark name="Updating only the inverse diagonal"}
Suppose the diagonal of $\bA^{-1}$ is already known. The corrected diagonal follows from
$$
\operatorname{diag}\bigl((\bA+\bU\bV^T)^{-1}\bigr)
    =\operatorname{diag}(\bA^{-1})
    -\operatorname{diag}(\bW\bG^{-1}\bZ^T),
$$
where $\bW=\bA^{-1}\bU$ and $\bZ=\bA^{-T}\bV$. Only the diagonal of the final product is needed. The full inverse should not be formed. When no diagonal is known in advance, [Randomized Methods in Linear Algebra](randomized.md) estimates the whole diagonal of $\bA^{-1}$ from a few random probes and one factorization.
:::

::: {#prp-changed-rows-columns name="Changes in a Few Rows and Columns"}
Let $\bA$ and $\bB$ be square matrices that differ only in rows and columns indexed by a set of size $k$. Then $\bB-\bA$ has rank at most $2k$.
:::

::: proof
Let $\bE\in\fR^{n\times k}$ collect the columns of $\bI_n$ for the $k$ changed indices, and set $\bP=\bE\bE^T$ and $\bD=\bB-\bA$. Since $\bD$ vanishes outside the changed rows and columns, $(\bI-\bP)\bD(\bI-\bP)=\bzero$, so
$$
\bD=\bP\bD+(\bI-\bP)\bD\bP+(\bI-\bP)\bD(\bI-\bP)
    =\bE(\bE^T\bD)+\bigl((\bI-\bE\bE^T)\bD\bE\bigr)\bE^T.
$$
Each summand factors through an $n\times k$ left factor ($\bE$ or $(\bI-\bE\bE^T)\bD\bE$), so each has rank at most $k$, giving $\operatorname{rank}(\bB-\bA)=\dim\mathcal{R}(\bD)\leq 2k$.
:::

This rank bound is useful when a model changes by adding, removing, or modifying a few states. The changed rows are stored once, and the changed columns are stored after their overlap with those rows has been removed. Woodbury then corrects the retained factorization with rank at most $2k$.

::: {.remark name="When to refactor"}
The small matrix $\bG$ can be sensitive to roundoff. A reliable implementation estimates that sensitivity, checks the residual of the corrected solution, and computes a fresh factorization when either check fails. No fixed update-count limit or sensitivity threshold applies to all problems. Choose such thresholds in relation to the requested accuracy, and compare against a fresh solve when validating an implementation.
:::

# Tridiagonal Systems

Low rank describes how a matrix changes. Banded structure describes which unknowns interact. A tridiagonal matrix couples each unknown only to its two neighbors. Gaussian elimination preserves this pattern when no row interchange is required, so the solve takes linear rather than cubic work.

::: {#def-thomas name="Thomas Algorithm"}
Consider the equations
$$
a_i x_{i-1}+d_i x_i+c_i x_{i+1}=r_i,
$$
with the missing endpoint terms omitted. Let $\widetilde d_1=d_1$ and $\widetilde r_1=r_1$. For $i=2,\ldots,n$, compute
$$
\begin{align*}
    m_i&=\frac{a_i}{\widetilde d_{i-1}}, \\
    \widetilde d_i&=d_i-m_i c_{i-1}, \\
    \widetilde r_i&=r_i-m_i\widetilde r_{i-1}.
\end{align*}
$$
Backward substitution gives
$$
x_n=\frac{\widetilde r_n}{\widetilde d_n},\qquad
    x_i=\frac{\widetilde r_i-c_i x_{i+1}}{\widetilde d_i},
    \quad i=n-1,\ldots,1.
$$
:::

::: {#prp-thomas-cost name="Correctness and Cost of Tridiagonal Elimination"}
If every modified pivot $\widetilde d_i$ ($i = 1, \dots, n$) is nonzero, the Thomas algorithm computes the exact solution of the $n\times n$ tridiagonal system in exactly $8n - 7$ floating-point operations and $O(n)$ storage. The diagonal and right-hand side may be overwritten, so the additional storage can be constant when the input need not be retained.
:::

::: proof
By induction on $i$, row $i-1$ reduces to $\widetilde d_{i-1} x_{i-1} + c_{i-1} x_i = \widetilde r_{i-1}$; subtracting $m_i = a_i / \widetilde d_{i-1}$ times it from row $i$ yields $\widetilde d_i x_i + c_i x_{i+1} = \widetilde r_i$ (no $x_{n+1}$ term at $i=n$), and backward substitution solves the resulting upper bidiagonal system (the $1\times 1$ case of @thm-block-tridiagonal-lu).

Each of the $n-1$ forward steps uses $1$ division, $2$ multiplications, and $2$ subtractions ($5(n-1)$ flops). Backward substitution uses $1$ division for $x_n$ plus $3$ flops per remaining unknown ($1 + 3(n-1)$ flops), totaling $8n - 7$ flops. Input storage is $4n - 2 = O(n)$ numbers, and overwriting $d_i, r_i$ with $\widetilde d_i, \widetilde r_i$ requires only $O(1)$ extra storage (assuming all pivots $\widetilde d_i \neq 0$).
:::

::: {.remark name="Pivoting"}
The Thomas algorithm is unpivoted elimination. It is safe for important classes such as symmetric positive definite tridiagonal matrices, but a general tridiagonal matrix can have a zero or dangerously small pivot. In that case, use a tridiagonal solver with pivoting or a general banded factorization, even though pivoting may enlarge the band.
:::

# Block-Tridiagonal Systems

Many models place several unknowns at each location or time level. Grouping those unknowns produces a block-tridiagonal matrix. The scalar divisions in the Thomas algorithm become solves with dense diagonal blocks, and the scalar updates become matrix products.

::: {#def-block-tridiagonal name="Block-Tridiagonal Matrix"}
A block-tridiagonal matrix has the form
$$
\bA=
\begin{pmatrix}
\bD_1 & \bU_1 \\
\bL_1 & \bD_2 & \bU_2 \\
& \ddots & \ddots & \ddots \\
&& \bL_{s-1} & \bD_s
\end{pmatrix}.
$$
The diagonal blocks $\bD_k$ are square. Neighboring blocks may have different sizes, so $\bU_k$ and $\bL_k$ may be rectangular.
:::

::: {#thm-block-tridiagonal-lu name="Block-Tridiagonal LU Factorization"}
Let $\bS_1=\bD_1$. For $k=1,\ldots,s-1$, suppose $\bS_k$ is nonsingular and compute
$$
\bM_k\bS_k=\bL_k,\qquad
    \bS_{k+1}=\bD_{k+1}-\bM_k\bU_k.
$$
Then $\bA=\mathcal{L}\mathcal{U}$, where $\mathcal{L}$ is block unit lower bidiagonal with subdiagonal blocks $\bM_k$, and $\mathcal{U}$ is block upper bidiagonal with diagonal blocks $\bS_k$ and superdiagonal blocks $\bU_k$. Moreover, $\bA$ is nonsingular if and only if the final block $\bS_s$ is nonsingular.
:::

::: proof
Block row $i$ of $\mathcal{L}$ is nonzero only in columns $i-1$ and $i$, and those rows of $\mathcal{U}$ reach only columns $i-1,i,i+1$, so $\mathcal{L}\mathcal{U}$ is block tridiagonal. Multiplying out gives
$$
\begin{align*}
    (\mathcal{L}\mathcal{U})_{k,k+1} &= \bI\bU_k = \bU_k, &
    (\mathcal{L}\mathcal{U})_{k+1,k} &= \bM_k\bS_k = \bL_k, \\
    (\mathcal{L}\mathcal{U})_{1,1} &= \bI\bS_1 = \bD_1, &
    (\mathcal{L}\mathcal{U})_{k,k} &= \bM_{k-1}\bU_{k-1} + \bS_k = \bD_k \quad (k\geq 2),
\end{align*}
$$
so $\mathcal{L}\mathcal{U}=\bA$. Finally, $\det\bA=\det\mathcal{L}\det\mathcal{U}=1\cdot\prod_{k=1}^s\det\bS_k$, which is nonzero (with $\bS_1,\dots,\bS_{s-1}$ nonsingular) iff $\bS_s$ is nonsingular.
:::

::: {.exercise .derive}
**Thomas as scalar block elimination.** Take every block in @thm-block-tridiagonal-lu to have size one. Derive the three forward recurrences in @def-thomas and the backward substitution formula. Identify the modified scalar pivot with the scalar Schur complement.
:::

The equation $\bM_k\bS_k=\bL_k$ should not be evaluated with an inverse. Instead, solve the transposed system
$$
\bS_k^T\bM_k^T=\bL_k^T
$$
using the stored factorization of $\bS_k$.

::: {#def-block-sweeps name="Block Forward and Backward Sweeps"}
Partition the right-hand side into blocks $\bb_k$. First compute
$$
\begin{align*}
    \by_1&=\bb_1, \\
    \by_k&=\bb_k-\bM_{k-1}\by_{k-1},\qquad k=2,\ldots,s.
\end{align*}
$$
Then solve backward:
$$
\begin{align*}
    \bS_s\bx_s&=\by_s, \\
    \bS_k\bx_k&=\by_k-\bU_k\bx_{k+1},\qquad k=s-1,\ldots,1.
\end{align*}
$$
The same recurrences accept several right-hand sides at once.
:::

::: {.exercise .derive}
**Transpose block solve.** Starting from $\bA=\mathcal{L}\mathcal{U}$ in @thm-block-tridiagonal-lu, derive the two sweeps for $\bA^T\bx=\bb$. State the direction of each sweep and identify which stored off-diagonal block it uses.
:::

::: {.remark name="Work and storage"}
If there are $s$ blocks of comparable size $p$, the factorization costs $O(sp^3)$ operations and stores $O(sp^2)$ numbers. A solve with $q$ right-hand sides costs $O(sp^2q)$. Since the full order is $n=sp$, the factorization cost is $O(n^3/s^2)$. Unequal neighboring block sizes add rectangular products, so the largest block often controls the cost.
:::

# The Symmetric Positive Definite Case

When the block-tridiagonal matrix is symmetric positive definite, block Cholesky removes the need for pivoting and stores only one off-diagonal side. The key fact is that every diagonal Schur complement remains positive definite.

::: {#thm-spd-schur-complement name="Positive Definite Schur Complement"}
Let
$$
\bA=\begin{pmatrix}\bD&\bB^T\\\bB&\bC\end{pmatrix}
$$
be symmetric positive definite. Then $\bD$ is positive definite, and the Schur complement
$$
\bC-\bB\bD^{-1}\bB^T
$$
is positive definite.
:::

::: proof
Testing $\bA$ on $(\bx^T,\bzero^T)^T$ for $\bx\neq\bzero$ gives $\bx^T\bD\bx>0$, so $\bD$ is SPD (symmetric as a principal block of $\bA$) and $\bD^{-1}$ exists (@thm-spd-first-consequences) and is symmetric.

For any $\by\neq\bzero$, set $\bx=-\bD^{-1}\bB^T\by$; then $(\bx^T,\by^T)^T\neq\bzero$, so
$$
\begin{align*}
    0 < \begin{pmatrix}\bx\\\by\end{pmatrix}^T
        \begin{pmatrix}\bD&\bB^T\\\bB&\bC\end{pmatrix}
        \begin{pmatrix}\bx\\\by\end{pmatrix}
    &= \bx^T\bD\bx + 2\bx^T\bB^T\by + \by^T\bC\by \\
    &= \by^T\bB\bD^{-1}\bB^T\by - 2\by^T\bB\bD^{-1}\bB^T\by + \by^T\bC\by
     = \by^T(\bC - \bB\bD^{-1}\bB^T)\by.
\end{align*}
$$
Since $\bC$ and $\bB\bD^{-1}\bB^T$ are symmetric, $\bC - \bB\bD^{-1}\bB^T$ is SPD.
:::

Block Cholesky follows the same order as block LU. Factor $\bS_k=\bF_k\bF_k^T$, solve
$$
\bC_k\bF_k^T=\bL_k,
$$
and update
$$
\bS_{k+1}=\bD_{k+1}-\bC_k\bC_k^T.
$$
Partitioning $\bA$ into block $1$ and the remaining blocks $2,\dots,s$, the only nonzero block below $\bD_1$ in block column $1$ is $\bL_1$, so $\bB\bD_1^{-1}\bB^T$ is nonzero only in its leading block $\bL_1\bD_1^{-1}\bL_1^T = \bC_1\bC_1^T$; hence the trailing Schur complement remains block-tridiagonal and, by @thm-spd-schur-complement, SPD. Repeating this step inductively shows that every $\bS_k$ remains SPD, and the stored factors form a block lower-bidiagonal Cholesky factor of $\bA$.

# Block Structure and Factor Reuse

A block order need not be visible in the original row numbering. Form an undirected graph with one vertex for each index $1, \dots, n$ and an edge $\{i,j\}$ ($i \neq j$) whenever $a_{ij} \neq 0$ or $a_{ji} \neq 0$. Assume first that this graph is connected (otherwise apply the same construction to each connected component separately, which decouples the system into independent diagonal blocks). Choose one or more starting vertices and label every vertex by its shortest-path graph distance from them. Because the labels at the endpoints of any edge differ by at most one, grouping vertices with equal labels produces a block-tridiagonal matrix.

::: {.remark name="Block width"}
The sizes of the levels matter as much as their number. A poor starting set can place many rows in one level and create an expensive dense block. A useful ordering keeps the largest level small and avoids abrupt changes between neighboring level sizes. Before factorization, check that every nonzero lies in a diagonal block or one of the two neighboring block bands.
:::

Local changes permit a second form of reuse. Suppose block $j$ is the first one that changes. The factors before it remain valid, but the connection between blocks $j-1$ and $j$ touches the changed part. Keep the earlier factors, recompute this connection, and factor blocks $j$ through the end. Keeping the old connection would give the wrong Schur complement.

::: {.exercise .explore}
**Choosing the reuse method.** Consider a sequence of $n\times n$ linear systems starting from a factored matrix $\bA$, under four scenarios: (a) only the right-hand side $\bb$ changes; (b) $k \ll n$ scattered rows and columns change; (c) $\bA$ is block-tridiagonal with $s$ blocks of size $p$ and only the final two blocks change; (d) a large fraction of the matrix changes, or the Woodbury matrix $\bG$ becomes nearly singular. For each scenario, recommend whether to reuse the stored factors directly, apply Sherman–Morrison/Woodbury, refactor from the first changed block, or compute a fresh factorization, and justify your choice using the operation counts and stability conditions in this chapter.
:::

# Further Exercises

::: {.exercise .check}
**Changed rows and columns.** Work through @prp-changed-rows-columns for two changed indices. Construct the two factors with at most four columns, show explicitly how the overlap of the changed rows and columns is counted once, and identify a case in which the actual rank is smaller than four.
:::

::: {.exercise .compute}
**Low-rank solve versus refactorization.** Let $\bA$ be a diagonally dominant dense matrix and change $k$ rows and columns. Compare a fresh LU factorization with a Woodbury correction for several values of $n$ and $k$. Report the initial cost, the time per right-hand side, the relative residual, and the difference from a fresh solve. Find how many right-hand sides are needed before reuse saves time overall.
:::

::: {.exercise .check}
**A two-block Cholesky solve.** Consider
$$
\bD_1=\begin{pmatrix}4&1\\1&3\end{pmatrix},\qquad
    \bL_1=\begin{pmatrix}-1&0\\0&-1\end{pmatrix},\qquad
    \bD_2=\begin{pmatrix}3&1\\1&2\end{pmatrix},
$$
with upper block $\bL_1^T$. Compute the first Cholesky block, the scaled lower block, and the second Schur complement. Then solve the system with right-hand side $(1,0,0,1)^T$ and check the residual.
:::

::: {.exercise .check}
**Graph-distance blocks.** For the five-point grid graph on a $3\times 3$ lattice, label every vertex by its distance from a corner. List the block sizes and verify that every edge joins equal or adjacent levels. Repeat with the center vertex as the seed and compare the largest block.
:::

::: {#exr-structured-solvers .compute}
**Woodbury or partial refactorization.** Construct a sequence of block-tridiagonal matrices in which the final two blocks change at every step. Implement both a low-rank correction and a refactorization that begins at the first changed block. Compare their cost and residual as the block size and update rank vary. Use the operation counts in this chapter to explain when one method becomes faster than the other.
:::

::: reading
Golub and Van Loan give the standard dense matrix treatment, while Davis develops the sparse direct viewpoint [@golubvanloan2013; @davis2006]. Demmel and Higham are useful guides to deciding when an algebraically correct update may still be unsafe in floating-point arithmetic [@demmel1997; @higham2002].
:::
