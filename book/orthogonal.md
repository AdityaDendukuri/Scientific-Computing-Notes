---
title: 'Orthogonal Transformations and the QR Factorization'
---

Changing to an orthonormal basis preserves Euclidean distances. This lets us simplify a matrix without magnifying the errors already present in a vector. We construct such changes of basis by reflections and by subtracting projections.

The resulting QR factorization records each original column in an orthonormal basis. Its triangular factor records the coefficients of those columns. The same construction will turn least squares into a triangular solve.

::: example
Consider the $3\times 2$ matrix
$$
\bA = \begin{pmatrix} 3 & 3 \\ 4 & 4 \\ 0 & 5 \end{pmatrix}.
$$
Its first column $\ba_1=(3,4,0)^T$ has length $5$, giving the unit vector $\bq_1=\tfrac{1}{5}(3,4,0)^T$. The second column satisfies $\ba_2 = 5\bq_1 + 5\be_3$, where $\bq_2=\be_3=(0,0,1)^T$ is perpendicular to $\bq_1$. Writing these relations in matrix form yields
$$
\bA = \begin{pmatrix} 3/5 & 0 \\ 4/5 & 0 \\ 0 & 1 \end{pmatrix}
    \begin{pmatrix} 5 & 5 \\ 0 & 5 \end{pmatrix}
    = \bQ_1 \bR_1,
$$
where $\bQ_1^T\bQ_1 = \bI_2$ and $\bR_1$ is upper triangular. In the orthonormal coordinates $(\bq_1,\bq_2)$, solving a system or projecting onto $\mathcal{R}(\bA)$ reduces to simple triangular arithmetic.
:::

# Orthogonality, Isometry, and Invariance

::: {#def-orthogonal-matrix name="Orthogonal Matrix"}
A square matrix $\bQ \in \fR^{n \times n}$ is termed **orthogonal** if its columns form an orthonormal basis for $\fR^n$. Equivalently,
$$
\bQ^T\bQ = \bQ\bQ^T = \bI_n \iff \bQ^{-1} = \bQ^T.
$$
For rectangular matrices $\bQ \in \fR^{m \times n}$ with $m \geq n$, we say that $\bQ$ has orthonormal columns if $\bQ^T\bQ = \bI_n$.
:::

::: {#thm-orthogonal-invariance name="Geometric Invariance Properties of Orthogonal Transformations"}
Let $\bQ \in \fR^{m \times n}$ with $m \geq n$ have orthonormal columns ($\bQ^T\bQ = \bI_n$). For all vectors $\bx, \by \in \fR^n$, the transformation $\bx \mapsto \bQ\bx$ satisfies:

1.  **Inner Product Preservation:** $\langle \bQ\bx, \bQ\by \rangle = (\bQ\bx)^T(\bQ\by) = \bx^T\by = \langle \bx, \by \rangle$.

2.  **Isometry and Unit 2-Norm:** $\|\bQ\bx\|_2 = \|\bx\|_2$ and $\|\bQ\|_2 = 1$.

If in addition $\bQ \in \fR^{n \times n}$ is square orthogonal ($\bQ^{-1} = \bQ^T$), then:

3.  **Perfect Conditioning:** $\kappa_2(\bQ) = \|\bQ\|_2 \|\bQ^{-1}\|_2 = 1$.

4.  **Determinant:** $\det(\bQ) = \pm 1$, where the sign records whether orientation is preserved or reversed.
:::

::: proof
1.  Using $\bQ^T\bQ=\bI_n$ (squareness is not needed),
    $$
    (\bQ\bx)^T(\bQ\by)=\bx^T(\bQ^T\bQ)\by=\bx^T\by.
    $$

2.  Immediate from @thm-orthogonal-unit-norm (with $\|\bQ\bx\|_2=\|\bx\|_2$ also from Part 1 at $\by=\bx$).

3.  Since $\bQ^{-1}=\bQ^T$ is orthogonal, Part 2 gives $\kappa_2(\bQ)=\|\bQ\|_2\|\bQ^T\|_2=1$.

4.  Taking determinants in $\bQ^T\bQ=\bI_n$ yields $1=\det(\bQ^T)\det(\bQ)=(\det\bQ)^2$; since $\det\bQ\in\fR$, $\det\bQ=\pm 1$.
:::

# The QR Factorization

For two independent columns, begin with $\bq_1=\ba_1/\|\ba_1\|_2$. Subtract the projection of $\ba_2$ onto $\bq_1$ and normalize what remains to obtain $\bq_2$. Thus
$$
\ba_1=r_{11}\bq_1,\qquad
 \ba_2=r_{12}\bq_1+r_{22}\bq_2.
$$
Writing these two relations side by side gives a matrix product with an upper triangular factor. Each additional independent column adds one new basis vector in the same way.

::: {#def-qr name="Full and Thin QR Factorizations"}
Let $\bA \in \fR^{m \times n}$ with $m \geq n$.

1.  The **Full QR Factorization** is given by
    $$
    \bA = \bQ\bR = \begin{pmatrix} \bQ_1 & \bQ_2 \end{pmatrix} \begin{pmatrix} \bR_1 \\ \bzero \end{pmatrix},
    $$
    where $\bQ \in \fR^{m \times m}$ is orthogonal, $\bQ_1 \in \fR^{m \times n}$, $\bQ_2 \in \fR^{m \times (m-n)}$, and $\bR_1 \in \fR^{n \times n}$ is upper triangular.

2.  The **Thin (Economy) QR Factorization** retains only the first $n$ columns:
    $$
    \bA = \bQ_1 \bR_1,
    $$
    where $\bQ_1 \in \fR^{m \times n}$ satisfies $\bQ_1^T\bQ_1 = \bI_n$ and $\bR_1 \in \fR^{n \times n}$ is upper triangular.
:::

::: {#prp-qr-uniqueness name="Uniqueness of the Thin QR Factorization"}
Let $\bA\in\fR^{m\times n}$ ($m\geq n$) have full column rank. If $\bA = \bQ_1\bR_1 = \widehat{\bQ}_1\widehat{\bR}_1$ are two thin QR factorizations in which $\bR_1$ and $\widehat{\bR}_1$ have strictly positive diagonal entries, then $\bQ_1 = \widehat{\bQ}_1$ and $\bR_1 = \widehat{\bR}_1$.
:::

::: proof
Full column rank implies $\bx^T\bA^T\bA\bx = \|\bA\bx\|_2^2 > 0$ for $\bx\neq\bzero$, so $\bA^T\bA$ is SPD. Since $\bQ_1^T\bQ_1 = \widehat{\bQ}_1^T\widehat{\bQ}_1 = \bI_n$,
$$
\bR_1^T\bR_1 = \bR_1^T\bQ_1^T\bQ_1\bR_1 = \bA^T\bA = \widehat{\bR}_1^T\widehat{\bQ}_1^T\widehat{\bQ}_1\widehat{\bR}_1 = \widehat{\bR}_1^T\widehat{\bR}_1.
$$
Both $\bR_1^T$ and $\widehat{\bR}_1^T$ are lower triangular with positive diagonals, so Cholesky uniqueness (@thm-cholesky) forces $\bR_1 = \widehat{\bR}_1$. Positive diagonals imply $\bR_1$ is nonsingular, whence $\bQ_1 = \bA\bR_1^{-1} = \widehat{\bQ}_1\widehat{\bR}_1\bR_1^{-1} = \widehat{\bQ}_1$.
:::

::: {.exercise .derive}
Give an alternative direct proof of @prp-qr-uniqueness without appealing to Cholesky uniqueness: from $\bQ_1\bR_1=\widehat{\bQ}_1\widehat{\bR}_1$, show that $\bQ_1^T\widehat{\bQ}_1=\bR_1\widehat{\bR}_1^{-1}$ is both orthogonal and upper triangular, prove that such a matrix with positive diagonal must be $\bI_n$, and deduce $\bR_1=\widehat{\bR}_1$ and $\bQ_1=\widehat{\bQ}_1$.
:::

::: {.remark name="Subspace identification via QR"}
When $\bA$ has full column rank, the columns of $\bQ_1$ form an orthonormal basis for the column space (range) $\mathcal{R}(\bA)$, while by @thm-fundamental-subspaces-orthogonality the columns of $\bQ_2$ form an orthonormal basis for the orthogonal complement $\mathcal{R}(\bA)^\perp = \mathcal{N}(\bA^T)$. For overdetermined least-squares problems where $m \gg n$, the thin factorization requires less storage ($O(mn)$ vs $O(m^2)$) and is used in practical implementations.
:::

# Householder Triangularization

The standard method for computing the QR factorization of a dense matrix is the Householder reflection technique. At each step, a Householder reflector is constructed to zero out all subdiagonal entries of a column simultaneously [@householder1958].

A reflection leaves the component parallel to a mirror unchanged and reverses the perpendicular component. If $\bv$ is normal to the mirror, that perpendicular component of $\by$ is $\bv(\bv^T\by)/(\bv^T\bv)$. Subtracting twice this component gives the formula below.

::: {#def-householder name="Householder Reflector"}
Let $\bv \in \fR^m$ be a nonzero vector. The Householder reflector associated with $\bv$ is the matrix
$$
\bH = \bI - 2 \frac{\bv\bv^T}{\bv^T\bv}.
$$
Geometrically, $\bH$ reflects any vector across the hyperplane orthogonal to $\bv$. Every Householder reflector is symmetric ($\bH^T = \bH$) and orthogonal ($\bH^T\bH = \bH^2 = \bI$).
:::

::: {.exercise .derive}
Let $\bP=\bv\bv^T/(\bv^T\bv)$. Show that $\bP^T=\bP$ and $\bP^2=\bP$, and deduce that $(\bI-2\bP)^2=\bI$. Determine the action of the reflector on $\operatorname{span}\{\bv\}$ and its orthogonal complement.
:::

::: {#thm-householder-vector name="Householder Vector Construction"}
Let $\bx \in \fR^m$ be a nonzero vector, and define
$$
\bv = \bx + \operatorname{sign}(x_1) \|\bx\|_2 \be_1,
$$
where $\operatorname{sign}(x_1) = 1$ if $x_1 \geq 0$ and $-1$ if $x_1 < 0$. Then $\bv \neq \bzero$, and the associated Householder reflector $\bH = \bI - 2\bv\bv^T/(\bv^T\bv)$ satisfies
$$
\bH\bx = -\operatorname{sign}(x_1) \|\bx\|_2 \be_1.
$$
Moreover, the two summands forming $v_1$ have identical signs, avoiding catastrophic cancellation.
:::

::: proof
Orthogonal invariance (@thm-orthogonal-invariance) requires $|\alpha|=\|\bx\|_2$ for $\bH\bx=\alpha\be_1$. Set $\alpha=-\operatorname{sign}(x_1)\|\bx\|_2$ and $\bv=\bx-\alpha\be_1$. The two terms in $v_1=x_1+\operatorname{sign}(x_1)\|\bx\|_2$ share the same sign, avoiding cancellation [@higham2002; @golubvanloan2013] and ensuring $|v_1|=|x_1|+\|\bx\|_2>0$, so $\bv\neq\bzero$. Using $\alpha^2=\|\bx\|_2^2$,
$$
\bv^T\bv
 =(\bx-\alpha\be_1)^T(\bx-\alpha\be_1)
 =\|\bx\|_2^2-2\alpha x_1+\alpha^2
 =2(\bx-\alpha\be_1)^T\bx
 =2\bv^T\bx,
$$
and substituting into $\bH$ yields
$$
\bH\bx
 =\bx-2\bv\frac{\bv^T\bx}{\bv^T\bv}
 =\bx-\bv
 =\alpha\be_1.
$$
:::

If a subcolumn $\bx$ to be reduced is already zero (or already has zeros below its first entry), no reflection is needed and we simply take the identity matrix in place of a reflector. Applying @thm-householder-vector column by column proves that every matrix with at least as many rows as columns has a QR factorization.

::: {#thm-qr-existence name="Existence of QR Factorization via Householder Triangularization"}
Every matrix $\bA \in \fR^{m \times n}$ with $m \geq n$ admits a full QR factorization $\bA = \bQ\bR$ (and hence a thin QR factorization $\bA = \bQ_1\bR_1$). Specifically, there exist orthogonal matrices $\bH_1, \dots, \bH_p \in \fR^{m \times m}$, where $p = n$ if $m > n$ and $p = n - 1$ if $m = n$, such that
$$
\bH_p \cdots \bH_1 \bA = \bR
$$
is upper triangular, and $\bQ = \bH_1 \cdots \bH_p$ is orthogonal with $\bA = \bQ\bR$. Furthermore, multiplying $\bR$ on the left and $\bQ$ on the right by a diagonal sign matrix yields a factorization whose upper triangular factor $\bR_1$ has nonnegative diagonal entries (strictly positive if $\bA$ has full column rank).
:::

::: proofmap
Induct on columns via block-embedded Householder reflectors (@thm-householder-vector), invert the orthogonal product, and adjust diagonal signs.
:::

::: proof
Set $\bA^{(0)} = \bA$ and $p = \min(m-1, n)$ ($p=n$ if $m>n$, $p=n-1$ if $m=n$). Inductively assume $\bA^{(k-1)}$ has zeros below the diagonal in columns $1, \dots, k-1$, and let $\bx_k \in \fR^{m-k+1}$ be entries $k,\dots,m$ of column $k$. Set $\widetilde{\bH}_k = \bI_{m-k+1}$ if $\bx_k = \bzero$, and otherwise let $\widetilde{\bH}_k$ be the reflector of @thm-householder-vector mapping $\bx_k$ to a multiple of $\be_1$. Define the symmetric orthogonal block matrix
$$
\bH_k = \begin{pmatrix} \bI_{k-1} & \bzero \\ \bzero & \widetilde{\bH}_k \end{pmatrix} \in \fR^{m \times m}, \qquad \bA^{(k)} = \bH_k \bA^{(k-1)}.
$$
Left multiplication by $\bH_k$ fixes rows $1, \dots, k-1$, preserves all zeros in rows $k, \dots, m$ of columns $1, \dots, k-1$ ($\widetilde{\bH}_k\bzero = \bzero$), and zeros rows $k+1, \dots, m$ of column $k$.

After $p$ steps, $\bR = \bA^{(p)} = \bH_p \cdots \bH_1 \bA$ is upper triangular with rows $n+1, \dots, m$ zero. Since $\bH_k^{-1} = \bH_k^T = \bH_k$, $\bQ = \bH_1 \cdots \bH_p$ is orthogonal and $\bQ\bR = (\bH_1 \cdots \bH_p)(\bH_p \cdots \bH_1 \bA) = \bA$, giving full and thin QR [@golubvanloan2013].

For nonnegative diagonals, set $\bD = \operatorname{diag}(d_1, \dots, d_m)$ with $d_i = -1$ if $i \leq n$ and $r_{ii} < 0$, and $d_i = 1$ otherwise. Since $\bD^2 = \bI_m$, $\bA = (\bQ\bD)(\bD\bR)$ has upper triangular block $\bD_1\bR_1$ with nonnegative diagonal entries, all strictly positive when $\bA$ has full column rank (as $\bA\bx=\bzero \iff \bR_1\bx=\bzero$ implies $\bR_1$ is nonsingular).
:::

::: {.exercise .check}
Construct the Householder reflector $\bH$ that transforms the vector $\bx = (3, 4)^T$ into $\alpha \be_1 = (-5, 0)^T$. Explicitly write out the $2 \times 2$ matrix $\bH$ and verify that $\bH = \bH^T$ and $\bH^2 = \bI$.
:::

::: {.remark name="Matrix-free application and complexity"}
In numerical algorithms, a Householder matrix $\bH$ is usually stored through its defining vector rather than as an explicit $m \times m$ array. To apply $\bH$ to a vector $\by$, we compute
$$
\bH\by = \by - \left( \frac{2\bv^T\by}{\bv^T\bv} \right) \bv,
$$
which requires only an inner product and a vector update costing $O(m)$ flops. For a matrix $\bA \in \fR^{m \times n}$ with $m \geq n$, computing $\bR$ and the factored Householder vectors requires $2mn^2 - \frac{2}{3}n^3$ flops [@golubvanloan2013]; forming $\bQ_1$ explicitly costs an additional $2mn^2 - \frac{2}{3}n^3$ flops.
:::

# Gram–Schmidt Orthogonalization

The Gram–Schmidt process constructs the thin QR factorization column by column by projecting each column of $\bA$ onto the orthogonal complement of the previously computed basis vectors.

::: {#thm-gram-schmidt-algorithms name="Classical and Modified Gram–Schmidt Algorithms"}
Let $\bA = (\ba_1\ \cdots\ \ba_n) \in \fR^{m \times n}$ ($m \geq n$) have linearly independent columns.

1.  **Classical Gram–Schmidt (CGS):** For $k = 1, \dots, n$,
    $$
    r_{ik} = \bq_i^T \ba_k \quad (i = 1, \dots, k-1), \qquad \bv_k = \ba_k - \sum_{i=1}^{k-1} r_{ik} \bq_i, \qquad r_{kk} = \|\bv_k\|_2, \qquad \bq_k = \frac{\bv_k}{r_{kk}}.
    $$

2.  **Modified Gram–Schmidt (MGS):** For $k = 1, \dots, n$, set $\bv_k^{(1)} = \ba_k$, and for $i = 1, \dots, k-1$,
    $$
    r_{ik} = \bq_i^T \bv_k^{(i)}, \qquad \bv_k^{(i+1)} = \bv_k^{(i)} - r_{ik} \bq_i,
    $$
    followed by $r_{kk} = \|\bv_k^{(k)}\|_2$ and $\bq_k = \bv_k^{(k)} / r_{kk}$.

In exact arithmetic, both algorithms execute without division by zero and produce the identical thin QR factorization $\bA = \bQ_1\bR_1$, with $\bQ_1^T\bQ_1 = \bI_n$ and upper triangular $\bR_1$ having strictly positive diagonal entries.
:::

::: proof
For CGS, induct on $k = 1, \dots, n$ to show that $\bq_1, \dots, \bq_k$ are orthonormal, $\operatorname{span}\{\bq_1,\dots,\bq_k\} = \operatorname{span}\{\ba_1,\dots,\ba_k\}$, and $\ba_k = \sum_{i=1}^k r_{ik}\bq_i$ with $r_{kk} > 0$. For $k=1$, linear independence gives $\ba_1\neq\bzero$, so $r_{11}=\|\ba_1\|_2>0$ and $\bq_1=\ba_1/r_{11}$. Given the claim through $k-1$, $\bv_k = \ba_k - \sum_{i=1}^{k-1} r_{ik}\bq_i \neq \bzero$ (otherwise $\ba_k \in \operatorname{span}\{\bq_1,\dots,\bq_{k-1}\} = \operatorname{span}\{\ba_1,\dots,\ba_{k-1}\}$), so $r_{kk} = \|\bv_k\|_2 > 0$ and $\|\bq_k\|_2 = 1$. For any $j < k$,
$$
\bq_j^T \bv_k = \bq_j^T\ba_k - \sum_{i=1}^{k-1} r_{ik} (\bq_j^T\bq_i) = \bq_j^T\ba_k - r_{jk} = 0,
$$
giving $\bq_j^T\bq_k = 0$. Rearranging $\bv_k = r_{kk}\bq_k$ yields $\ba_k = \sum_{i=1}^k r_{ik}\bq_i$, matching spans and assembling to $\bA = \bQ_1\bR_1$ with $\bQ_1^T\bQ_1 = \bI_n$.

For MGS, inductively assume $\bq_1, \dots, \bq_{k-1}$ match CGS. Expanding $\bv_k^{(i)} = \ba_k - \sum_{l=1}^{i-1} r_{lk}\bq_l$ and using $\bq_i^T\bq_l = 0$ ($l < i$) yields
$$
r_{ik}^{\text{MGS}} = \bq_i^T \bv_k^{(i)} = \bq_i^T\ba_k - \sum_{l=1}^{i-1} r_{lk}(\bq_i^T\bq_l) = \bq_i^T\ba_k = r_{ik}^{\text{CGS}} \qquad (1 \leq i < k),
$$
so $\bv_k^{(k)} = \bv_k$ and hence $r_{kk}$ and $\bq_k$ agree with CGS.
:::

::: {.exercise .check}
Compute the thin QR factorization of $\bA = \begin{pmatrix} 1 & 1 \\ 1 & 2 \\ 1 & 3 \end{pmatrix}$ by hand using Modified Gram–Schmidt. Verify $\bQ_1^T\bQ_1 = \bI_2$ and $\bQ_1\bR_1 = \bA$.
:::

::: {.exercise .compute}
Implement CGS, MGS, and Householder QR on the Lauchli matrix
$$
\bA(\varepsilon) = \begin{pmatrix} 1 & 1 & 1 \\ \varepsilon & 0 & 0 \\ 0 & \varepsilon & 0 \\ 0 & 0 & \varepsilon \end{pmatrix}
$$
for $\varepsilon = 10^{-3}, 10^{-5}, 10^{-7}, 10^{-8}$. Compare the loss of orthogonality $\|\bQ_1^T\bQ_1 - \bI_3\|_2$ across the three methods as $\varepsilon$ decreases, and explain what happens if $r_{kk}=0$ is encountered for linearly dependent columns.
:::

::: {.remark name="Stability hierarchy among orthogonalization methods"}
In exact arithmetic, CGS and MGS produce the identical $\bQ_1$ and $\bR_1$ (by @thm-gram-schmidt-algorithms, since $r_{kk} > 0$). In floating-point arithmetic their organization matters:

1.  Classical Gram–Schmidt can lose orthogonality rapidly when the columns are nearly dependent.

2.  Modified Gram–Schmidt retains more orthogonality because each projection is taken from the current residual rather than from the original column, though its loss of orthogonality still scales with $\kappa_2(\bA)u$ [@bjorck1996; @higham2002].

3.  Householder QR is backward stable and normally produces a computed $\bQ$ that is orthogonal to working precision.

Reorthogonalization can restore working-precision orthogonality to Gram–Schmidt when an explicit basis is required.
:::

# Orthogonal Projectors

In @thm-subspace-projection, we saw that if $\bQ_1 \in \fR^{m \times n}$ has orthonormal columns spanning a subspace $S \subseteq \fR^m$, then $\bP = \bQ_1\bQ_1^T$ projects every vector onto its closest point in $S$. Here we record the basis-free matrix characterization of orthogonal projectors.

::: {#def-orthogonal-projector name="Orthogonal Projector"}
Let $S \subseteq \fR^m$ be a subspace. If $S = \{\bzero\}$, the orthogonal projector onto $S$ is $\bP = \bzero$ (with complementary projector $\bP^\perp = \bI_m$). Otherwise, let the columns of $\bQ_1 \in \fR^{m \times n}$ form an orthonormal basis for $S$; the orthogonal projector onto $S$ is the matrix
$$
\bP = \bQ_1 \bQ_1^T.
$$
Every orthogonal projector is symmetric ($\bP^T = \bP$) and idempotent ($\bP^2 = \bP$). The complementary projector $\bP^\perp = \bI_m - \bP$ projects onto the orthogonal complement $S^\perp$.
:::

::: {#thm-closest-point name="Symmetric Idempotents are Orthogonal Projectors"}
A square matrix $\bP \in \fR^{m \times m}$ is the orthogonal projector onto its range $\mathcal{R}(\bP)$ if and only if
$$
\bP^T=\bP,
    \qquad
    \bP^2=\bP.
$$
For such a matrix, every vector $\bx \in \fR^m$ has the orthogonal decomposition
$$
\bx=\bP\bx+(\bI-\bP)\bx,
$$
with $\bP\bx \in \mathcal{R}(\bP)$ and $(\bI-\bP)\bx \in \mathcal{N}(\bP) = \mathcal{R}(\bP)^\perp$. Moreover, $\bP\bx$ is the unique closest point in $\mathcal{R}(\bP)$ to $\bx$ in the Euclidean norm.
:::

::: proofmap
Verify $\bP^T=\bP=\bP^2$ directly; conversely, prove $\mathcal{N}(\bP)=\mathcal{R}(\bP)^\perp$, identify $\bP=\bQ_1\bQ_1^T$, and apply @thm-subspace-projection.
:::

::: proof
1.  ($\Rightarrow$) Trivial if $\bP=\bzero$; otherwise $\bP=\bQ_1\bQ_1^T$ with $\bQ_1^T\bQ_1=\bI$, whence
    $$
    \bP^T=(\bQ_1\bQ_1^T)^T=\bP, \qquad \bP^2=\bQ_1(\bQ_1^T\bQ_1)\bQ_1^T=\bP.
    $$

2.  ($\Leftarrow$) Assume $\bP^T=\bP=\bP^2$. In $\bx=\bP\bx+(\bI-\bP)\bx$, we have $\bP\bx\in\mathcal{R}(\bP)$ and $\bP(\bI-\bP)\bx=(\bP-\bP^2)\bx=\bzero$, so $(\bI-\bP)\bx\in\mathcal{N}(\bP)$. For $\by=\bP\bu\in\mathcal{R}(\bP)$ and $\bz\in\mathcal{N}(\bP)$, $\by^T\bz=\bu^T\bP^T\bz=\bu^T\bP\bz=0$, giving $\mathcal{N}(\bP)\subseteq\mathcal{R}(\bP)^\perp$. Conversely, $\bz\in\mathcal{R}(\bP)^\perp$ implies $\|\bP\bz\|_2^2=(\bP^2\bz)^T\bz=(\bP\bz)^T\bz=0$, so $\bP\bz=\bzero$ and $\mathcal{N}(\bP)=\mathcal{R}(\bP)^\perp$.

    Let $S=\mathcal{R}(\bP)$ (if $S=\{\bzero\}$, $\bP=\bzero$ as required). Choose an orthonormal basis $\bQ_1$ for $S$ (@thm-qr-existence or @thm-gram-schmidt-algorithms). By @thm-subspace-projection, $\bx=\bQ_1\bQ_1^T\bx+(\bI-\bQ_1\bQ_1^T)\bx$ splits $\bx$ into $S\oplus S^\perp=S\oplus\mathcal{N}(\bP)$. Since $\bP$ fixes $S$ ($\bP(\bP\bu)=\bP\bu$) and annihilates $\mathcal{N}(\bP)$, applying $\bP$ gives $\bP\bx=\bQ_1\bQ_1^T\bx$ for all $\bx$, so $\bP=\bQ_1\bQ_1^T$. Unique closest-point optimality of $\bP\bx$ in $S$ then follows from @thm-subspace-projection.
:::

::: {.exercise .derive}
Let $\bQ$ and $\widehat{\bQ}$ have orthonormal columns spanning the same subspace. Prove that $\bQ\bQ^T=\widehat{\bQ}\widehat{\bQ}^T$. Thus projection depends on the subspace, not on the chosen orthonormal basis.
:::

# Further Exercises

::: {#exr-orthogonal-exercises .derive}
Let $\bA \in \fR^{n \times n}$ be nonsingular and let $\bQ \in \fR^{n \times n}$ be orthogonal. Using @thm-orthogonal-invariance, prove that $\|\bQ\bA\|_2 = \|\bA\|_2$, $\|(\bQ\bA)^{-1}\|_2 = \|\bA^{-1}\|_2$, and hence $\kappa_2(\bQ\bA) = \kappa_2(\bA)$. What does this imply about applying orthogonal transformations to a linear system $\bA\bx=\bb$ before solving it?
:::
