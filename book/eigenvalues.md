---
title: 'Eigenvalues, Invariant Subspaces, and Their Sensitivity'
---

Repeated multiplication by a matrix can change both the length and the direction of a vector. Some directions are simpler: the matrix only multiplies them by a scalar. These are the eigenvector directions. A basis made from them would reduce repeated matrix multiplication to repeated scalar multiplication.

Such a basis need not exist. We examine that obstruction, then construct a triangular representation that always exists over the complex numbers. Symmetry gives the stronger conclusion of an orthonormal eigenvector basis. We use this basis to study optimization and sensitivity.

# Invariant Directions and Change of Basis

::: {#def-eigenvalue name="Eigenvalues and Eigenvectors"}
Let $\bA \in \fC^{n \times n}$. A nonzero vector $\bv \in \fC^n$ is an **eigenvector** of $\bA$ associated with **eigenvalue** $\lambda \in \fC$ if
$$
\bA\bv = \lambda\bv.
$$
The set of all eigenvalues of $\bA$ is its **spectrum** $\sigma(\bA)$. Even when $\bA \in \fR^{n \times n}$ has real entries, its eigenvalues and eigenvectors may be complex.
:::

::: {.exercise .check}
For $\bA=\operatorname{diag}(2,-1)$, compute $\bA^k\bx$ for $\bx=(x_1,x_2)^T$ and identify its invariant coordinate lines. Next solve the eigenvalue equation for $\begin{pmatrix}0&-1\\1&0\end{pmatrix}$. Why are complex scalars needed for the rotation even though all matrix entries are real?
:::

::: {#def-invariant-subspace name="Invariant Subspace"}
A subspace $S\subseteq\fC^n$ is **invariant** under $\bA$ if $\bA\bx\in S$ whenever $\bx\in S$. An eigenvector spans a one-dimensional invariant subspace. Higher-dimensional invariant subspaces remain meaningful even when no basis of eigenvectors exists.
:::

::: example
Three two-dimensional examples show what the definition can and cannot promise.

1.  A diagonal matrix scales the coordinate axes, leaving both axes invariant.

2.  The shear $\begin{pmatrix}1&1\\0&1\end{pmatrix}$ has only one independent eigenvector. Repeated application keeps sliding vectors in the same direction, so a repeated eigenvalue need not supply a full eigenbasis.

3.  A planar rotation through an angle that is not an integer multiple of $\pi$ has no real invariant line, but it has complex eigenvectors. The complex eigenvalues encode the rotation as multiplication by a complex phase.
:::

::: {#def-similarity name="Similarity and a Change of Basis"}
Matrices $\bA, \bB \in \fC^{n\times n}$ are **similar** if
$$
\bB=\bS^{-1}\bA\bS
$$
for some nonsingular $\bS \in \fC^{n\times n}$. They represent the same linear map in different bases: the columns of $\bS$ are the new basis vectors written in the old coordinates.
:::

::: {#thm-similarity-eigenvalues name="Similarity Preserves Eigenvalues and the Characteristic Polynomial"}
If $\bB=\bS^{-1}\bA\bS$, then $\bA$ and $\bB$ have the same characteristic polynomial,
$$
\det(\bB - z\bI) = \det(\bA - z\bI),
$$
and therefore the same eigenvalues with the same algebraic multiplicities. More precisely, $\bA\bv=\lambda\bv$ if and only if
$$
\bB(\bS^{-1}\bv)=\lambda(\bS^{-1}\bv).
$$
:::

::: proof
Nonsingularity of $\bS$ ensures $\bv\neq\bzero \iff \bS^{-1}\bv\neq\bzero$, and $\bB(\bS^{-1}\bv) = \bS^{-1}\bA\bv$, so $\bA\bv=\lambda\bv \iff \bB(\bS^{-1}\bv)=\lambda(\bS^{-1}\bv)$. By determinant multiplicativity (@def-determinant-recap),
$$
\det(\bB - z\bI) = \det\bigl(\bS^{-1}(\bA - z\bI)\bS\bigr) = \det(\bS^{-1})\det(\bA - z\bI)\det(\bS) = \det(\bA - z\bI).
$$
:::

::: {.exercise .check}
Let $\bA=\begin{pmatrix}3&0\\0&-1\end{pmatrix}$ and $\bS=\begin{pmatrix}1&2\\1&1\end{pmatrix}$. Compute $\bB=\bS^{-1}\bA\bS$, check directly that $\det(\bB-z\bI)=\det(\bA-z\bI)$, and verify that the columns of $\bS^{-1}$ are eigenvectors of $\bB$.
:::

::: {#thm-diagonalization-basis name="Diagonalization Means an Eigenvector Basis"}
A matrix $\bA\in\fC^{n\times n}$ is similar to a diagonal matrix $\boldsymbol{\Lambda}=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$ if and only if it has a basis of eigenvectors $\bv_1,\dots,\bv_n\in\fC^n$. Forming $\bS=(\bv_1\ \cdots\ \bv_n)$, the relation $\bA\bv_j=\lambda_j\bv_j$ ($j=1,\dots,n$) is equivalent to
$$
\bA\bS=\bS\boldsymbol{\Lambda},
    \qquad
    \bA=\bS\boldsymbol{\Lambda}\bS^{-1}.
$$
:::

::: proof
Column $j$ of $\bA\bS$ is $\bA\bv_j$ and column $j$ of $\bS\boldsymbol{\Lambda}$ is $\lambda_j\bv_j$, so $\bA\bS=\bS\boldsymbol{\Lambda} \iff \bA\bv_j=\lambda_j\bv_j$ for $j=1,\dots,n$. By @cor-square-invertibility, $\bS$ is nonsingular iff its columns form a basis of $\fC^n$ (hence all $\bv_j\neq\bzero$), under which $\bA\bS=\bS\boldsymbol{\Lambda} \iff \bA=\bS\boldsymbol{\Lambda}\bS^{-1}$.
:::

::: {.exercise .check}
Determine whether $\bA=\begin{pmatrix}1&2\\0&3\end{pmatrix}$ and $\bB=\begin{pmatrix}1&2\\0&1\end{pmatrix}$ are diagonalizable by finding their eigenvectors and checking whether they form a basis of $\fC^2$. For the diagonalizable one, write out $\bS$, $\boldsymbol{\Lambda}$, and $\bS^{-1}$ explicitly.
:::

# Multiplicity and Schur Form

::: {#def-multiplicity name="Algebraic and Geometric Multiplicity"}
Let $\bA\in\fC^{n\times n}$ and let $\lambda\in\sigma(\bA)$.

1.  The **algebraic multiplicity** $\mu_a(\lambda)$ is the multiplicity of $\lambda$ as a root of the characteristic polynomial $p_{\bA}(z)=\det(\bA - z\bI)$.

2.  The **geometric multiplicity** $\mu_g(\lambda) = \dim \mathcal{N}(\bA - \lambda\bI)$ is the dimension of the corresponding eigenspace.

When eigenvalues are listed as $\lambda_1,\dots,\lambda_n$, repetitions are included according to algebraic multiplicity. When $\mu_g(\lambda) < \mu_a(\lambda)$ for some eigenvalue, $\bA$ is called **defective** and does not possess a complete basis of eigenvectors.
:::

::: {#prp-charpoly-multiplicity name="Characteristic Polynomial and Multiplicities"}
Let $\bA\in\fC^{n\times n}$.

1.  A scalar $\lambda\in\fC$ belongs to $\sigma(\bA)$ if and only if $\det(\bA-\lambda\bI)=0$.

2.  Every eigenvalue $\lambda\in\sigma(\bA)$ satisfies $1 \leq \mu_g(\lambda) \leq \mu_a(\lambda)$.
:::

::: proof
1.  By @def-eigenvalue, @cor-square-invertibility, and @def-determinant-recap, $\lambda\in\sigma(\bA) \iff \mathcal{N}(\bA-\lambda\bI)\neq\{\bzero\} \iff \det(\bA-\lambda\bI)=0$.

2.  Every $\lambda\in\sigma(\bA)$ has $k=\mu_g(\lambda)=\dim\mathcal{N}(\bA-\lambda\bI)\geq 1$. Extend a basis $\bV_1=(\bv_1\ \cdots\ \bv_k)$ of $\mathcal{N}(\bA-\lambda\bI)$ to a basis $\bS=(\bV_1\ \bV_2)$ of $\fC^n$. Since $\bA\bV_1=\lambda\bV_1$,
    $$
    \bS^{-1}\bA\bS = \begin{pmatrix} \lambda\bI_k & \bB \\ \bzero & \bC \end{pmatrix}.
    $$
    By @thm-similarity-eigenvalues and @def-determinant-recap, $\det(\bA-z\bI)=\det(\bS^{-1}\bA\bS-z\bI)=(\lambda-z)^k\det(\bC-z\bI)$, so $\mu_a(\lambda)\geq k=\mu_g(\lambda)$.
:::

::: {.exercise .check name="A defective shear"}
For $\bA=\begin{pmatrix}1&1\\0&1\end{pmatrix}$, find the algebraic and geometric multiplicities of the eigenvalue. Compute $\bA^k$ and explain how its growth is invisible if one records only the eigenvalue $1$.
:::

::: {#def-hermitian-unitary name="Hermitian Inner Product and Unitary Matrices"}
For complex vectors $\bx,\by\in\fC^n$ and matrices $\bA\in\fC^{m\times n}$, the **conjugate transpose** (or Hermitian adjoint) is $(\bA^*)_{ij} = \overline{a_{ji}}$. The **Hermitian inner product** on $\fC^n$ is
$$
\langle \bx, \by \rangle = \bx^*\by = \sum_{i=1}^n \overline{x_i} y_i,
$$
inducing the Euclidean norm $\|\bx\|_2 = \sqrt{\bx^*\bx} = \bigl(\sum_{i=1}^n |x_i|^2\bigr)^{1/2}$. A square matrix $\bQ\in\fC^{n\times n}$ is **unitary** if $\bQ^*\bQ = \bQ\bQ^* = \bI_n$ (equivalently $\bQ^{-1}=\bQ^*$). The Cauchy–Schwarz inequality, induced Euclidean 2-norm, orthogonal invariance (@thm-orthogonal-invariance), and Gram–Schmidt orthogonalization (@thm-gram-schmidt-algorithms) all extend directly to $\fC^n$ by replacing $^T$ with $^*$.
:::

::: {.exercise .derive}
Prove that eigenvectors associated with distinct eigenvalues are linearly independent. For an induction, apply $\bA-\lambda_k\bI$ to a proposed dependence among $k$ eigenvectors. Conclude that a matrix with $n$ distinct eigenvalues has an eigenvector basis over $\fC$.
:::

Repeated eigenvalues can prevent diagonalization, as the shear shows. We can still begin a basis with one eigenvector. The entries below the first diagonal position then vanish. Repeating the construction on the remaining block produces a triangular matrix, without requiring the remaining basis vectors to be eigenvectors of the original matrix.

::: {#thm-schur name="Schur Triangularization Decomposition"}
Every square matrix $\bA \in \fC^{n \times n}$ is unitarily similar to an upper triangular matrix:
$$
\bA = \bQ\bT\bQ^*,
$$
where $\bQ \in \fC^{n \times n}$ is unitary ($\bQ^*\bQ = \bI$) and $\bT \in \fC^{n \times n}$ is upper triangular. The diagonal entries of $\bT$ are the eigenvalues of $\bA$ (with algebraic multiplicities).
:::

::: proofmap
Induct on $n$: extract an eigenpair via the Fundamental Theorem of Algebra, complete to a unitary basis, and triangularize the trailing block.
:::

::: proof
Induct on $n$ (for $n=1$, take $\bQ=(1)$ and $\bT=\bA$). Assume the result holds for order $n-1$. By the Fundamental Theorem of Algebra [@hornjohnson2012] and @prp-charpoly-multiplicity, $\bA$ has an eigenvalue $\lambda_1\in\fC$ with unit eigenvector $\bv_1\in\fC^n$. Extending $\bv_1$ via complex Gram–Schmidt (@def-hermitian-unitary) gives a unitary matrix $\bU_1=(\bv_1\ \bW)$ with $\bW\in\fC^{n\times(n-1)}$ satisfying $\bW^*\bv_1=\bzero$ and $\bW^*\bW=\bI_{n-1}$. Using $\bA\bv_1=\lambda_1\bv_1$,
$$
\bU_1^*\bA\bU_1
    = \begin{pmatrix} \bv_1^*\bA\bv_1 & \bv_1^*\bA\bW \\ \bW^*\bA\bv_1 & \bW^*\bA\bW \end{pmatrix}
    = \begin{pmatrix} \lambda_1 & \bw^* \\ \bzero & \bA_1 \end{pmatrix},
$$
where $\bw^*=\bv_1^*\bA\bW$ and $\bA_1=\bW^*\bA\bW\in\fC^{(n-1)\times(n-1)}$.

By the induction hypothesis, $\bQ_1^*\bA_1\bQ_1=\bT_1$ is upper triangular for some unitary $\bQ_1\in\fC^{(n-1)\times(n-1)}$. Setting $\bV=\operatorname{diag}(1,\bQ_1)$ and $\bQ=\bU_1\bV$ yields a unitary matrix ($\bQ^*\bQ=\bV^*\bU_1^*\bU_1\bV=\bI_n$) with
$$
\bT = \bQ^*\bA\bQ = \bV^*(\bU_1^*\bA\bU_1)\bV = \begin{pmatrix}\lambda_1&\bw^*\bQ_1\\\bzero&\bT_1\end{pmatrix}
$$
upper triangular, so $\bA=\bQ\bT\bQ^*$. By @thm-similarity-eigenvalues, $\det(\bA-z\bI)=\det(\bT-z\bI)=\prod_{i=1}^n(t_{ii}-z)$, so the diagonal entries of $\bT$ are the eigenvalues of $\bA$ with algebraic multiplicities [@hornjohnson2012].
:::

::: {#def-normal-matrix name="Normal Matrices"}
A square matrix $\bA\in\fC^{n\times n}$ is **normal** if it commutes with its conjugate transpose:
$$
\bA^*\bA = \bA\bA^*.
$$
Real symmetric ($\bA^T=\bA$), Hermitian ($\bA^*=\bA$), skew-symmetric ($\bA^T=-\bA$), orthogonal ($\bQ^T\bQ=\bI$), and unitary ($\bQ^*\bQ=\bI$) matrices are all normal.
:::

::: {.remark name="Normal matrices are unitarily diagonalizable"}
Schur form (@thm-schur) immediately characterizes normal matrices: $\bA=\bQ\bT\bQ^*$ is normal if and only if $\bT$ is normal ($\bT^*\bT=\bT\bT^*$). Comparing the $(1,1)$ diagonal entries of $\bT^*\bT$ and $\bT\bT^*$ yields $|t_{11}|^2 = \sum_{j=1}^n |t_{1j}|^2$, forcing $t_{1j}=0$ for all $j>1$; repeating row by row forces $\bT$ to be diagonal. Conversely, every unitarily diagonalizable matrix $\bA=\bQ\boldsymbol{\Lambda}\bQ^*$ satisfies $\bA^*\bA=\bQ|\boldsymbol{\Lambda}|^2\bQ^*=\bA\bA^*$. Thus a matrix is normal if and only if it possesses an orthonormal basis of eigenvectors over $\fC$ [@hornjohnson2012].
:::

::: {#rem-real-schur name="Real Schur form"}
If $\bA\in\fR^{n\times n}$ has nonreal eigenvalues, its complex Schur form uses complex arithmetic. To stay in real arithmetic, every real matrix admits a **real Schur decomposition** $\bA = \bQ\bT\bQ^T$ with real orthogonal $\bQ\in\fR^{n\times n}$ and real quasi-upper-triangular $\bT\in\fR^{n\times n}$, whose diagonal consists of $1\times 1$ blocks holding the real eigenvalues and $2\times 2$ blocks holding each complex conjugate eigenvalue pair [@golubvanloan2013]. Practical real eigensolvers ([Vector Iterations and the QR Algorithm](eigen-algorithms.md)) target this real Schur form.
:::

::: {#thm-spectral-symmetric name="Spectral Theorem for Real Symmetric Matrices"}
If $\bA \in \fR^{n \times n}$ is real symmetric ($\bA = \bA^T$), then all eigenvalues of $\bA$ are real, and $\bA$ is orthogonally diagonalizable:
$$
\bA = \bQ \boldsymbol{\Lambda} \bQ^T = \sum_{i=1}^n \lambda_i \bq_i \bq_i^T,
$$
where $\bQ = (\bq_1\ \cdots\ \bq_n) \in \fR^{n \times n}$ is real orthogonal ($\bQ^T\bQ = \bI$) and $\boldsymbol{\Lambda} = \operatorname{diag}(\lambda_1, \dots, \lambda_n)$ is real diagonal.
:::

::: proofmap
Show eigenvalues are real via $\bv^*\bA\bv$, then induct on $n$ with a real orthogonal basis where symmetry zeros both off-diagonal blocks.
:::

::: proof
If $\bA\bv=\lambda\bv$ with $\lambda\in\fC$ and $\bv\in\fC^n\setminus\{\bzero\}$, then $\bA=\bA^T=\bA^*$ implies
$$
\lambda\|\bv\|_2^2 = \bv^*\bA\bv = (\bv^*\bA\bv)^* = \bar{\lambda}\|\bv\|_2^2.
$$
Since $\|\bv\|_2^2>0$, $\lambda=\bar{\lambda}\in\fR$.

Induct on $n$ (trivial for $n=1$ with $\bQ=(1)$). For $n>1$, $\bA$ has an eigenpair $(\lambda_1,\bv)$ by the Fundamental Theorem of Algebra (as in @thm-schur) and @prp-charpoly-multiplicity, with $\lambda_1\in\fR$ by the above. Writing $\bv=\bx+i\by$ ($\bx,\by\in\fR^n$) gives $\bA\bx=\lambda_1\bx$ and $\bA\by=\lambda_1\by$; normalizing a nonzero one yields a real unit eigenvector $\bq_1\in\fR^n$. Extend $\bq_1$ to a real orthogonal matrix $\bQ_1=(\bq_1\ \bW)$. Using $\bA\bq_1=\lambda_1\bq_1$, $\bW^T\bq_1=\bzero$, and $\bA=\bA^T$,
$$
\bQ_1^T\bA\bQ_1
    = \begin{pmatrix} \bq_1^T\bA\bq_1 & (\bW^T\bA\bq_1)^T \\ \bW^T\bA\bq_1 & \bW^T\bA\bW \end{pmatrix}
    = \begin{pmatrix} \lambda_1 & \bzero^T \\ \bzero & \bA_1 \end{pmatrix},
$$
where $\bA_1=\bW^T\bA\bW$ is real symmetric. By the induction hypothesis, $\bQ_2^T\bA_1\bQ_2=\operatorname{diag}(\lambda_2,\dots,\lambda_n)$ for some real orthogonal $\bQ_2$. Then $\bQ=\bQ_1\operatorname{diag}(1,\bQ_2)$ is real orthogonal with $\bQ^T\bA\bQ=\boldsymbol{\Lambda}=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$, giving $\bA=\bQ\boldsymbol{\Lambda}\bQ^T=\sum_{i=1}^n\lambda_i\bq_i\bq_i^T$.
:::

::: {#def-rayleigh-quotient name="Rayleigh Quotient"}
Let $\bA\in\fR^{n\times n}$ be symmetric. For any nonzero vector $\bx\in\fR^n\setminus\{\bzero\}$, its **Rayleigh quotient** is the scalar
$$
R(\bx) = R_{\bA}(\bx) = \frac{\bx^T\bA\bx}{\bx^T\bx}.
$$
In an orthonormal eigenbasis $\bA\bq_i=\lambda_i\bq_i$ (@thm-spectral-symmetric), expanding $\bx=\sum_{i=1}^n c_i\bq_i$ gives
$$
R(\bx) = \frac{\sum_{i=1}^n \lambda_i c_i^2}{\sum_{i=1}^n c_i^2},
$$
a weighted average of the eigenvalues of $\bA$. Consequently $\lambda_{\min}(\bA)\leq R(\bx)\leq \lambda_{\max}(\bA)$ for every nonzero $\bx$, with equality at the corresponding eigenvectors.
:::

::: {.exercise .check}
For $\bA=\operatorname{diag}(1,3,7)$, find the extreme Rayleigh quotients on $\operatorname{span}\{\be_1,\be_2\}$ and on $\operatorname{span}\{\be_2,\be_3\}$. Explain why every plane through the origin intersects $\operatorname{span}\{\be_2,\be_3\}$ in a nonzero vector. Use that fact to bound the largest quotient on any plane from below by $3$.
:::

::: {#thm-courant-fischer name="Courant–Fischer Minimax Theorem"}
Let $\bA \in \fR^{n \times n}$ be real symmetric with eigenvalues ordered as $\lambda_1 \leq \lambda_2 \leq \dots \leq \lambda_n$. Then for each $k \in \{1, \dots, n\}$,
$$
\lambda_k = \min_{\dim(S) = k} \max_{\bx \in S,\, \bx \neq \bzero} \frac{\bx^T \bA \bx}{\bx^T \bx}
    =
    \max_{\dim(S) = n - k + 1} \min_{\bx \in S,\, \bx \neq \bzero} \frac{\bx^T \bA \bx}{\bx^T \bx}.
$$
:::

::: proofmap
Expand $R(\bx)$ in an eigenbasis (@thm-spectral-symmetric), intersect any $k$-subspace with $V_{k-1}^\perp$ via @prp-grassmann-dimension, and apply to $-\bA$ for the dual form.
:::

::: proof
Let $\bA\bq_i=\lambda_i\bq_i$ ($i=1,\dots,n$) be an orthonormal eigenbasis (@thm-spectral-symmetric). For $\bx=\sum_{i=1}^n c_i\bq_i\neq\bzero$, @def-rayleigh-quotient gives $R(\bx)=(\sum_{i=1}^n \lambda_i c_i^2)/(\sum_{i=1}^n c_i^2)$; by scale invariance, extrema over $S\setminus\{\bzero\}$ reduce to the compact unit sphere of $S$ and are attained.

On $V_k=\operatorname{span}\{\bq_1,\dots,\bq_k\}$ (dimension $k$), every nonzero $\bx$ has $c_i=0$ for $i>k$, so $R(\bx)\leq\lambda_k$, with equality at $\bq_k$. Now let $\dim(S)=k$ and $V_{k-1}^\perp=\operatorname{span}\{\bq_k,\dots,\bq_n\}$ (dimension $n-k+1$). By @prp-grassmann-dimension,
$$
\dim(S\cap V_{k-1}^\perp) = \dim(S)+\dim(V_{k-1}^\perp)-\dim(S+V_{k-1}^\perp) \geq k+(n-k+1)-n = 1.
$$
Any nonzero $\by=\sum_{i=k}^n d_i\bq_i \in S\cap V_{k-1}^\perp$ satisfies $R(\by)=(\sum_{i=k}^n \lambda_i d_i^2)/(\sum_{i=k}^n d_i^2)\geq\lambda_k$, so $\max_{\bx\in S\setminus\{\bzero\}} R(\bx)\geq\lambda_k$, proving the min–max identity.

Applying this identity to $-\bA$ (eigenvalues $-\lambda_n\leq\cdots\leq -\lambda_1$) at index $n-k+1$ gives
$$
-\lambda_k = \min_{\dim S=n-k+1}\max_{\bx\in S\setminus\{\bzero\}}[-R(\bx)] = -\max_{\dim S=n-k+1}\min_{\bx\in S\setminus\{\bzero\}}R(\bx),
$$
yielding the max–min identity.
:::

::: {#thm-cauchy-interlacing name="Cauchy Interlacing Theorem"}
Let $\bA\in\fR^{n\times n}$ be symmetric, and let $\bB\in\fR^{(n-1)\times(n-1)}$ be a principal submatrix. If
$$
\lambda_1\leq\cdots\leq\lambda_n,
    \qquad
    \mu_1\leq\cdots\leq\mu_{n-1}
$$
are the eigenvalues of $\bA$ and $\bB$, respectively, then
$$
\lambda_k\leq\mu_k\leq\lambda_{k+1},
    \qquad k=1,\dots,n-1.
$$
:::

::: proof
By a permutation similarity $\bP^T\bA\bP$ (preserving symmetry and eigenvalues by @thm-similarity-eigenvalues), assume $\bB$ is the leading $(n-1)\times(n-1)$ principal submatrix of $\bA$. Identifying $\by\in\fR^{n-1}$ with $\bx=(\by,0)^T$ in $H=\{\bx\in\fR^n:x_n=0\}$ gives $R_{\bA}(\bx)=R_{\bB}(\by)$ and preserves subspace dimensions.

Restricting the feasible subspaces in both forms of Courant–Fischer (@thm-courant-fischer) from $\fR^n$ to $H$ yields
$$
\begin{align*}
    \lambda_k = \min_{\substack{S\subset\fR^n\\ \dim S=k}}\max_{\bx\in S\setminus\{\bzero\}}R_{\bA}(\bx)
    \leq \min_{\substack{S\subset H\\ \dim S=k}}\max_{\bx\in S\setminus\{\bzero\}}R_{\bA}(\bx)
    = \mu_k
\end{align*}
$$
and, using subspace dimension $(n-1)-k+1 = n-(k+1)+1 = n-k$,
$$
\begin{align*}
    \mu_k = \max_{\substack{S\subset H\\ \dim S=n-k}}\min_{\bx\in S\setminus\{\bzero\}}R_{\bA}(\bx)
    \leq \max_{\substack{S\subset\fR^n\\ \dim S=n-k}}\min_{\bx\in S\setminus\{\bzero\}}R_{\bA}(\bx)
    = \lambda_{k+1}.
\end{align*}
$$
:::

::: {.exercise .check name="Cauchy interlacing on a concrete matrix"}
For
$$
\bA=\begin{pmatrix}2&1&0\\1&2&1\\0&1&2\end{pmatrix},
$$
compute the eigenvalues of $\bA$ and of the leading $2\times2$ principal submatrix. Verify each inequality in @thm-cauchy-interlacing. Repeat after deleting the middle row and column.
:::

# Sensitivity of Eigenvalues

Every eigenvalue algorithm computes the eigenvalues of a matrix that differs from $\bA$ by rounding errors, and every iterative eigensolver stops with an approximate eigenpair whose residual is small but nonzero. We therefore need to know how far eigenvalues move when the matrix is perturbed. For symmetric matrices the answer follows from @thm-courant-fischer, and eigenvalues move no farther than the norm of the perturbation. For a general diagonalizable matrix the answer also depends on the condition number of the eigenvector basis.

::: {#thm-weyl name="Weyl’s Perturbation Theorem"}
Let $\bA$ and $\bE$ be real symmetric $n\times n$ matrices. Let $\lambda_1\leq\cdots\leq\lambda_n$ be the eigenvalues of $\bA$ and $\mu_1\leq\cdots\leq\mu_n$ the eigenvalues of $\bA+\bE$. Then
$$
|\mu_k-\lambda_k|\leq\|\bE\|_2,\qquad k=1,\dots,n.
$$
:::

::: proof
For any $\bx\neq\bzero$, Cauchy–Schwarz gives $|R_{\bA+\bE}(\bx)-R_{\bA}(\bx)| = |\bx^T\bE\bx|/\|\bx\|_2^2 \leq \|\bE\|_2$, so
$$
R_{\bA}(\bx)-\|\bE\|_2 \leq R_{\bA+\bE}(\bx) \leq R_{\bA}(\bx)+\|\bE\|_2.
$$
Taking $\max_{\bx\in S\setminus\{\bzero\}}$ and then $\min_{\dim S=k}$ preserves both inequalities and yields $\lambda_k-\|\bE\|_2 \leq \mu_k \leq \lambda_k+\|\bE\|_2$ by @thm-courant-fischer [@hornjohnson2012].
:::

::: {#prp-symmetric-residual name="Residual Bounds for Symmetric Matrices"}
Let $\bA\in\fR^{n\times n}$ be real symmetric, let $\bx\in\fR^n$ be a unit vector, let $\theta\in\fR$, and let $\br=\bA\bx-\theta\bx$.

1.  Some eigenvalue $\lambda$ of $\bA$ satisfies $|\lambda-\theta|\leq\|\br\|_2$.

2.  Suppose $\bA$ is not a scalar multiple of $\bI$, let $\theta=\bx^T\bA\bx$ be the Rayleigh quotient, let $\lambda$ be an eigenvalue of $\bA$ nearest to $\theta$, and define the gap $\delta = \min_{\lambda_i\neq\lambda}|\lambda_i-\theta| > 0$. Then
    $$
    |\lambda-\theta|\leq\frac{\|\br\|_2^2}{\delta}.
    $$
:::

::: proof
Expand $\bx=\sum_{i=1}^n c_i\bq_i$ in an orthonormal eigenbasis (@thm-spectral-symmetric), so $\sum_{i=1}^n c_i^2=1$ and $\br=\sum_{i=1}^n(\lambda_i-\theta)c_i\bq_i$. Then
$$
\|\br\|_2^2 = \sum_{i=1}^n(\lambda_i-\theta)^2c_i^2 \geq \min_{1\leq i\leq n}(\lambda_i-\theta)^2,
$$
proving Part 1.

For Part 2, $\{\lambda_i\in\sigma(\bA):\lambda_i\neq\lambda\}$ is nonempty (as $\bA$ is not a scalar multiple of $\bI$), and $\delta=\min_{\lambda_i\neq\lambda}|\lambda_i-\theta|>0$ by nearest-eigenvalue choice of $\lambda$. Assume $\lambda\leq\theta$ (else negate $\bA,\theta$) and set $\beta=\theta+\delta$. No $\lambda_i\neq\lambda$ lies in $(\lambda,\theta]$ (else it would beat $\lambda$) or $(\theta,\beta)$ (by definition of $\delta$), so $(\lambda_i-\lambda)(\lambda_i-\beta)\geq 0$ for every $i$. Writing $a_i=\lambda_i-\theta$ and $d=\theta-\lambda$, we have $(\lambda_i-\lambda)(\lambda_i-\beta)=(a_i+d)(a_i-\delta)=a_i^2+(d-\delta)a_i-d\delta$. Summing against $c_i^2$ and using $\sum_i a_i c_i^2 = \bx^T\bA\bx-\theta = 0$ gives
$$
0 \leq \sum_{i=1}^n(\lambda_i-\lambda)(\lambda_i-\beta)c_i^2 = \|\br\|_2^2 - (\theta-\lambda)\delta.
$$
:::

The first bound states that a small residual locates an eigenvalue of a symmetric matrix to within the residual norm. The second bound shows that the Rayleigh quotient is much more accurate than its residual when the eigenvalue is well separated from the rest of the spectrum. An eigenvector residual of $10^{-4}$ and a gap of order one, for example, give an eigenvalue error of order $10^{-8}$.

::: {#thm-bauer-fike name="Bauer–Fike Theorem"}
Let $\bA=\bX\boldsymbol{\Lambda}\bX^{-1}$ be diagonalizable with eigenvalues $\lambda_1,\dots,\lambda_n$, and let $\bE\in\fC^{n\times n}$ be any $n\times n$ matrix. Every eigenvalue $\mu$ of $\bA+\bE$ satisfies
$$
\min_{1\leq i\leq n}|\lambda_i-\mu|\leq\kappa_2(\bX)\|\bE\|_2,
$$
where $\kappa_2(\bX)=\|\bX\|_2\|\bX^{-1}\|_2$ is computed in the Euclidean norm on $\fC^n$.
:::

::: proof
Trivial if $\mu\in\sigma(\bA)$; assume $\mu\notin\sigma(\bA)$ and let $(\bA+\bE)\by=\mu\by$ with $\by\neq\bzero$. Setting $\bz=\bX^{-1}\by\neq\bzero$ and left-multiplying by $\bX^{-1}$ gives $(\boldsymbol\Lambda-\mu\bI)\bz=-\bX^{-1}\bE\bX\bz$. Since $\boldsymbol\Lambda-\mu\bI$ is diagonal and invertible,
$$
\bz = -(\boldsymbol\Lambda-\mu\bI)^{-1}\bX^{-1}\bE\bX\bz
    \implies 1 \leq \|(\boldsymbol\Lambda-\mu\bI)^{-1}\|_2\,\|\bX^{-1}\|_2\|\bE\|_2\|\bX\|_2 = \frac{\kappa_2(\bX)\|\bE\|_2}{\min_i|\lambda_i-\mu|}
$$
after taking 2-norms and dividing by $\|\bz\|_2>0$ [@hornjohnson2012; @golubvanloan2013].
:::

::: {#cor-nonnormal-residual name="Residual Bound for Diagonalizable Matrices"}
Let $\bA=\bX\boldsymbol{\Lambda}\bX^{-1}$, let $\bx\in\fC^n$ be a unit vector, let $\theta\in\fC$, and let $\br=\bA\bx-\theta\bx$. Then some eigenvalue $\lambda$ of $\bA$ satisfies $|\lambda-\theta|\leq\kappa_2(\bX)\|\br\|_2$.
:::

::: proof
Set $\bE=-\br\bx^*$. Since $\bx^*\bx=1$, $(\bA+\bE)\bx=\bA\bx-\br=\theta\bx$, so $\theta\in\sigma(\bA+\bE)$. By Cauchy–Schwarz (@def-hermitian-unitary), $\|\bE\by\|_2=\|\br\|_2|\bx^*\by|\leq\|\br\|_2$ for unit $\by$ with equality at $\by=\bx$, so $\|\bE\|_2=\|\br\|_2$; apply @thm-bauer-fike.
:::

For a symmetric matrix, @thm-spectral-symmetric provides an orthogonal $\bX$ with $\kappa_2(\bX)=1$, and @cor-nonnormal-residual reduces to the first part of @prp-symmetric-residual. For a nonnormal matrix, $\kappa_2(\bX)$ can be large, and a small residual then locates an eigenvalue only loosely. Near a defective matrix the eigenvalues can move much farther than the perturbation, as the following example shows.

::: {.example name="Eigenvalues of a nearly defective matrix"}
For $\varepsilon > 0$, the matrix
$$
\bA_\varepsilon=\begin{pmatrix}0&1\\ \varepsilon&0\end{pmatrix}
$$
differs from the defective matrix $\bA_0$ by a perturbation of norm $\varepsilon$, yet its eigenvalues are $\pm\sqrt{\varepsilon}$. For $\varepsilon=10^{-10}$, a perturbation of size $10^{-10}$ moves the double eigenvalue zero by $10^{-5}$. At every $\varepsilon>0$, $\bA_\varepsilon$ is diagonalizable so @thm-bauer-fike applies to perturbations of $\bA_\varepsilon$, while its eigenvectors $(1,\pm\sqrt{\varepsilon})^T$ become parallel as $\varepsilon\to 0^+$ and $\kappa_2(\bX)$ blows up like $O(\varepsilon^{-1/2})$.
:::

# Further Exercises

::: {.exercise .derive name="Rayleigh quotient stationary points"}
For a real symmetric matrix $\bA$, consider the Rayleigh quotient $R(\bx) = \frac{\bx^T\bA\bx}{\bx^T\bx}$ on $\fR^n \setminus \{\bzero\}$ (@def-rayleigh-quotient).

1.  Compute the gradient $\nabla R(\bx)$ directly.

2.  Prove that $\nabla R(\bx) = \bzero$ if and only if $\bx$ is an eigenvector of $\bA$.

3.  Restrict the Hessian $\nabla^2R(\bq_i)$ to directions orthogonal to $\bq_i$. Show that its eigenvalues on this tangent space are $\frac{2}{\|\bq_i\|_2^2}(\lambda_j-\lambda_i)$ for $j\neq i$, and explain why the radial direction has zero curvature. Use the Hessian to classify each eigenvector as a local minimum, local maximum, or saddle point, and then invoke scale invariance and compactness of the unit sphere to conclude that the smallest and largest eigenvalues are the global extrema of $R$.
:::

::: {#exr-eigen-comprehensive-exercises .explore name="Similarity is a coordinate change"}
Choose a nonorthogonal basis of $\fR^2$, form its basis matrix $\bS$, and compute $\bS^{-1}\bA\bS$ for a simple diagonal matrix $\bA$. Verify directly that eigenvalues are preserved although lengths and angles generally are not.
:::
