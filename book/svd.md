---
title: 'The Singular Value Decomposition'
---

An eigenvector compares input and output in the same space. A rectangular matrix may have different input and output dimensions, so we instead seek orthonormal input directions whose images are mutually orthogonal. In those coordinates, the map merely scales each direction and may send some directions to zero.

The singular value decomposition makes this construction precise. It will evaluate the matrix norm, expose directions that are poorly determined by a least-squares problem, and identify which components can be discarded in an approximation of smaller rank.

::: example
Consider the nonsymmetric $2\times 2$ matrix
$$
\bA = \frac{1}{\sqrt{2}}\begin{pmatrix} 3 & -1 \\ 3 & 1 \end{pmatrix}.
$$
Applying $\bA$ to the orthonormal input vectors $\bv_1=\be_1$ and $\bv_2=\be_2$ produces $\bA\bv_1 = 3\bu_1$ and $\bA\bv_2 = 1\bu_2$, where $\bu_1 = \frac{1}{\sqrt{2}}(1,1)^T$ and $\bu_2 = \frac{1}{\sqrt{2}}(-1,1)^T$ are orthonormal. Geometrically, $\bA$ maps the unit circle onto an ellipse with semi-axes of lengths $\sigma_1=3$ along $\bu_1$ and $\sigma_2=1$ along $\bu_2$:
$$
\bA = \begin{pmatrix} 1/\sqrt{2} & -1/\sqrt{2} \\ 1/\sqrt{2} & 1/\sqrt{2} \end{pmatrix}
    \begin{pmatrix} 3 & 0 \\ 0 & 1 \end{pmatrix}
    \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}^T.
$$
Even though $\bA$ is not symmetric and has no real orthogonal eigenbasis, separate orthonormal bases in the domain and codomain reduce its action to pure scaling.
:::

# The SVD Theorem and Subspace Characterization

Suppose unit input vectors $\bv_i$ have images $\bA\bv_i=\sigma_i\bu_i$ with orthonormal $\bu_i$ and nonnegative $\sigma_i$. Applying $\bA$ then consists of expanding an input in the $\bv_i$ basis, multiplying its coefficients by $\sigma_i$, and expressing the output in the $\bu_i$ basis. To find such input vectors, observe that
$$
(\bA\bv_i)^T(\bA\bv_j)=\bv_i^T(\bA^T\bA)\bv_j.
$$
An orthonormal eigenbasis of the symmetric matrix $\bA^T\bA$ therefore makes the images orthogonal. This observation supplies the proof.

::: {#thm-svd name="The Singular Value Decomposition Theorem"}
Let $\bA \in \fR^{m \times n}$ with $m \geq n$. There exist orthogonal matrices $\bU \in \fR^{m \times m}$ and $\bV \in \fR^{n \times n}$, and a rectangular diagonal matrix $\bsigma \in \fR^{m \times n}$, such that
$$
\bA = \bU \bsigma \bV^T,
$$
where the diagonal entries of $\bsigma = \operatorname{diag}(\sigma_1, \sigma_2, \dots, \sigma_n)$ are real, non-negative, and sorted in non-increasing order:
$$
\sigma_1\geq\cdots\geq\sigma_n\geq0,\qquad
    \sigma_i>0\ (1\leq i\leq r),\qquad
    \sigma_i=0\ (r<i\leq n).
$$
The number of strictly positive singular values $r = \operatorname{rank}(\bA)$ equals the rank of $\bA$. In dyadic outer-product form,
$$
\bA = \sum_{i=1}^r \sigma_i \bu_i \bv_i^T.
$$
:::

::: proofmap
Diagonalize $\bA^T\bA$ via @thm-spectral-symmetric, define $\bu_i=\bA\bv_i/\sigma_i$ for $i\leq r$, extend to an orthonormal basis of $\fR^m$, and verify $\bU^T\bA\bV=\bsigma$.
:::

::: proof
The Gram matrix $\bA^T\bA\in\fR^{n\times n}$ is symmetric and positive semidefinite ($\bx^T\bA^T\bA\bx=\|\bA\bx\|_2^2\geq 0$). By @thm-spectral-symmetric, $\bA^T\bA$ has an orthonormal eigenbasis $\bv_1,\dots,\bv_n$ with eigenvalues $\lambda_1\geq\cdots\geq\lambda_n\geq 0$ ($\lambda_i=\|\bA\bv_i\|_2^2$). Set $\sigma_i=\sqrt{\lambda_i}$ and let $r$ be the number of strictly positive $\sigma_i$ (so $\sigma_i>0$ for $1\leq i\leq r$ and $\sigma_i=0$ for $r<i\leq n$).

For $1\leq i\leq r$, define $\bu_i=\bA\bv_i/\sigma_i\in\fR^m$. These vectors are orthonormal:
$$
\bu_i^T\bu_j = \frac{1}{\sigma_i\sigma_j}\bv_i^T(\bA^T\bA\bv_j) = \frac{\sigma_j^2}{\sigma_i\sigma_j}\delta_{ij} = \delta_{ij}.
$$
Extend $\{\bu_1,\dots,\bu_r\}$ by Gram–Schmidt (@thm-gram-schmidt-algorithms) to an orthonormal basis $\{\bu_1,\dots,\bu_m\}$ of $\fR^m$, and set $\bU=(\bu_1\ \cdots\ \bu_m)$, $\bV=(\bv_1\ \cdots\ \bv_n)$.

For $j\leq r$, $\bA\bv_j=\sigma_j\bu_j$ gives $(\bU^T\bA\bV)_{ij}=\bu_i^T\bA\bv_j=\sigma_j\delta_{ij}$; for $j>r$, $\|\bA\bv_j\|_2^2=\lambda_j=0$ implies $\bA\bv_j=\bzero$ and $(\bU^T\bA\bV)_{ij}=0$. Hence $\bU^T\bA\bV=\bsigma$, so $\bA=\bU\bsigma\bV^T=\sum_{i=1}^r\sigma_i\bu_i\bv_i^T$. Since $\bA$ maps the basis $\{\bv_1,\dots,\bv_n\}$ onto $\{\sigma_1\bu_1,\dots,\sigma_r\bu_r,\bzero,\dots,\bzero\}$, $\operatorname{rank}(\bA)=r$.
:::

If $m<n$, apply the theorem to $\bA^T$ and transpose the factorization. The left and right factors exchange roles, and the rectangular diagonal factor is transposed. Thus the decomposition exists for every rectangular matrix. When $r=0$, the outer-product sum is empty and $\bA=\bzero$.

::: {.exercise .check}
Construct an SVD of $\begin{pmatrix}3&0\\0&1\\0&0\end{pmatrix}$. Describe the image of the unit circle, then identify the range and the null space of the transpose. Repeat after replacing the entry $1$ by zero. Which input direction has become invisible?
:::

::: {#thm-svd-four-subspaces name="Compact SVD and the Four Fundamental Subspaces"}
Let $\bA \in \fR^{m \times n}$ have rank $r \leq \min(m, n)$ and full SVD $\bA = \bU\bsigma\bV^T$. When $r \geq 1$, the **compact (rank-$r$) SVD** is
$$
\bA = \bU_1 \bsigma_1 \bV_1^T,
$$
where $\bU_1 \in \fR^{m \times r}$ and $\bV_1 \in \fR^{n \times r}$ have orthonormal columns and $\bsigma_1 = \operatorname{diag}(\sigma_1, \dots, \sigma_r) \in \fR^{r \times r}$ has strictly positive entries. (For $m \geq n$, the **thin SVD** instead retains the first $n$ columns of $\bU$ and all $n$ columns of $\bV$; it coincides with the compact SVD when $\bA$ has full column rank $r = n$. For $r = 0$, $\bA = \bzero$ and empty spans below denote $\{\bzero\}$.) The singular vectors furnish orthonormal bases for the four fundamental subspaces (@def-four-fundamental-subspaces):

1.  **Column space (range):** $\mathcal{R}(\bA) = \operatorname{span}\{\bu_1, \dots, \bu_r\} \subset \fR^m$.

2.  **Left null space:** $\mathcal{N}(\bA^T) = \operatorname{span}\{\bu_{r+1}, \dots, \bu_m\} \subset \fR^m$.

3.  **Row space:** $\mathcal{R}(\bA^T) = \operatorname{span}\{\bv_1, \dots, \bv_r\} \subset \fR^n$.

4.  **Null space (kernel):** $\mathcal{N}(\bA) = \operatorname{span}\{\bv_{r+1}, \dots, \bv_n\} \subset \fR^n$.
:::

::: proof
Trivial if $r=0$ ($\bA=\bzero$); assume $r\geq 1$. Expanding any $\bx=\sum_{i=1}^n c_i\bv_i$ ($c_i=\bv_i^T\bx$) yields
$$
\bA\bx = \sum_{i=1}^r \sigma_i c_i \bu_i,
    \qquad
    \|\bA\bx\|_2^2 = \sum_{i=1}^r \sigma_i^2 c_i^2.
$$
Since $\bu_i=\bA(\bv_i/\sigma_i)$ for $1\leq i\leq r$, $\mathcal{R}(\bA)=\operatorname{span}\{\bu_1,\dots,\bu_r\}$. Because $\sigma_i>0$ ($i\leq r$), $\bA\bx=\bzero \iff c_1=\dots=c_r=0$, giving $\mathcal{N}(\bA)=\operatorname{span}\{\bv_{r+1},\dots,\bv_n\}$. Applying the same argument to $\bA^T=\sum_{i=1}^r \sigma_i\bv_i\bu_i^T$ yields $\mathcal{R}(\bA^T)$ and $\mathcal{N}(\bA^T)$.
:::

# Norms and Condition Numbers

The induced Euclidean norm of @def-matrix-two-norm is the largest amplification of a unit vector, and the condition number of @def-condition-number-geometric compares the largest and the smallest amplification. Both were defined as optimization problems over the unit sphere. Because orthogonal matrices preserve Euclidean length, the SVD reduces these problems to a diagonal matrix, where they can be solved by inspection.

::: {#thm-svd-norms name="Norms and Condition Numbers from the SVD"}
Let $\bA\in\fR^{m\times n}$ with $m\geq n$ have singular values $\sigma_1\geq\cdots\geq\sigma_n\geq0$. Then
$$
\|\bA\|_2=\sigma_1,
    \qquad
    \min_{\|\bx\|_2=1}\|\bA\bx\|_2=\sigma_n,
    \qquad
    \|\bA\|_F=\Big(\sum_{i=1}^n\sigma_i^2\Big)^{1/2}.
$$
If $\bA$ has full column rank, we define $\kappa_2(\bA)=\sigma_1/\sigma_n$. The condition number satisfies
$$
\kappa_2(\bA^T\bA)=\kappa_2(\bA)^2.
$$
If $\bA$ is square and nonsingular, then $\|\bA^{-1}\|_2=1/\sigma_n$, so $\kappa_2(\bA)=\|\bA\|_2\|\bA^{-1}\|_2$ agrees with @def-condition-number-geometric.
:::

::: proof
For any unit $\bx\in\fR^n$, $\by=\bV^T\bx$ is a unit vector ($\sum_{i=1}^n y_i^2=1$) by @thm-orthogonal-invariance, and
$$
\sigma_n^2 \leq \|\bA\bx\|_2^2 = \|\bU\bsigma\by\|_2^2 = \sum_{i=1}^n \sigma_i^2 y_i^2 \leq \sigma_1^2,
$$
with equality at $\bx=\bv_1$ (upper) and $\bx=\bv_n$ (lower), giving $\|\bA\|_2=\sigma_1$ and $\min_{\|\bx\|_2=1}\|\bA\bx\|_2=\sigma_n$.

By cyclic invariance of trace,
$$
\|\bA\|_F^2 = \operatorname{tr}(\bA^T\bA) = \operatorname{tr}(\bV\bsigma^T\bsigma\bV^T) = \operatorname{tr}(\bsigma^T\bsigma\bV^T\bV) = \sum_{i=1}^n \sigma_i^2.
$$
Because $\bA^T\bA=\bV(\bsigma^T\bsigma)\bV^T$ is an SVD with singular values $\sigma_1^2\geq\cdots\geq\sigma_n^2$, full column rank ($\sigma_n>0$) gives $\kappa_2(\bA^T\bA)=\sigma_1^2/\sigma_n^2=\kappa_2(\bA)^2$. If $\bA$ is square and nonsingular, letting $\bJ$ be the orthogonal reversal permutation ($\bJ^T=\bJ$, $\bJ^2=\bI_n$) gives the SVD $\bA^{-1}=(\bV\bJ)(\bJ\bsigma^{-1}\bJ)(\bU\bJ)^T$ with singular values $1/\sigma_n\geq\cdots\geq 1/\sigma_1$, so $\|\bA^{-1}\|_2=1/\sigma_n$ and $\|\bA\|_2\|\bA^{-1}\|_2=\sigma_1/\sigma_n$.
:::

::: {#cor-svd-spd name="Symmetric Positive Definite Matrices"}
If $\bA$ is symmetric positive definite, its singular values are its eigenvalues, and $\kappa_2(\bA)=\lambda_{\max}(\bA)/\lambda_{\min}(\bA)$. If $\bA=\bL\bL^T$ is the Cholesky factorization of @thm-cholesky, then $\kappa_2(\bL)=\sqrt{\kappa_2(\bA)}$.
:::

::: proof
By @thm-spectral-symmetric, $\bA=\bQ\boldsymbol\Lambda\bQ^T$ with positive decreasing diagonal $\boldsymbol\Lambda$, which is already an SVD, so $\sigma_i(\bA)=\lambda_i(\bA)$. For $\bA=\bL\bL^T$, $(\bL^T)^T\bL^T=\bA$ implies $\sigma_i(\bL)=\sigma_i(\bL^T)=\sqrt{\lambda_i(\bA)}$, whence
$$
\kappa_2(\bL) = \frac{\sqrt{\lambda_{\max}(\bA)}}{\sqrt{\lambda_{\min}(\bA)}} = \sqrt{\kappa_2(\bA)}.
$$
:::

The identity $\kappa_2(\bA^T\bA)=\kappa_2(\bA)^2$ explains the preference for QR in [Linear Least Squares](least-squares.md). When the normal equations are formed and solved by a backward stable method, the forward error can be as large as a modest multiple of $\kappa_2(\bA)^2u$, where $u$ is the unit roundoff. Householder QR works with $\bA$ directly, and when the least-squares residual is small its forward error is a modest multiple of $\kappa_2(\bA)u$ [@higham2002]. For $\kappa_2(\bA)=10^6$ in double precision, these two estimates are of order $10^{-4}$ and $10^{-10}$.

# Low-Rank Matrix Approximation

::: {#thm-eckart-young name="Eckart–Young–Mirsky Low-Rank Approximation Theorem"}
Let $\bA \in \fR^{m \times n}$ have rank $r$ and singular value decomposition $\bA = \sum_{i=1}^r \sigma_i \bu_i \bv_i^T$. For any integer $0 \leq k < r$, let the rank-$k$ truncated SVD be
$$
\bA_k = \sum_{i=1}^k \sigma_i \bu_i \bv_i^T \qquad (\text{with }\bA_0 = \bzero).
$$
Then $\bA_k$ is a best rank-$k$ approximation to $\bA$ in both the spectral norm and the Frobenius norm:
$$
\begin{align*}
    \min_{\operatorname{rank}(\bB) \leq k} \|\bA - \bB\|_2 &= \|\bA - \bA_k\|_2 = \sigma_{k+1}, \\
    \min_{\operatorname{rank}(\bB) \leq k} \|\bA - \bB\|_F &= \|\bA - \bA_k\|_F = \sqrt{\sum_{j=k+1}^r \sigma_j^2}.
\end{align*}
$$
:::

::: proofmap
Bound $\|\bA-\bB\|_2$ by intersecting $\mathcal{N}(\bB)$ with $\operatorname{span}\{\bv_1,\dots,\bv_{k+1}\}$ (@prp-grassmann-dimension), and $\|\bA-\bB\|_F$ by projecting onto an $(n-k)$-subspace of $\mathcal{N}(\bB)$.
:::

::: proof
Set $\sigma_i=0$ for $r<i\leq n$ (covering both $m\geq n$ and $m<n$). Since $\bA-\bA_k=\sum_{i=k+1}^r\sigma_i\bu_i\bv_i^T$, orthogonal invariance (@thm-orthogonal-invariance, @thm-svd-norms) gives $\|\bA-\bA_k\|_2=\sigma_{k+1}$ and $\|\bA-\bA_k\|_F=(\sum_{j=k+1}^r\sigma_j^2)^{1/2}$.

Let $\operatorname{rank}(\bB)\leq k$, so $\dim\mathcal{N}(\bB)\geq n-k$ (@thm-rank-nullity). For $W_{k+1}=\operatorname{span}\{\bv_1,\dots,\bv_{k+1}\}$, @prp-grassmann-dimension yields
$$
\dim(\mathcal{N}(\bB)\cap W_{k+1}) = \dim\mathcal{N}(\bB)+\dim W_{k+1}-\dim(\mathcal{N}(\bB)+W_{k+1}) \geq (n-k)+(k+1)-n = 1.
$$
Picking a unit vector $\bw=\sum_{j=1}^{k+1}c_j\bv_j\in\mathcal{N}(\bB)\cap W_{k+1}$ ($\bB\bw=\bzero$, $\sum c_j^2=1$) gives
$$
\|\bA-\bB\|_2^2 \geq \|(\bA-\bB)\bw\|_2^2 = \|\bA\bw\|_2^2 = \sum_{j=1}^{k+1}c_j^2\sigma_j^2 \geq \sigma_{k+1}^2.
$$

For the Frobenius norm, choose an $(n-k)$-dimensional subspace $S\subseteq\mathcal{N}(\bB)$ with orthonormal basis $\bQ_S\in\fR^{n\times(n-k)}$ and orthogonal projector $\bP=\bQ_S\bQ_S^T$. Row-wise Pythagoras on $\bM=\bM\bP+\bM(\bI-\bP)$ for $\bM=\bA-\bB$ (using $\bB\bP=\bzero$) and $\bA^T\bA=\sum_{i=1}^n\sigma_i^2\bv_i\bv_i^T$ yield
$$
\|\bA-\bB\|_F^2 \geq \|(\bA-\bB)\bP\|_F^2 = \|\bA\bP\|_F^2 = \operatorname{tr}(\bP^T\bA^T\bA\bP) = \sum_{i=1}^n\sigma_i^2\|\bP\bv_i\|_2^2.
$$
Set $d_i=\|\bP\bv_i\|_2^2=\bv_i^T\bP\bv_i\in[0,1]$. Then $\sum_{i=1}^n d_i=\operatorname{tr}(\bV^T\bP\bV)=\operatorname{tr}(\bQ_S^T\bQ_S)=n-k$, so $\sum_{i=1}^k d_i=\sum_{i=k+1}^n(1-d_i)=t\geq 0$. With $s_i=\sigma_i^2$ non-increasing,
$$
\sum_{i=1}^n s_i d_i - \sum_{i=k+1}^n s_i = \sum_{i=1}^k s_i d_i - \sum_{i=k+1}^n s_i(1-d_i) \geq s_{k+1}t - s_{k+1}t = 0,
$$
giving $\|\bA-\bB\|_F^2\geq\sum_{i=k+1}^r\sigma_i^2=\|\bA-\bA_k\|_F^2$ [@golubvanloan2013].
:::

::: {.exercise .check name="Low-rank error accounting"}
For a diagonal matrix $\bA=\operatorname{diag}(9,4,1)$, compute the best rank-one and rank-two approximations. Verify both the spectral- and Frobenius-norm errors predicted by @thm-eckart-young.
:::

::: {.remark name="Numerical rank and noise filtering"}
In measured or discretized data, singular values rarely vanish exactly. Given a tolerance $\tau>0$, define the numerical rank by
$$
r_\tau = \#\{i:\sigma_i>\tau\}.
$$
A common floating-point default is $\tau=\varepsilon_{\text{mach}}\max(m,n)\sigma_1$, but a scientifically meaningful threshold should reflect the noise and discretization scales. Truncation removes components below the chosen threshold. Calling those components noise requires a model of the data.
:::

# Least Squares and Regularization

The least-squares theory of [Linear Least Squares](least-squares.md) characterized every minimizer and the minimum-norm minimizer, but it computed a solution only when $\bA$ has full column rank. The SVD computes all minimizers in every case. It also shows which components of the solution are sensitive to errors in $\bb$, and how truncation and Tikhonov regularization modify those components.

::: {#def-pseudoinverse name="Moore–Penrose Pseudoinverse"}
Let $\bA \in \fR^{m \times n}$ have rank $r$ and compact SVD $\bA = \bU_1 \bsigma_1 \bV_1^T$. The **Moore–Penrose pseudoinverse** of $\bA$ is
$$
\bA^\dagger = \bV_1 \bsigma_1^{-1} \bU_1^T = \sum_{i=1}^r \frac{1}{\sigma_i} \bv_i \bu_i^T \in \fR^{n \times m}
$$
(with $\bA^\dagger = \bzero$ when $r = 0$).
:::

::: {.exercise .derive name="Verification of the four Moore–Penrose conditions"}
Using the compact SVD $\bA = \bU_1 \bsigma_1 \bV_1^T$ and $\bA^\dagger = \bV_1 \bsigma_1^{-1} \bU_1^T$, prove algebraically:

1.  $\bA\bA^\dagger\bA = \bA$.

2.  $\bA^\dagger\bA\bA^\dagger = \bA^\dagger$.

3.  $(\bA\bA^\dagger)^T = \bA\bA^\dagger$ (orthogonal projector onto $\mathcal{R}(\bA)$).

4.  $(\bA^\dagger\bA)^T = \bA^\dagger\bA$ (orthogonal projector onto $\mathcal{R}(\bA^T)$).
:::

::: {#thm-svd-least-squares name="Least Squares by the SVD"}
Let $\bA=\bU\bsigma\bV^T$ have rank $r$. A vector $\bx$ minimizes $\|\bA\bx-\bb\|_2$ if and only if
$$
\bv_i^T\bx=\frac{\bu_i^T\bb}{\sigma_i},\qquad i=1,\dots,r.
$$
The minimum residual norm is $\big(\sum_{i=r+1}^m(\bu_i^T\bb)^2\big)^{1/2}$, and the unique minimizer of smallest Euclidean norm is
$$
\bA^\dagger\bb=\sum_{i=1}^r\frac{\bu_i^T\bb}{\sigma_i}\,\bv_i.
$$
:::

::: proof
In orthogonal coordinates $\by=\bV^T\bx$ and $\bc=\bU^T\bb$, @thm-orthogonal-invariance gives
$$
\|\bA\bx-\bb\|_2^2 = \|\bU^T(\bU\bsigma\bV^T\bx-\bb)\|_2^2 = \|\bsigma\by-\bc\|_2^2 = \sum_{i=1}^r(\sigma_i y_i - c_i)^2 + \sum_{i=r+1}^m c_i^2
$$
(with empty sums $0$ when $r=0$). The minimum occurs iff $y_i=c_i/\sigma_i$ ($1\leq i\leq r$), attaining residual norm $(\sum_{i=r+1}^m c_i^2)^{1/2}$ with $y_{r+1},\dots,y_n$ free. Among minimizers, $\|\bx\|_2^2=\|\by\|_2^2=\sum_{i=1}^r(c_i/\sigma_i)^2+\sum_{i=r+1}^n y_i^2$ is minimized uniquely at $y_{r+1}=\dots=y_n=0$, giving $\bx_{\min}=\sum_{i=1}^r(\bu_i^T\bb/\sigma_i)\bv_i=\bA^\dagger\bb$.
:::

The coefficient $\bu_i^T\bb/\sigma_i$ shows how errors in the data enter the solution. If $\bb$ is replaced by $\bb+\be$, the component of the minimum-norm solution along $\bv_i$ changes by $\bu_i^T\be/\sigma_i$. Directions with small singular values amplify the noise by $1/\sigma_i$, which is the mechanism behind the ill-conditioning measured by $\kappa_2(\bA)$. Regularization reduces this amplification by modifying the coefficients for small $\sigma_i$.

::: {#thm-filter-factors name="Filter Factors for Truncation and Tikhonov Regularization"}
Let $\bA$ have rank $r$ and SVD $\bA=\sum_{i=1}^r\sigma_i\bu_i\bv_i^T$. For any $0\leq k\leq r$, the minimum-norm least-squares solution for the truncated matrix $\bA_k$ of @thm-eckart-young is
$$
\bx_k=\bA_k^\dagger\bb=\sum_{i=1}^k\frac{\bu_i^T\bb}{\sigma_i}\,\bv_i.
$$
For $\lambda>0$, the Tikhonov solution of @def-ridge-regression is
$$
\bx_\lambda=\sum_{i=1}^r\frac{\sigma_i^2}{\sigma_i^2+\lambda}\,\frac{\bu_i^T\bb}{\sigma_i}\,\bv_i.
$$
:::

::: proof
Retaining only the first $k$ positive singular triplets in @thm-svd-least-squares gives $\bx_k$. For Tikhonov regularization, setting $\by=\bV^T\bx$ and $\bc=\bU^T\bb$ and left-multiplying $(\bA^T\bA+\lambda\bI_n)\bx=\bA^T\bb$ by $\bV^T$ yields the diagonal system $(\bsigma^T\bsigma+\lambda\bI_n)\by=\bsigma^T\bc$. Thus $y_i=\frac{\sigma_i c_i}{\sigma_i^2+\lambda}=\frac{\sigma_i^2}{\sigma_i^2+\lambda}\frac{c_i}{\sigma_i}$ for $1\leq i\leq r$, and $\lambda y_i=0\implies y_i=0$ for $i>r$ ($\lambda>0$); multiplying by $\bV$ gives $\bx_\lambda$.
:::

Both regularized solutions multiply the unregularized coefficient $\bu_i^T\bb/\sigma_i$ by a filter factor. Truncation uses the factor one for $i\leq k$ and zero for $i>k$, so it removes the weak directions entirely. Tikhonov regularization uses $\sigma_i^2/(\sigma_i^2+\lambda)$, which is close to one when $\sigma_i^2\gg\lambda$ and close to $\sigma_i^2/\lambda$ when $\sigma_i^2\ll\lambda$. The amplification $1/\sigma_i$ is therefore replaced by at most $1/(2\sqrt{\lambda})$, and the transition between kept and damped directions occurs near $\sigma_i=\sqrt{\lambda}$. The choice between the two methods, and the choice of $k$ or $\lambda$, depends on the noise level in $\bb$ and on the assumption about the solution discussed after @def-ridge-regression.

::: {.remark name="Computing the SVD"}
The proof of @thm-svd constructs the SVD from the eigendecomposition of $\bA^T\bA$, but practical codes do not compute it that way. A backward stable eigensolver applied to $\bA^T\bA$ computes its eigenvalues with absolute errors of order $u\sigma_1^2$, so singular values below about $\sqrt{u}\,\sigma_1$ lose all relative accuracy. Golub and Kahan instead reduce $\bA$ to an upper bidiagonal matrix $\bB=\bU_0^T\bA\bV_0$ by applying Householder reflections alternately from the left and from the right [@golubkahan1965]. A shifted QR iteration applied implicitly to $\bB$ then computes the singular values, and standard dense libraries follow this two-phase approach. For a large sparse matrix, the bidiagonal matrix can instead be built one column at a time by a recurrence that uses only products with $\bA$ and $\bA^T$. The recurrence is closely related to the Lanczos iteration of [The Lanczos Algorithm](lanczos.md) applied to $\bA^T\bA$.
:::

# Further Exercises

::: {.exercise .check name="Hand computation of full and compact SVD"}
For $\bA = \begin{pmatrix} 3 & 3 \\ 4 & 4 \end{pmatrix}$:

1.  Compute $\bA^T\bA$ and find its eigenvalues $\lambda_1, \lambda_2$ and orthonormal eigenvectors $\bv_1, \bv_2$.

2.  Compute $\sigma_1, \sigma_2$ and the left singular vector $\bu_1 = \frac{1}{\sigma_1}\bA\bv_1$.

3.  Complete $\{\bu_1\}$ to an orthonormal basis of $\fR^2$ to find $\bu_2$.

4.  Write down the full and compact SVD $\bA = \bU\bsigma\bV^T$ and verify that $\bU\bsigma\bV^T = \bA$.
:::

::: {.exercise .compute name="Truncation versus Tikhonov regularization"}
Let $\bA=\operatorname{diag}(1,10^{-2},10^{-4})$, let $\bx_*=(1,1,1)^T$, and let $\bb=\bA\bx_*+10^{-3}(1,-1,1)^T$.

1.  Compute the least-squares solution $\bA^{-1}\bb$ and its error $\|\bA^{-1}\bb-\bx_*\|_2$. Identify the component responsible for the error using the coefficients $\bu_i^T\bb/\sigma_i$.

2.  Compute the truncated solutions $\bx_1,\bx_2,\bx_3$ of @thm-filter-factors and their errors.

3.  Compute the Tikhonov solutions for $\lambda=10^{-2},10^{-4},10^{-6}$. For each $\lambda$, list the three filter factors and explain which components are kept and which are damped.
:::

::: {#exr-svd-exercises .compute name="SVD image compression and energy decay"}
In Julia, read an ASCII PGM grayscale image (handling its header and comments) as a matrix $\bA \in \fR^{m \times n}$.

1.  Compute an SVD with `F = svd(A)` from the standard library `LinearAlgebra`. Inspect the dimensions of `F.U`, `F.S`, and `F.Vt`, which stores the right singular vectors as rows.

2.  Plot the singular value spectrum $\sigma_i$ on a semilog scale and the cumulative energy ratio $E(k) = \frac{\sum_{i=1}^k \sigma_i^2}{\sum_{i=1}^r \sigma_i^2}$ as a function of $k$.

3.  Reconstruct the image at ranks $k \in \{5, 20, 50\}$. Compare memory storage against the original image.
:::
