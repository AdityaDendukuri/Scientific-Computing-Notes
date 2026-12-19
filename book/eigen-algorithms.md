---
title: 'Vector Iterations and the QR Algorithm'
---

To compute an eigenpair approximately, we seek a unit vector $\bv$ and scalar $\theta$ for which $\bA\bv-\theta\bv$ is small. The residual bounds of @prp-symmetric-residual explain what such a calculation establishes for symmetric matrices.

We first multiply a vector repeatedly by the matrix, then replace multiplication by the solution of a shifted linear system to select other eigenvalues. These methods approximate one eigenpair at a time. The QR algorithm instead changes the whole matrix by orthogonal similarity transformations to expose all its eigenvalues.

# Power Iteration and Shifted Inverse Iteration

::: {#def-power-iteration name="Power Iteration"}
Let $\bA\in\fR^{n\times n}$ and let $\bv^{(0)}\in\fR^n$ be a unit vector. For $k=0,1,2,\dots$, **power iteration** constructs
$$
\bw^{(k+1)} = \bA \bv^{(k)}, \qquad \bv^{(k+1)} = \frac{\bw^{(k+1)}}{\|\bw^{(k+1)}\|_2}, \qquad \lambda^{(k+1)} = (\bv^{(k+1)})^T \bA \bv^{(k+1)}.
$$
(With $\lambda^{(0)}=(\bv^{(0)})^T\bA\bv^{(0)}$, the iterate $\bv^{(k)}$ requires $k$ matrix–vector products with $\bA$.)
:::

::: {#thm-power-iteration-convergence name="Convergence of Power Iteration"}
Let $\bA\in\fR^{n\times n}$ be real symmetric with eigenvalues ordered by magnitude as $|\lambda_1|>|\lambda_2|\geq\cdots\geq|\lambda_n|$ and corresponding orthonormal eigenvectors $\bq_1,\dots,\bq_n$. If $\bq_1^T\bv^{(0)}\neq 0$, then the iterates of @def-power-iteration converge linearly in direction and at twice the rate in the Rayleigh quotient:
$$
\min_{s\in\{\pm 1\}} \|\bv^{(k)} - s\bq_1\|_2 = O\!\left(\left|\frac{\lambda_2}{\lambda_1}\right|^k\right),
    \qquad
    |\lambda^{(k)} - \lambda_1| = O\!\left(\left|\frac{\lambda_2}{\lambda_1}\right|^{2k}\right).
$$
:::

::: proof
Expand $\bv^{(0)} = \sum_{i=1}^n c_i \bq_i$ with $c_1 = \bq_1^T\bv^{(0)} \neq 0$ (@thm-spectral-symmetric). By induction, $\bv^{(k)}$ is the normalization of
$$
\bA^k\bv^{(0)}
    = \lambda_1^k c_1 \Biggl(\bq_1 + \sum_{i=2}^n \frac{c_i}{c_1}\left(\frac{\lambda_i}{\lambda_1}\right)^k \bq_i\Biggr)
    = \lambda_1^k c_1 (\bq_1 + \be_k).
$$
With $r = |\lambda_2/\lambda_1| < 1$ and $C = \sqrt{1-c_1^2}/|c_1|$, orthonormality gives $\be_k\perp\bq_1$ and $\|\be_k\|_2^2 \leq C^2 r^{2k}$. Choosing $s_k = \operatorname{sign}(\lambda_1^k c_1)$ yields $\bv^{(k)} = s_k(\bq_1+\be_k)/\sqrt{1+\|\be_k\|_2^2}$, whence
$$
\|\bv^{(k)} - s_k\bq_1\|_2^2
    = 2 - \frac{2}{\sqrt{1+\|\be_k\|_2^2}}
    \leq \|\be_k\|_2^2
    \leq C^2 r^{2k}
$$
(since $1 - (1+t)^{-1/2} \leq t/2$ for $t\geq 0$). For the Rayleigh quotient, $\bq_1\perp\be_k$ and $\bA\bq_1=\lambda_1\bq_1$ give
$$
|\lambda^{(k)} - \lambda_1|
    = \left|\frac{\be_k^T(\bA-\lambda_1\bI)\be_k}{1+\|\be_k\|_2^2}\right|
    \leq \|\bA-\lambda_1\bI\|_2\,\|\be_k\|_2^2
    \leq \|\bA-\lambda_1\bI\|_2 C^2 r^{2k}.
$$
:::

::: {.remark name="Nonnormal matrices in power iteration"}
For a general nonnormal matrix (@def-normal-matrix), an eigenvector basis may be poorly conditioned or fail to exist, so the orthogonal expansion in @thm-power-iteration-convergence no longer applies directly. Even when a unique dominant eigenvalue exists, the Rayleigh quotient loses the factor-of-two rate improvement over the eigenvector convergence rate.
:::

::: {.exercise .check}
For $\bA=\operatorname{diag}(4,2,1)$, write the normalized power iterate explicitly when $\bv^{(0)}=(1,1,1)^T/\sqrt3$. Bound the angle to $\be_1$ and verify the $|\lambda_2/\lambda_1|^{2k}$ Rayleigh quotient rate. What changes if the starting vector is $(0,1,1)^T/\sqrt2$? What fails if the first diagonal entry is replaced by $-2$?
:::

::: {#def-inverse-iteration name="Shifted Inverse Iteration"}
For a real symmetric matrix $\bA\in\fR^{n\times n}$ and a shift $\sigma\in\fR\setminus\sigma(\bA)$, **shifted inverse iteration** applies power iteration implicitly to $(\bA-\sigma\bI)^{-1}$: starting from a unit vector $\bv^{(0)}$, for $k=0,1,2,\dots$,
$$
(\bA - \sigma \bI) \bw^{(k+1)} = \bv^{(k)}, \qquad \bv^{(k+1)} = \frac{\bw^{(k+1)}}{\|\bw^{(k+1)}\|_2}, \qquad \lambda^{(k+1)} = (\bv^{(k+1)})^T\bA\bv^{(k+1)}.
$$
The eigenvalues of $(\bA - \sigma \bI)^{-1}$ are $(\lambda_i - \sigma)^{-1}$. If a unique eigenvalue $\lambda_*$ is closest to $\sigma$ and $\bv^{(0)}$ has a nonzero component in its eigenspace, that eigenspace dominates the iteration. The matrix inverse is never formed; each step solves a shifted linear system instead.
:::

::: {#def-rqi name="Rayleigh Quotient Iteration (RQI)"}
For a real symmetric matrix $\bA\in\fR^{n\times n}$, updating the shift dynamically to the current Rayleigh quotient $\sigma_k = (\bv^{(k)})^T \bA \bv^{(k)}$ defines **Rayleigh Quotient Iteration**: starting from a unit vector $\bv^{(0)}$, for $k=0,1,2,\dots$,
$$
(\bA - \sigma_k \bI) \bw^{(k+1)} = \bv^{(k)}, \qquad \bv^{(k+1)} = \frac{\bw^{(k+1)}}{\|\bw^{(k+1)}\|_2}, \qquad \sigma_{k+1} = (\bv^{(k+1)})^T \bA \bv^{(k+1)}.
$$
:::

The vectors used in the shift formula must have unit norm. Before solving the next shifted system, test the eigenpair residual. At an exact eigenpair, the shift makes the matrix singular and the calculation should stop. A singular shift can also occur away from an eigenvector, so the formula alone is not a globally defined iteration. The local theorem below concerns steps with $\sigma_k \neq \lambda_*$, with exact convergence treated as termination.

::: {#thm-rqi-cubic name="Local Cubic Convergence of Rayleigh Quotient Iteration"}
Let $\bA\in\fR^{n\times n}$ be real symmetric, and let $\lambda_*$ be a simple eigenvalue with unit eigenvector $\bq_*$. If a unit RQI iterate $\bv^{(k)}$ is sufficiently close to $\bq_*$ and satisfies $\sigma_k \neq \lambda_*$, then $\bA-\sigma_k\bI$ is nonsingular and
$$
\sin\angle(\bv^{(k+1)},\bq_*)
    \leq C\sin^3\angle(\bv^{(k)},\bq_*).
$$
(If $\sigma_k = \lambda_*$ for $\bv^{(k)}$ close to $\bq_*$, then $\sigma_k$ is already exact and $\bq_*$ spans $\mathcal{N}(\bA-\sigma_k\bI)$.) If $\lambda_*$ is an extremal eigenvalue, the Rayleigh shifts also satisfy
$$
|\sigma_{k+1}-\lambda_*|
    \leq C'|\sigma_k-\lambda_*|^3
$$
for iterates sufficiently close to $\bq_*$.
:::

::: proofmap
Split $\bv$ along $\bq_*$ and $\bq_*^\perp$, bound $|\sigma-\lambda_*|=O(\sin^2\theta)$, expand $(\bA-\sigma\bI)^{-1}\bv$ for cubic angle decay, and invert for extremal shifts.
:::

::: proof
Write $\bv=\bv^{(k)}$, $\sigma=\sigma_k$, $\bv^+=\bv^{(k+1)}$, $\sigma^+=\sigma_{k+1}$, and split $\bv=\cos\theta\,\bq_*+\sin\theta\,\bz$ with $\bz\perp\bq_*$, $\|\bz\|_2=1$, and $\theta=\angle(\bv,\bq_*)\in[0,\pi/2]$ (flipping $\bq_*$ if needed). Since $\bq_*^T\bA\bz=\lambda_*\bq_*^T\bz=0$ and $\cos^2\theta=1-\sin^2\theta$,
$$
\sigma - \lambda_* = \bv^T\bA\bv - \lambda_* = \sin^2\theta\,(\bz^T\bA\bz - \lambda_*),
$$
giving $|\sigma-\lambda_*|\leq C_0\sin^2\theta$ with $C_0=\|\bA-\lambda_*\bI\|_2$.

Set $\gamma=\min_{\lambda_j\neq\lambda_*}|\lambda_j-\lambda_*|>0$, and take $\theta\leq\pi/4$ small enough that $C_0\sin^2\theta\leq\gamma/2$; then $|\lambda_j-\sigma|\geq\gamma/2$ for all $\lambda_j\neq\lambda_*$, and $\sigma\neq\lambda_*$ ensures $\bA-\sigma\bI$ is nonsingular. Expanding $\bz=\sum_{j\neq *}a_j\bq_j$ ($\sum a_j^2=1$) in an orthonormal eigenbasis, $\bw=(\bA-\sigma\bI)^{-1}\bv$ has $\bq_*$-component $\cos\theta/(\lambda_*-\sigma)$ and orthogonal squared norm $\sin^2\theta\sum_{j\neq *}a_j^2/|\lambda_j-\sigma|^2 \leq 4\sin^2\theta/\gamma^2$. Since $\cos\theta\geq 1/\sqrt{2}$,
$$
\sin\angle(\bv^+,\bq_*)
    \leq \tan\angle(\bv^+,\bq_*)
    \leq \frac{2|\lambda_*-\sigma|}{\gamma\cos\theta}\sin\theta
    \leq \frac{2\sqrt{2}\,C_0}{\gamma}\sin^3\theta
    = C\sin^3\theta.
$$

When $\lambda_*$ is extremal, all $\lambda_j-\lambda_*$ ($j\neq *$) share one sign with magnitude at least $\gamma$, so $|\bz^T\bA\bz-\lambda_*|\geq\gamma$ and hence $\gamma\sin^2\theta\leq|\sigma-\lambda_*|$ (which also forces $\sigma\neq\lambda_*$ for $\theta>0$). Thus
$$
|\sigma^+-\lambda_*|
    \leq C_0\sin^2\angle(\bv^+,\bq_*)
    \leq C_0 C^2\sin^6\theta
    \leq \frac{C_0 C^2}{\gamma^3}|\sigma-\lambda_*|^3.
$$
:::

# The Practical QR Algorithm

::: {#def-qr-iteration name="Basic QR Iteration"}
Given $\bA_0 = \bA \in \fR^{n\times n}$, the **unshifted QR iteration** generates orthogonally similar matrices via
$$
\bA_k = \bQ_k \bR_k, \qquad \bA_{k+1} = \bR_k \bQ_k = \bQ_k^T \bA_k \bQ_k \qquad (k = 0, 1, 2, \dots).
$$
All iterates share the same eigenvalues. Under suitable separation conditions the subdiagonal entries tend to zero and the iterates converge toward a real Schur form (@rem-real-schur). Shifts and deflation are essential for a reliable practical method.
:::

Unshifted QR iteration is closely tied to power iteration. Setting $\widehat{\bQ}_k = \bQ_0\cdots\bQ_{k-1}$ and $\widehat{\bR}_k = \bR_{k-1}\cdots\bR_0$, induction on $k$ yields $\bA^k = \widehat{\bQ}_k \widehat{\bR}_k$ (since $\bA^{k+1} = \bA\widehat{\bQ}_k\widehat{\bR}_k = \widehat{\bQ}_k\bA_k\widehat{\bR}_k = \widehat{\bQ}_k\bQ_k\bR_k\widehat{\bR}_k$). Thus the leading $j$ columns of $\widehat{\bQ}_k$ form an orthonormal basis for $\bA^k \operatorname{span}\{\be_1,\dots,\be_j\}$, showing that basic QR iteration simultaneously performs power (subspace) iteration on nested subspaces of every dimension [@golubvanloan2013; @trefethenbau1997].

Executing a dense QR factorization at every step of @def-qr-iteration would cost $O(n^3)$ flops per iteration, leading to $O(n^4)$ total work. The practical algorithm eliminates this bottleneck in two ways: a one-time orthogonal reduction to upper Hessenberg form, followed by structure-preserving $O(n^2)$ steps built from plane rotations.

::: {#prp-hessenberg-reduction name="Householder Hessenberg Reduction"}
Every matrix $\bA\in\fR^{n\times n}$ is orthogonally similar to an upper Hessenberg matrix $\bH = \bU_0^T\bA\bU_0$ ($H_{ij} = 0$ for $i > j + 1$). The orthogonal factor $\bU_0$ can be constructed as a product of $n-2$ Householder reflectors at a cost of $\frac{10}{3}n^3 + O(n^2)$ flops. When $\bA$ is symmetric, $\bH$ is symmetric tridiagonal and the reduction costs $\frac{4}{3}n^3 + O(n^2)$ flops [@golubvanloan2013].
:::

::: proof
Set $\bA^{(0)}=\bA$. For $k=1,\dots,n-2$, let $\bx_k\in\fR^{n-k}$ be entries $k+1,\dots,n$ of column $k$ of $\bA^{(k-1)}$, and take $\widetilde{\bH}_k=\bI_{n-k}$ if $\bx_k=\bzero$ or else the reflector of @thm-householder-vector mapping $\bx_k$ to a multiple of $\be_1$. Set $\bH_k=\operatorname{diag}(\bI_k,\widetilde{\bH}_k)$ and $\bA^{(k)}=\bH_k\bA^{(k-1)}\bH_k$. Left multiplication modifies only rows $k+1,\dots,n$, zeroing entries $k+2,\dots,n$ of column $k$ while preserving zeros in columns $1,\dots,k-1$; right multiplication modifies only columns $k+1,\dots,n$, leaving columns $1,\dots,k$ intact. With $\bU_0=\bH_1\cdots\bH_{n-2}$, $\bH=\bA^{(n-2)}=\bU_0^T\bA\bU_0$ is upper Hessenberg, and symmetric (hence tridiagonal) whenever $\bA=\bA^T$.
:::

::: {#def-givens-rotation name="Givens Plane Rotation Matrix"}
For indices $1 \leq p < q \leq n$ and an angle $\theta\in\fR$, the **Givens rotation** $\bG(p, q, \theta) \in \fR^{n \times n}$ is the orthogonal matrix equal to $\bI_n$ except at the intersections of rows and columns $p$ and $q$:
$$
g_{pp} = c, \qquad g_{pq} = s, \qquad g_{qp} = -s, \qquad g_{qq} = c,
$$
where $c = \cos\theta$ and $s = \sin\theta$. Left multiplication $\bG^T\bA$ modifies only rows $p$ and $q$ (and can zero a single target entry in row $q$ against row $p$), while similarity $\bA' = \bG^T\bA\bG$ modifies only rows and columns $p$ and $q$.
:::

::: {#lem-hessenberg-qr-invariance name="Invariance of Hessenberg Structure under QR Iteration"}
Let $\bH \in \fR^{n \times n}$ be an upper Hessenberg matrix ($H_{ij} = 0$ for all $i > j + 1$). If $\bH=\bQ\bR$ is computed by successive adjacent-row Givens rotations (@def-givens-rotation), then the reversed product $\bH_+ = \bR\bQ$ is also upper Hessenberg.
:::

::: proofmap
Factor $\bH=\bQ\bR$ via $n-1$ adjacent Givens rotations, track $\bQ\be_j$ to see $\bQ$ is upper Hessenberg, and check $(\bR\bQ)_{ij}=0$.
:::

::: proof
For $j=1,\dots,n-1$, choose an adjacent-row Givens rotation $\bG_j=\bG(j,j+1,\theta_j)^T$ (@def-givens-rotation; or $\bI$ if entry $(j+1,j)$ is already zero) to eliminate entry $(j+1,j)$. Because earlier columns $1,\dots,j-1$ already vanish in rows $j,j+1$, no prior zeros are disturbed, yielding upper triangular $\bR$ (even if $\bH$ is singular) with
$$
\bR = \bG_{n-1}\cdots\bG_1\bH, \qquad \bQ = \bG_1^T\cdots\bG_{n-1}^T.
$$
For each column $j<n$, $\bG_{n-1}^T,\dots,\bG_{j+1}^T$ fix $\be_j$, $\bG_j^T$ mixes only coordinates $j$ and $j+1$, and $\bG_{j-1}^T,\dots,\bG_1^T$ act only on coordinates $\leq j$; hence $Q_{ij}=0$ for $i>j+1$. For any $i>j+1$,
$$
(\bR\bQ)_{ij} = \sum_{l=1}^n R_{il}Q_{lj} = 0,
$$
since $R_{il}=0$ for $l<i$ and $Q_{lj}=0$ for $l\geq i>j+1$.
:::

::: {#rem-practical-qr-algorithm name="Practical shifted QR framework"}
A standard dense eigenvalue computation proceeds in two phases [@golubvanloan2013; @trefethenbau1997]:

1.  **Hessenberg reduction:** Compute $\bH_0=\bU_0^T\bA\bU_0$ via @prp-hessenberg-reduction in $O(n^3)$ flops.

2.  **Implicit shifted QR steps:** Apply shifts while preserving upper Hessenberg form. A schematic single-shift step is
    $$
    \bH_k - \mu_k \bI = \bQ_k \bR_k, \qquad \bH_{k+1} = \bR_k \bQ_k + \mu_k \bI,
    $$
    which preserves Hessenberg structure and costs $O(n^2)$ flops by @lem-hessenberg-qr-invariance. A popular shift choice is the **Wilkinson shift**, defined as the eigenvalue of the trailing $2\times 2$ block $\begin{pmatrix}h_{n-1,n-1}&h_{n-1,n}\\h_{n,n-1}&h_{nn}\end{pmatrix}$ closer to $h_{nn}$ (giving cubic convergence for symmetric tridiagonal matrices). Practical real codes implement Francis implicit single and double shifts via *bulge chasing*—introducing a small perturbation at the top-left corner and chasing it down the subdiagonal with Givens or $3\times 3$ Householder transformations—so that complex conjugate eigenvalue pairs are converged in real arithmetic to real Schur form (@rem-real-schur). Whenever a subdiagonal entry becomes negligible, the matrix deflates into independent smaller blocks.

For a real symmetric matrix, $\bH_0$ is tridiagonal, each implicit Wilkinson-shifted step costs only $O(n)$ flops, and all eigenvalues are computed in $O(n^2)$ flops after the initial $\frac{4}{3}n^3$ reduction [@golubvanloan2013].
:::

# The Jacobi Eigenvalue Algorithm

For a symmetric matrix, an alternative to the QR algorithm drives the off-diagonal entries to zero directly. Each step applies an orthogonal similarity by a Givens plane rotation (@def-givens-rotation) chosen to annihilate one off-diagonal entry. The method, due to Jacobi in 1846, is slower than shifted QR for a general dense matrix. It remains useful because it can compute the small eigenvalues of graded positive definite matrices to high relative accuracy [@demmel1997], and because rotations acting on disjoint pairs of indices can be applied in parallel.

::: {#thm-jacobi-angle-derivation name="Derivation of the Optimal Jacobi Rotation Angle"}
Let $\bA \in \fR^{n \times n}$ be real symmetric and let $1 \leq p < q \leq n$. Under the orthogonal similarity $\bA' = \bG(p, q, \theta)^T \bA \bG(p, q, \theta)$, the $2 \times 2$ principal submatrix at indices $\{p, q\}$ transforms as
$$
\begin{align*}
    \begin{pmatrix} a'_{pp} & a'_{pq} \\ a'_{pq} & a'_{qq} \end{pmatrix}
    &=
    \begin{pmatrix} c & -s \\ s & c \end{pmatrix}
    \begin{pmatrix} a_{pp} & a_{pq} \\ a_{pq} & a_{qq} \end{pmatrix}
    \begin{pmatrix} c & s \\ -s & c \end{pmatrix} \\
    &=
    \begin{pmatrix}
        c^2 a_{pp} - 2cs a_{pq} + s^2 a_{qq} & (c^2 - s^2) a_{pq} + cs (a_{pp} - a_{qq}) \\
        (c^2 - s^2) a_{pq} + cs (a_{pp} - a_{qq}) & s^2 a_{pp} + 2cs a_{pq} + c^2 a_{qq}
    \end{pmatrix}.
\end{align*}
$$
If $a_{pq} = 0$, no rotation is needed ($c=1, s=0$). Otherwise, setting $\tau = \frac{a_{qq} - a_{pp}}{2a_{pq}}$, the choice
$$
t = \frac{\operatorname{sign}(\tau)}{|\tau| + \sqrt{1 + \tau^2}}, \qquad c = \frac{1}{\sqrt{1 + t^2}}, \qquad s = ct
$$
(with $\operatorname{sign}(0) = 1$) gives a rotation angle $|\theta| \leq \pi/4$ that annihilates $a'_{pq} = 0$ while avoiding numerical cancellation.
:::

::: proof
Setting $a'_{pq}=(c^2-s^2)a_{pq}+cs(a_{pp}-a_{qq})=0$ and dividing by $c^2 a_{pq}$ with $t=s/c=\tan\theta$ and $\tau=(a_{qq}-a_{pp})/(2a_{pq})$ gives $t^2+2\tau t-1=0$, with roots $-\tau\pm\sqrt{1+\tau^2}$ of product $-1$. Choosing the smaller-magnitude root ($t=1$ when $\tau=0$ via $\operatorname{sign}(0)=1$) and rationalizing to avoid cancellation yields
$$
t = \operatorname{sign}(\tau)\bigl(\sqrt{1+\tau^2}-|\tau|\bigr)
      = \frac{\operatorname{sign}(\tau)}{|\tau|+\sqrt{1+\tau^2}}.
$$
Since the denominator is at least $1$, $|t|\leq 1$ and hence $|\theta|=|\arctan t|\leq\pi/4$. Setting $c=1/\sqrt{1+t^2}$ and $s=ct$ enforces $c^2+s^2=1$, $s/c=t$, and $a'_{pq}=0$.
:::

::: {.exercise .check}
Perform one Jacobi rotation by hand to zero out the off-diagonal entry of
$$
\bA = \begin{pmatrix} 3 & 2 \\ 2 & 6 \end{pmatrix}.
$$
Explicitly compute $\tau, t, c, s$, and the resulting diagonal matrix $\bA'$. Verify that the diagonal entries of $\bA'$ match the exact roots of $\det(\bA - \lambda\bI) = 0$.
:::

A rotation that annihilates $a_{pq}$ may make a previously annihilated entry nonzero again, so the method does not terminate after $n(n-1)/2$ steps. Convergence follows instead from a quantity that decreases at every step.

::: {#thm-jacobi-convergence name="Monotone Decrease of the Off-Diagonal Frobenius Norm"}
Let $\bA \in \fR^{n \times n}$ be real symmetric, and define the off-diagonal squared Frobenius norm by
$$
\operatorname{off}(\bA)^2 = \sum_{i \neq j} a_{ij}^2 = \|\bA\|_F^2 - \sum_{i=1}^n a_{ii}^2.
$$
For any $1 \leq p < q \leq n$, applying the Jacobi rotation $\bA' = \bG(p, q, \theta)^T \bA \bG(p, q, \theta)$ of @thm-jacobi-angle-derivation satisfies
$$
\operatorname{off}(\bA')^2 = \operatorname{off}(\bA)^2 - 2a_{pq}^2,
$$
which strictly decreases the off-diagonal norm whenever $a_{pq} \neq 0$.
:::

::: proof
Orthogonal invariance of the Frobenius norm (@thm-orthogonal-invariance applied by columns and rows) gives $\|\bA'\|_F^2 = \|\bA\|_F^2$ and preserves the squared Frobenius norm of the $\{p,q\}$ principal $2\times 2$ submatrix while fixing all other diagonal entries $a_{ii}$ ($i\neq p,q$). Since $a'_{pq}=0$,
$$
(a'_{pp})^2 + (a'_{qq})^2 = a_{pp}^2 + a_{qq}^2 + 2a_{pq}^2.
$$
Subtracting from $\|\bA'\|_F^2 = \|\bA\|_F^2$ gives $\operatorname{off}(\bA')^2 = \operatorname{off}(\bA)^2 - 2a_{pq}^2$.
:::

::: {.exercise .derive}
Prove that for a real symmetric $n \times n$ matrix, if the largest off-diagonal entry in magnitude is selected at each step (Classical Jacobi), then $\operatorname{off}(\bA^{(k+1)})^2 \leq \left( 1 - \frac{2}{n(n-1)} \right) \operatorname{off}(\bA^{(k)})^2$.
:::

::: {#def-cyclic-jacobi name="Cyclic Jacobi Algorithm"}
Let $\bA^{(0)}=\bA\in\fR^{n\times n}$ be real symmetric and set $\bV=\bI_n$. While $\operatorname{off}(\bA)>\texttt{tol}\,\|\bA^{(0)}\|_F$, sweep through the pairs $1\leq p<q\leq n$ in a fixed order. For each pair, compute $c$ and $s$ from @thm-jacobi-angle-derivation, replace $\bA$ by $\bG(p,q,\theta)^T\bA\bG(p,q,\theta)$, and replace $\bV$ by $\bV\bG(p,q,\theta)$. On termination, the diagonal of $\bA$ approximates the eigenvalues and the columns of $\bV$ the eigenvectors.
:::

@thm-jacobi-convergence shows that $\operatorname{off}(\bA)^2$ decreases by $2a_{pq}^2$ at every rotation. Choosing the largest off-diagonal entry at each step gives linear convergence, as the exercise above shows. The cyclic order avoids that search, and once the off-diagonal entries are small compared with the gaps between the eigenvalues, cyclic Jacobi converges quadratically, measured sweep by sweep [@golubvanloan2013]. Each sweep costs $O(n^3)$ flops.

# Shifted Hessenberg Systems

Several calculations require the solution of $(s\bI-\bA)\bx=\bb$ for many complex shifts $s$ with the same $\bA$ and $\bb$. The vector $(s\bI-\bA)^{-1}\bb$ is the resolvent of $\bA$ applied to $\bb$. Resolvents appear in Laplace transforms of solutions of linear differential equations, in frequency responses, and in contour-integral formulas for matrix functions. Factoring $s\bI-\bA$ separately for each of $N$ shifts costs $O(n^3)$ operations per shift. The Hessenberg reduction of @prp-hessenberg-reduction removes this repetition, because adding a multiple of the identity does not change Hessenberg structure.

::: {#thm-hessenberg-shifted-solve name="Shifted Solves with a Hessenberg Matrix"}
Let $\bA=\bQ\bH\bQ^T$ with $\bQ\in\fR^{n\times n}$ orthogonal and $\bH\in\fR^{n\times n}$ upper Hessenberg, and let $s\in\fC$ not be an eigenvalue of $\bA$. Then $\bx=(s\bI-\bA)^{-1}\bb$ is given by
$$
(s\bI-\bH)\by=\bQ^T\bb,
    \qquad
    \bx=\bQ\by.
$$
Gaussian elimination with partial pivoting solves the Hessenberg system in $O(n^2)$ operations. At each step, the only possible row interchange is between the pivot row and the row directly below it.
:::

::: proof
Substituting $\bx=\bQ\by$ into $(s\bI-\bA)\bx=\bb$ and left-multiplying by $\bQ^T$ gives $(s\bI-\bH)\by=\bQ^T\bb$, nonsingular because $s\notin\sigma(\bA)=\sigma(\bH)$.

Since $s\bI-\bH$ is upper Hessenberg, induct on step $k=1,\dots,n-1$: column $k$ of the active submatrix has at most one subdiagonal nonzero (row $k+1$), so partial pivoting swaps at most rows $k$ and $k+1$, computes one multiplier, and updates one row of length at most $n-k+1$ without disturbing rows $k+2,\dots,n$. Total elimination work is $\sum_{k=1}^{n-1}(n-k+1)=O(n^2)$, as is back-substitution.
:::

Reducing a real matrix $\bA$ to Hessenberg form with Householder reflectors costs about $\tfrac{10}{3}n^3$ real flops when $\bQ$ is kept in factored form, and this reduction is done once [@golubvanloan2013]. For $N$ real shifts, applying $\bQ^T$ and $\bQ$ and solving $(s\bI-\bH)\by=\bQ^T\bb$ costs $O(n^2)$ real flops per shift, giving $\tfrac{10}{3}n^3+O(Nn^2)$ total flops compared with $\tfrac{2}{3}Nn^3$ for separate real LU factorizations—breaking even after roughly five shifts. When the shifts $s\in\fC$ are complex, each shifted Hessenberg solve takes $O(n^2)$ complex operations (each complex multiply–add costing up to $8$ real flops) whereas a separate dense complex LU factorization costs $\tfrac{2}{3}n^3$ complex operations ($\approx\tfrac{8}{3}n^3$ real flops), so the one-time real Hessenberg reduction pays for itself even sooner. For applications of shifted Hessenberg resolvent solves to contour-integral approximations of the matrix exponential, see [Matrix Exponentials and Krylov Subspace Actions](matrix-exponential.md).

# Further Exercises

::: {.exercise .compute name="Observed cubic convergence of RQI"}
Apply RQI to a symmetric matrix with distinct eigenvalues, starting from several unit vectors close to the same eigenvector.

1.  Record the angle errors $\theta_k=\angle(\bv^{(k)},\bq_*)$ and the ratios $\sin\theta_{k+1}/\sin^3\theta_k$.

2.  Record the Rayleigh errors and verify the cubic relation in @thm-rqi-cubic before rounding error dominates.

3.  Repeat with two nearly repeated eigenvalues and explain how the spectral gap enters the constants in the proof.
:::

::: {.exercise .explore name="Failure of unshifted QR on an exchange matrix"}
Let $\bP = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$.

1.  Compute the QR factorization $\bP = \bQ_0 \bR_0$.

2.  Compute $\bP_1 = \bR_0 \bQ_0$ and show that $\bP_1 = \bP$.

3.  Repeat the step with a nonzero shift. Determine which shifts break the cycle, and explain how the Wilkinson shift from the trailing $2\times 2$ block permits immediate deflation in this example.
:::

::: {.exercise .compute name="Givens rotation Hessenberg QR"}
Write a Julia function that executes one step of shifted QR on an upper Hessenberg matrix $\bH \in \fR^{n \times n}$ using $n-1$ Givens rotations (@def-givens-rotation and @lem-hessenberg-qr-invariance). Verify that your implementation requires $O(n^2)$ flops rather than $O(n^3)$.
:::

::: {#exr-eigen-algorithm-exercises .compute name="Many shifted solves"}
For a random $200\times200$ matrix, compare the time to solve $(s_k\bI-\bA)\bx_k=\bb$ for $k=1,\dots,N$ by separate LU factorizations and by one Hessenberg reduction (@prp-hessenberg-reduction) followed by @thm-hessenberg-shifted-solve. Find the value of $N$ at which the two approaches cost the same, and compare it with the flop estimate in the text.
:::
