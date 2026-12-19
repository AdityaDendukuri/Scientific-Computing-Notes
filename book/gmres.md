---
title: 'The Generalized Minimal Residual (GMRES) Method'
---

For a nonsymmetric matrix, the SPD energy argument no longer supplies an objective to minimize. The residual norm remains meaningful: we can choose the available correction that best satisfies the equations. GMRES applies this choice to an expanding Krylov subspace [@saadschultz1986].

Arnoldi provides orthonormal coordinates for the corrections and their images under $\bA$. In those coordinates, the minimization becomes a small least-squares problem. We derive that reduction, update its solution with plane rotations, and examine what is lost when the stored basis is discarded at a restart.

# Reduction to Hessenberg Least Squares

Let $\br^{(0)}=\bb-\bA\bx^{(0)}$ be nonzero and let $\beta=\|\br^{(0)}\|_2$. We run the Arnoldi iteration of @def-arnoldi-iteration from $\bv_1=\br^{(0)}/\beta$. By @thm-arnoldi-factorization, after $k$ steps the columns of $\bV_k$ form an orthonormal basis of $\mathcal{K}_k(\bA,\br^{(0)})$ and $\bA\bV_k=\bV_{k+1}\bar{\bH}_k$. These two facts reduce the residual minimization in $\fR^n$ to a small least-squares problem.

At the first step, the correction has the form $\alpha\br^{(0)}$. We therefore minimize $\|\br^{(0)}-\alpha\bA\br^{(0)}\|_2$. The next exercise solves this scalar problem. Later steps allow more correction directions, but apply the same least-squares principle.

::: {.exercise .derive}
Assume $\bA\br^{(0)}\neq\bzero$. Expand the squared residual and derive
$$
\alpha=\frac{(\bA\br^{(0)})^T\br^{(0)}}{\|\bA\br^{(0)}\|_2^2}.
$$
Compare this with the first CG step for an SPD matrix. Which quantity is each method minimizing? Find an invertible matrix and a nonzero residual for which this first GMRES correction is zero.
:::

::: {#thm-gmres-ls name="The GMRES Projected Least-Squares Problem"}
Assume the Arnoldi process has completed $k$ steps without breakdown. Let any vector in the affine space $\bx^{(0)} + \mathcal{K}_k(\bA, \br^{(0)})$ be parameterized as $\bx = \bx^{(0)} + \bV_k \by$ for some vector $\by \in \fR^k$. The residual vector satisfies
$$
\br(\bx) = \bb - \bA(\bx^{(0)} + \bV_k \by) = \br^{(0)} - \bA \bV_k \by = \beta \bv_1 - \bV_{k+1} \bar{\bH}_k \by = \bV_{k+1} (\beta \be_1 - \bar{\bH}_k \by).
$$
Because the columns of $\bV_{k+1}$ are orthonormal, $\bV_{k+1}$ is an isometry in the Euclidean norm:
$$
\|\bb - \bA\bx\|_2 = \|\beta \be_1 - \bar{\bH}_k \by\|_2,
$$
where $\be_1 = (1, 0, \dots, 0)^T \in \fR^{k+1}$. The GMRES iterate is $\bx^{(k)} = \bx^{(0)} + \bV_k \by_k$, where $\by_k$ uniquely solves the $(k+1) \times k$ upper Hessenberg least-squares problem
$$
\by_k = \arg\min_{\by \in \fR^k} \|\beta \be_1 - \bar{\bH}_k \by\|_2.
$$
:::

::: proofmap
Substitute $\bA\bV_k = \bV_{k+1}\bar{\bH}_k$ (@thm-arnoldi-factorization), apply $\bV_{k+1}$’s isometry, and verify $\bar{\bH}_k$’s full column rank from the bottom row up.
:::

::: proof
Every $\bx \in \bx^{(0)} + \mathcal{K}_k(\bA,\br^{(0)})$ is uniquely $\bx = \bx^{(0)} + \bV_k\by$ ($\by \in \fR^k$). Substituting $\bA\bV_k = \bV_{k+1}\bar{\bH}_k$ and $\br^{(0)} = \beta\bv_1 = \bV_{k+1}(\beta\be_1)$ gives
$$
\bb - \bA\bx
    = \br^{(0)} - \bA\bV_k\by
    = \bV_{k+1}(\beta\be_1 - \bar{\bH}_k\by).
$$
Setting $\bz = \beta\be_1 - \bar{\bH}_k\by$, orthonormality ($\bV_{k+1}^T\bV_{k+1} = \bI$) yields $\|\bV_{k+1}\bz\|_2^2 = \bz^T\bV_{k+1}^T\bV_{k+1}\bz = \|\bz\|_2^2$, so minimizing $\|\bb - \bA\bx\|_2$ is equivalent to minimizing $\|\beta\be_1 - \bar{\bH}_k\by\|_2$.

For uniqueness, if $\bar{\bH}_k\by = \bzero$, then row $k+1$ gives $h_{k+1,k}y_k = 0 \implies y_k = 0$ (as $h_{k+1,k} \neq 0$ before breakdown); proceeding upward through rows $k,\dots,2$ yields $y_{k-1} = \dots = y_1 = 0$. Thus $\bar{\bH}_k$ has full column rank and the minimizer is unique [@saadschultz1986; @saad2003].
:::

::: {.exercise .derive}
Using @thm-gmres-ls and the orthogonality condition for least squares, prove that the GMRES residual satisfies $\br^{(k)} \perp \bA\mathcal{K}_k(\bA,\br^{(0)})$. Then explain why enlarging the Krylov subspace cannot increase the minimum residual norm, so that $\|\br^{(k+1)}\|_2 \leq \|\br^{(k)}\|_2$.
:::

::: {#thm-gmres-polynomial-bound name="Polynomial Residual Characterization and Spectral Bound"}
Let $\br^{(0)} = \bb - \bA\bx^{(0)} \neq \bzero$. The $k$-th GMRES residual satisfies the polynomial minimization property
$$
\|\br^{(k)}\|_2 = \min_{p \in \mathcal{P}_k,\, p(0)=1} \|p(\bA)\br^{(0)}\|_2.
$$
If $\bA$ is diagonalizable over $\fC$ as $\bA = \bX \boldsymbol{\Lambda} \bX^{-1}$ with $\bX, \boldsymbol{\Lambda} \in \fC^{n \times n}$ and $\boldsymbol{\Lambda} = \operatorname{diag}(\lambda_1, \dots, \lambda_n)$, then the relative residual is bounded by
$$
\frac{\|\br^{(k)}\|_2}{\|\br^{(0)}\|_2} \leq \kappa_2(\bX) \min_{p \in \mathcal{P}_k,\, p(0)=1} \max_{\lambda \in \sigma(\bA)} |p(\lambda)|.
$$
:::

::: proof
By @thm-krylov-polynomial, residuals over $\bx^{(0)} + \mathcal{K}_k(\bA, \br^{(0)})$ are precisely $p(\bA)\br^{(0)}$ with $p \in \mathcal{P}_k$, $p(0) = 1$, giving the first identity. If $\bA = \bX\boldsymbol\Lambda\bX^{-1}$, then $p(\bA) = \bX p(\boldsymbol\Lambda)\bX^{-1}$, so for every admissible $p$,
$$
\|p(\bA)\br^{(0)}\|_2
    \leq \|\bX\|_2 \|p(\boldsymbol\Lambda)\|_2 \|\bX^{-1}\|_2 \|\br^{(0)}\|_2
    = \kappa_2(\bX) \max_{\lambda \in \sigma(\bA)} |p(\lambda)|\,\|\br^{(0)}\|_2.
$$
Minimizing over $p$ and dividing by $\|\br^{(0)}\|_2 > 0$ yields the bound.
:::

# Givens Rotations

::: {#thm-gmres-givens name="Incremental QR Factorization of the Hessenberg Matrix"}
Assume no Arnoldi breakdown has occurred through step $k$ ($h_{k+1,k} \neq 0$). At step $k$, applying the previously accumulated Givens rotations $\bG_1, \dots, \bG_{k-1}$ (@def-givens-rotation) transforms the first $k$ entries of the new column of $\bar{\bH}_k$, producing an updated $(k,k)$ entry $h_{kk}^{(k-1)}$. The subdiagonal entry $h_{k+1,k}$ at position $(k+1, k)$ is then eliminated using a new Givens rotation $\bG_k$ acting on rows $k$ and $k+1$ with $2\times 2$ block
$$
\begin{pmatrix} c_k & s_k \\ -s_k & c_k \end{pmatrix}, \qquad c_k = \frac{h_{kk}^{(k-1)}}{\sqrt{(h_{kk}^{(k-1)})^2 + h_{k+1,k}^2}}, \quad s_k = \frac{h_{k+1,k}}{\sqrt{(h_{kk}^{(k-1)})^2 + h_{k+1,k}^2}}.
$$
Applying $\bG_k \cdots \bG_1$ transforms $\bar{\bH}_k$ into an upper triangular matrix $\bR_k$ with a zero final row, and transforms $\beta \be_1$ into $\bg_{k+1} = (\gamma_1, \dots, \gamma_k, \gamma_{k+1})^T$. The residual norm at iteration $k$ is obtained without forming $\bx^{(k)}$:
$$
\|\br^{(k)}\|_2 = |\gamma_{k+1}|.
$$
:::

::: proofmap
Zero $\bar{\bH}_k$’s subdiagonal with orthogonal Givens rotations, splitting @thm-gmres-ls’s objective into a triangular solve plus $|\gamma_{k+1}|^2$.
:::

::: proof
The product $\bQ_k = \bG_k \cdots \bG_1$ of Givens rotations is orthogonal on $\fR^{k+1}$. Applying $\bG_1,\dots,\bG_{k-1}$ to column $k$ leaves only $h_{k+1,k} \neq 0$ below row $k$; $\bG_k$ (whose denominator is positive) zeroes it, giving
$$
\bQ_k\bar{\bH}_k = \begin{pmatrix}\bR_k\\\bzero^T\end{pmatrix},
    \qquad \bQ_k(\beta\be_1) = \begin{pmatrix}\bg_{1:k}\\\gamma_{k+1}\end{pmatrix},
$$
with $\bR_k \in \fR^{k \times k}$ nonsingular since $\bar{\bH}_k$ has full column rank (@thm-gmres-ls). By orthogonality of $\bQ_k$,
$$
\|\beta\be_1 - \bar{\bH}_k\by\|_2^2
    = \|\bg_{1:k} - \bR_k\by\|_2^2 + |\gamma_{k+1}|^2.
$$
Solving $\bR_k\by = \bg_{1:k}$ zeroes the first term, so by @thm-gmres-ls, $\|\br^{(k)}\|_2 = |\gamma_{k+1}|$ without forming $\bx^{(k)}$.
:::

::: {.remark name="Happy breakdown vs. stagnation"}
If the subdiagonal entry $h_{k+1,k}$ vanishes, @cor-arnoldi-breakdown shows that the Krylov subspace is invariant under $\bA$. When $\bA$ is nonsingular, its restriction to this invariant subspace is nonsingular, so the GMRES least-squares problem has residual zero and $\bx^{(k)}$ is the exact solution. Termination for this reason is called happy breakdown. Stagnation is a different phenomenon. The Krylov space may continue to grow while its image under $\bA$ contributes no useful correction to the residual. Non-normality, an unfavorable polynomial approximation problem, or a poor preconditioner can all cause this behavior, and the residual history alone does not identify which one is responsible [@greenbaum1997].
:::

# Restarted GMRES and Practical Considerations

::: {#def-gmres-restarted name="Restarted GMRES($m$)"}
Full GMRES requires storing $k$ basis vectors of length $n$, incurring $O(kn)$ memory storage and $O(k^2 n)$ orthogonalization flops. To avoid memory exhaustion on large systems, the algorithm is restarted every $m$ steps:

1.  Run $m$ steps of GMRES starting from $\bx^{(0)}$ to produce $\bx^{(m)}$.

2.  Compute the residual $\br^{(m)} = \bb - \bA\bx^{(m)}$.

3.  Clear the Krylov basis vectors, set $\bx^{(0)} \leftarrow \bx^{(m)}$, and repeat.
:::

::: {.exercise .derive name="Left versus right preconditioning"}
Compare left preconditioning ($\bM^{-1}\bA\bx = \bM^{-1}\bb$) and right preconditioning ($\bA\bM^{-1}\by = \bb$, $\bx = \bM^{-1}\by$). Show that right-preconditioned GMRES minimizes the true residual $\|\bb-\bA\bx\|_2$, whereas left-preconditioned GMRES minimizes $\|\bM^{-1}(\bb-\bA\bx)\|_2$. Explain why a code that uses left preconditioning may need to monitor both quantities.
:::

::: {.remark name="The trade-off of restarting"}
Restarted GMRES($m$) bounds memory usage to $O(mn)$ and bounds orthogonalization cost per cycle. However, restarting discards the accumulated Krylov subspace and destroys the global optimality property. If $m$ is chosen too small, the algorithm may stagnate completely.
:::

# Further Exercises

::: {.exercise .check name="Arnoldi factorization by hand"}
For the matrix and initial residual
$$
\bA = \begin{pmatrix} 1 & 1 & 0 \\ 0 & 2 & 1 \\ 0 & 0 & 3 \end{pmatrix}, \qquad \br^{(0)} = \begin{pmatrix} 1 \\ 0 \\ 1 \end{pmatrix},
$$
perform two steps of the Arnoldi iteration by hand.

1.  Compute $\bv_1$ and $\bw_1 = \bA\bv_1$. Find $h_{11}, h_{21}$ and $\bv_2$.

2.  Compute $\bw_2 = \bA\bv_2$. Find $h_{12}, h_{22}, h_{32}$ and $\bv_3$.

3.  Explicitly assemble the matrices $\bV_2$ and the $3 \times 2$ upper Hessenberg matrix $\bar{\bH}_2$.
:::

::: {.exercise .check name="Hessenberg QR and residual norm via Givens"}
Using the $3 \times 2$ matrix $\bar{\bH}_2$ from the preceding Arnoldi exercise and @thm-gmres-givens:

1.  Form the Givens rotation $\bG_1$ that eliminates $h_{21}$, apply $\bG_1$ to column $2$ of $\bar{\bH}_2$ to obtain $h_{22}^{(1)}$, and then form the rotation $\bG_2$ that eliminates $h_{32}$.

2.  Apply $\bG_1$ and $\bG_2$ in order to the right-hand side vector $\beta \be_1 = (\sqrt{2}, 0, 0)^T$.

3.  Read off the residual norm $\|\br^{(2)}\|_2$ from the transformed vector without computing $\bx^{(2)}$.
:::

::: {.exercise .derive name="GMRES polynomial minimax on an ellipse"}
Suppose $\bA$ is diagonalizable ($\bA=\bX\boldsymbol\Lambda\bX^{-1}$) and its eigenvalues lie in an ellipse in $\fC$ centered at $c > 0$ with real foci $c \pm d$, semi-major axis $a$, and semi-minor axis $b = \sqrt{a^2 - d^2}$, satisfying $0 < d < a < c$ (so the ellipse does not contain the origin).

1.  Using the scaled Chebyshev polynomial $p(z) = T_k((c - z)/d) / T_k(c/d)$ from [Chebyshev Polynomials and Nodes](interpolation.md#sec-chebyshev-theory), show that $p(0) = 1$.

2.  Parameterize the ellipse boundary as $z(\theta) = c + a\cos\theta + i b\sin\theta$ and use the identity $T_k\bigl(\tfrac{1}{2}(w + w^{-1})\bigr) = \tfrac{1}{2}(w^k + w^{-k})$ to evaluate $\max_{\theta} |T_k((c-z(\theta))/d)|$ and $T_k(c/d)$. Apply @thm-gmres-polynomial-bound to derive an explicit upper bound for $\|\br^{(k)}\|_2 / \|\br^{(0)}\|_2$ in terms of $a$, $b$, $c$, and $d$.
:::

::: {#exr-gmres-exercises .explore name="Exact stagnation for a cyclic permutation"}
Let $\bA$ be the cyclic permutation matrix defined by $\bA\be_j=\be_{j+1}$ for $j<n$ and $\bA\be_n=\be_1$. Take $\bx^{(0)}=\bzero$ and $\bb=\be_1$.

1.  Prove that $\mathcal{K}_k(\bA,\bb)=\operatorname{span}\{\be_1,\dots,\be_k\}$ for $k<n$.

2.  Show that $\bA\mathcal{K}_k=\operatorname{span}\{\be_2,\dots,\be_{k+1}\}$ is orthogonal to $\bb$. Conclude that $\|\br^{(k)}\|_2=1$ for every $k<n$.

3.  Show that $\bx=\be_n$ becomes available at step $n$ and gives zero residual. Construct the degree-$n$ residual polynomial that vanishes on the spectrum of $\bA$, and explain why no polynomial of smaller degree can do so.
:::
