---
title: 'The Lanczos Algorithm'
---

When $\bA$ is real symmetric, the Arnoldi process of [Krylov Subspaces and the Arnoldi Process](arnoldi.md) simplifies in two ways. First, the projected matrix $\bH_k=\bV_k^T\bA\bV_k$ is symmetric as well as Hessenberg, so it is tridiagonal. Each new basis vector then needs to be orthogonalized only against the two preceding ones, and the cost per step no longer grows with $k$. Second, the Rayleigh quotient characterization of @thm-courant-fischer applies to the projected matrix. The characterization shows that the extreme Ritz values are the best estimates of the extreme eigenvalues available from the Krylov subspace.

We first derive the three-term recurrence that defines the Lanczos algorithm [@lanczos1950]. We then show that the extreme Ritz values move monotonically toward the extreme eigenvalues and that they are never worse than the power-iteration estimate obtained with the same number of products. A numerical example compares the two methods. The section ends with the loss of orthogonality that occurs in floating-point arithmetic.

::: example
Let $\bA = \operatorname{diag}(0, 1, 2)$ and $\bv_1 = \tfrac{1}{\sqrt{3}}(1, 1, 1)^T$. Applying $\bA$ gives $\alpha_1 = \bv_1^T\bA\bv_1 = 1$, residual $\bw_1 = \bA\bv_1 - \alpha_1\bv_1 = \tfrac{1}{\sqrt{3}}(-1, 0, 1)^T$, $\beta_1 = \|\bw_1\|_2 = \sqrt{2/3}$, and $\bv_2 = \tfrac{1}{\sqrt{2}}(-1, 0, 1)^T$. At step two, $\bv_1^T\bA\bv_2 = \sqrt{2/3} = \beta_1$ by symmetry, $\alpha_2 = \bv_2^T\bA\bv_2 = 1$, $\beta_2 = \sqrt{1/3}$, and $\bv_3 = \tfrac{1}{\sqrt{6}}(1, -2, 1)^T$ satisfies $\bv_1^T\bA\bv_3 = 0$ automatically. Already at $k=2$, the $2\times 2$ tridiagonal projection
$$
\bT_2 = \begin{pmatrix} 1 & \sqrt{2/3} \\ \sqrt{2/3} & 1 \end{pmatrix}
$$
has eigenvalues $1 \pm \sqrt{2/3} \approx 0.184, 1.816$ tightly bracketing the true extremes $0$ and $2$.
:::

# The Three-Term Recurrence

::: {#thm-lanczos-tridiagonal name="Tridiagonal Projection"}
Let $\bA\in\fR^{n\times n}$ be real symmetric, and suppose the Arnoldi iteration (@def-arnoldi-iteration) reaches step $k$ without prior breakdown ($h_{j+1,j}\neq 0$ for $1\leq j < k$). Then $\bH_k$ is symmetric tridiagonal. Writing $\alpha_j=h_{jj}$ ($1\leq j\leq k$) and $\beta_j=h_{j+1,j}$ ($1\leq j\leq k-1$), we have
$$
\bH_k=\bT_k=\begin{pmatrix}
        \alpha_1 & \beta_1 & & \\
        \beta_1 & \alpha_2 & \ddots & \\
        & \ddots & \ddots & \beta_{k-1} \\
        & & \beta_{k-1} & \alpha_k
    \end{pmatrix},
$$
with $h_{ij}=0$ for $i<j-1$ and $h_{j-1,j}=\beta_{j-1}$ for $2\leq j\leq k$.
:::

::: proof
Since $\bA^T=\bA$, $\bH_k^T=(\bV_k^T\bA\bV_k)^T=\bV_k^T\bA^T\bV_k=\bH_k$, so $h_{ij}=h_{ji}$. Because $\bH_k$ is upper Hessenberg, $h_{ij}=0$ for $i>j+1$, and by symmetry $h_{ij}=h_{ji}=0$ for $i<j-1$ as well. Hence $\bH_k$ is symmetric tridiagonal with $h_{j-1,j}=h_{j,j-1}=\beta_{j-1}$ ($2\leq j\leq k$).
:::

::: {.exercise .derive}
Use symmetry directly to explain why $\bv_i^T\bA\bv_j=0$ for $i<j-1$: move $\bA$ to $\bv_i$ and locate $\bA\bv_i$ in the earlier Krylov subspace. This gives a second explanation of why the recurrence needs only two previous directions in exact arithmetic.
:::

In the Arnoldi iteration, the coefficient $h_{ij}$ is the component of $\bA\bv_j$ along $\bv_i$. @thm-lanczos-tridiagonal shows that these components vanish for $i<j-1$ in exact arithmetic, so the inner loop of Step 2 reduces to two subtractions. The coefficient for $i=j-1$ is already known from the previous step. Substituting these facts into @def-arnoldi-iteration gives the Lanczos iteration.

::: {#def-lanczos-iteration name="The Lanczos Iteration"}
Let $\bA\in\fR^{n\times n}$ be symmetric and let $\bv_1\in\fR^n$ be a unit vector. Set $\bv_0=\bzero$ and $\beta_0=0$. For $j=1,2,\dots,k$:

1.  Compute $\bw=\bA\bv_j-\beta_{j-1}\bv_{j-1}$.

2.  Compute $\alpha_j=\bv_j^T\bw$ and update $\bw\leftarrow\bw-\alpha_j\bv_j$.

3.  Compute $\beta_j=\|\bw\|_2$.

4.  If $\beta_j=0$, stop. Otherwise, set $\bv_{j+1}=\bw/\beta_j$.
:::

::: {#cor-lanczos-relation name="The Lanczos Relation"}
Suppose the Lanczos iteration completes $k$ steps without breakdown ($\beta_j\neq 0$ for $j=1,\dots,k$, which forces $k < n$). Then $\bV_k=(\bv_1\ \cdots\ \bv_k)$ has orthonormal columns spanning $\mathcal{K}_k(\bA,\bv_1)$, and
$$
\bA\bV_k=\bV_k\bT_k+\beta_k\bv_{k+1}\be_k^T,
    \qquad
    \bT_k=\bV_k^T\bA\bV_k.
$$
If breakdown first occurs at step $k$ ($\beta_j\neq 0$ for $j<k$ and $\beta_k=0$), then $\bA\bV_k=\bV_k\bT_k$ and $\mathcal{K}_k(\bA,\bv_1)$ is invariant under $\bA$.
:::

::: proof
Induct on $j=1,\dots,k$ to show that Lanczos generates the identical $\bv_1,\dots,\bv_{j+1}$ and $\alpha_j=h_{jj}$, $\beta_j=h_{j+1,j}$ as Arnoldi (@def-arnoldi-iteration). For $j=1$, $\beta_0\bv_0=\bzero$ matches Arnoldi directly. Given agreement through $j-1$ ($2\leq j\leq k$), @thm-lanczos-tridiagonal gives $h_{ij}=0$ ($i\leq j-2$) and $h_{j-1,j}=\beta_{j-1}$, so Arnoldi’s orthogonalization reduces to $\bw=\bA\bv_j-\beta_{j-1}\bv_{j-1}$, $\alpha_j=\bv_j^T\bw=\bv_j^T\bA\bv_j=h_{jj}$ (since $\bv_j^T\bv_{j-1}=0$), and $\bw\leftarrow\bw-\alpha_j\bv_j$, matching $\beta_j$ and $\bv_{j+1}$. The result then follows from @thm-arnoldi-factorization and @cor-arnoldi-breakdown.
:::

::: {.exercise .check}
Carry out two steps of the Lanczos iteration by hand for $\bA=\operatorname{diag}(4,2,1)$ and $\bv_1=(1,1,1)^T/\sqrt{3}$. Write down $\alpha_1$, $\beta_1$, $\alpha_2$, and $\bT_2$, and compute $\beta_2$.
:::

::: {.remark name="Lanczos cost"}
In exact arithmetic, each step requires one product with $\bA$ and $O(n)$ further operations, independent of $k$. Reorthogonalization in floating-point arithmetic adds work and may require storing the earlier vectors. If only eigenvalues are wanted, the iteration needs to keep just $\bv_{j-1}$, $\bv_j$, and the scalars $\alpha_j,\beta_j$. If Ritz vectors are also wanted, we either store $\bV_k$ or run the recurrence a second time to form $\bV_k\bs$.
:::

# Rayleigh–Ritz Approximation

The Ritz pairs of @def-ritz-pair are now the eigenpairs of the symmetric tridiagonal matrix $\bT_k$, so the Ritz values are real. @thm-ritz-residual gives their residuals as $\beta_k|s_k|$. Symmetry also lets us say how good the Ritz values are. Throughout, let $\lambda_1\leq\cdots\leq\lambda_n$ be the eigenvalues of $\bA$ and let $\theta_1^{(k)}\leq\cdots\leq\theta_k^{(k)}$ be the eigenvalues of $\bT_k$.

::: {#thm-rayleigh-ritz-optimality name="Rayleigh–Ritz Optimality"}
Suppose the Lanczos iteration reaches step $k$ without prior breakdown ($\beta_j\neq 0$ for $1\leq j<k$), and let $R(\bx)=\bx^T\bA\bx/(\bx^T\bx)$ be the Rayleigh quotient (@def-rayleigh-quotient). The extreme Ritz values are the extreme values of $R(\bx)$ over $\mathcal{K}_k=\mathcal{K}_k(\bA,\bv_1)$:
$$
\theta_k^{(k)}=\max_{\bx\in\mathcal{K}_k,\,\bx\neq\bzero}R(\bx),
    \qquad
    \theta_1^{(k)}=\min_{\bx\in\mathcal{K}_k,\,\bx\neq\bzero}R(\bx).
$$
Consequently, $\lambda_1\leq\theta_1^{(k)}$ and $\theta_k^{(k)}\leq\lambda_n$.
:::

::: proof
By @cor-lanczos-relation, $\by\mapsto\bx=\bV_k\by$ is a bijection from $\fR^k\setminus\{\bzero\}$ onto $\mathcal{K}_k\setminus\{\bzero\}$. Using $\bV_k^T\bV_k=\bI_k$ and $\bV_k^T\bA\bV_k=\bT_k$,
$$
R_{\bA}(\bV_k\by) = \frac{\by^T(\bV_k^T\bA\bV_k)\by}{\by^T(\bV_k^T\bV_k)\by} = \frac{\by^T\bT_k\by}{\by^T\by} = R_{\bT_k}(\by).
$$
By @def-rayleigh-quotient, the extreme values of $R_{\bT_k}$ on $\fR^k\setminus\{\bzero\}$ are $\theta_1^{(k)}$ and $\theta_k^{(k)}$, while $\lambda_1\leq R_{\bA}(\bx)\leq\lambda_n$ on $\fR^n\setminus\{\bzero\}\supseteq\mathcal{K}_k\setminus\{\bzero\}$ gives $\lambda_1\leq\theta_1^{(k)}$ and $\theta_k^{(k)}\leq\lambda_n$.
:::

::: {#cor-ritz-interlacing name="Monotone Convergence of the Extreme Ritz Values"}
If the Lanczos iteration reaches step $k+1$ without prior breakdown ($\beta_j\neq 0$ for $1\leq j\leq k$), the Ritz values at consecutive steps interlace:
$$
\theta_i^{(k+1)}\leq\theta_i^{(k)}\leq\theta_{i+1}^{(k+1)},
    \qquad i=1,\dots,k.
$$
In particular, $\theta_k^{(k)}$ is nondecreasing and bounded above by $\lambda_n$, and $\theta_1^{(k)}$ is nonincreasing and bounded below by $\lambda_1$. They reach the extreme eigenvalues represented in the starting vector when the corresponding invariant Krylov subspace is exhausted. Reaching $\lambda_n$ or $\lambda_1$ requires a nonzero starting component in its eigenspace.
:::

::: proof
Since $\bT_k$ is the leading $k\times k$ principal submatrix of $\bT_{k+1}$, Cauchy interlacing (@thm-cauchy-interlacing) yields $\theta_i^{(k+1)}\leq\theta_i^{(k)}\leq\theta_{i+1}^{(k+1)}$ ($1\leq i\leq k$), giving monotonicity of $\theta_1^{(k)}$ ($i=1$) and $\theta_k^{(k)}$ ($i=k$). The bounds $\lambda_1\leq\theta_1^{(k)}$ and $\theta_k^{(k)}\leq\lambda_n$ follow from @thm-rayleigh-ritz-optimality, and exactness at breakdown follows from @cor-arnoldi-breakdown.
:::

::: {.exercise .explore}
Does monotonicity of $\theta_k^{(k)}$ and $\theta_1^{(k)}$ alone imply that their limits are $\lambda_n$ and $\lambda_1$? Construct an explicit symmetric matrix and starting vector orthogonal to an extreme eigenspace to see what limit is reached instead.
:::

::: {.exercise .check}
For $\bT_2$ from the hand Lanczos exercise above, compute both Ritz values and their residuals using @thm-ritz-residual. Verify the interlacing inequalities of @cor-ritz-interlacing between the Ritz value $\theta_1^{(1)}=\alpha_1$, the two eigenvalues of $\bT_2$, and the eigenvalues of $\bA$.
:::

::: {#cor-lanczos-vs-power name="Lanczos Improves on Power Iteration"}
Let $\bA$ be symmetric positive definite, assume the Lanczos iteration reaches step $k$ without prior breakdown ($\beta_j\neq 0$ for $1\leq j<k$), and let $\lambda^{(k-1)}$ be the Rayleigh quotient estimate of @def-power-iteration after $k-1$ power steps from $\bv^{(0)}=\bv_1$. Both $\lambda^{(k-1)}$ and $\theta_k^{(k)}$ require $k$ products with $\bA$, and
$$
\lambda^{(k-1)}\leq\theta_k^{(k)}\leq\lambda_n.
$$
:::

::: proof
The iterate $\bv^{(k-1)}\propto\bA^{k-1}\bv_1$ lies in $\mathcal{K}_k(\bA,\bv_1)\setminus\{\bzero\}$, so @thm-rayleigh-ritz-optimality gives
$$
\lambda^{(k-1)} = R(\bv^{(k-1)}) \leq \max_{\bx\in\mathcal{K}_k\setminus\{\bzero\}} R(\bx) = \theta_k^{(k)} \leq \lambda_n.
$$
Both methods use $k$ products with $\bA$ ($k-1$ power steps plus one for $R(\bv^{(k-1)})$), and positive definiteness makes $\lambda_n$ the dominant eigenvalue.
:::

The polynomial form of @def-krylov-subspace explains the size of the improvement. Every vector in $\mathcal{K}_k$ is $p(\bA)\bv_1$ for some $p\in\mathcal{P}_{k-1}$. Expanding $\bv_1=\sum_i c_i\bq_i$ in the eigenvectors of $\bA$ gives
$$
\theta_k^{(k)}=\max_{p\in\mathcal{P}_{k-1}}R(p(\bA)\bv_1)
    =\max_{p\in\mathcal{P}_{k-1}}\frac{\sum_{i=1}^n\lambda_i\,p(\lambda_i)^2c_i^2}{\sum_{i=1}^n p(\lambda_i)^2c_i^2}.
$$
The quotient is close to $\lambda_n$ when $p$ is large at $\lambda_n$ and small on the rest of the spectrum. Power iteration is restricted to $p(t)=t^{k-1}$, which separates $\lambda_n$ from $\lambda_{n-1}$ only by the factor $(\lambda_{n-1}/\lambda_n)^{k-1}$. Lanczos implicitly selects the best polynomial. A shifted **Chebyshev polynomial** $T_m$, defined recursively by $T_0(x)=1$, $T_1(x)=x$, and $T_{m+1}(x)=2xT_m(x)-T_{m-1}(x)$, satisfies $|T_m(x)|\leq 1$ on $[-1,1]$ and grows rapidly as $T_m(x)=\cosh(m\operatorname{arccosh}x)$ for $x\geq 1$ (these properties are proved in [Chebyshev Polynomials and Nodes](interpolation.md#sec-chebyshev-theory)). Mapping $[\lambda_1,\lambda_{n-1}]$ onto $[-1,1]$ yields the following bound.

::: {.remark name="Kaniel–Paige bound"}
Assume $\lambda_n>\lambda_{n-1}>\lambda_1$ and $\bv_1^T\bq_n\neq0$. Let $\phi\in[0,\pi/2)$ be the acute angle between $\bv_1$ and the eigenvector $\bq_n$, let $\gamma=(\lambda_n-\lambda_{n-1})/(\lambda_{n-1}-\lambda_1)$, and let $T_m$ be the $m$th Chebyshev polynomial ($T_m(x)=\cosh(m\operatorname{arccosh}x)$ for $x\geq 1$, [Chebyshev Polynomials and Nodes](interpolation.md#sec-chebyshev-theory)). Then
$$
0\leq\lambda_n-\theta_k^{(k)}\leq(\lambda_n-\lambda_1)\left(\frac{\tan\phi}{T_{k-1}(1+2\gamma)}\right)^2.
$$
A proof is given by Golub and Van Loan [@golubvanloan2013]. Since $T_m(1+2\gamma)$ grows roughly like $(1+2\sqrt{\gamma})^m$ when $\gamma$ is small, the error decreases geometrically at a rate set by the square root of the relative gap. A square root of the same kind appears in the conjugate gradient bound of @thm-cg-convergence-bound. The analogous bound for $\theta_1^{(k)}$ follows by applying the result to $-\bA$. Interior eigenvalues admit weaker bounds and converge more slowly, because no low-degree polynomial can be large at an interior point and small on both sides of it.
:::

::: {.example name="Lanczos and power iteration on a model spectrum"}
Let $\bA=\operatorname{diag}(1,2,\dots,100)$ and $\bv_1=(1,\dots,1)^T/10$. We run Lanczos with full reorthogonalization, so that the computed Ritz values agree with exact arithmetic to rounding level, and compare the error in the largest Ritz value with the error in the power-iteration estimate after the same number of products.

::: center
| $k$ | $\lambda_n-\theta_k^{(k)}$ | $\lambda_n-\lambda^{(k-1)}$ | Kaniel–Paige bound |
|---:|:--:|:--:|:--:|
| 10 | $8.6\times10^{-1}$ | $4.5$ | $9.9\times10^{2}$ |
| 20 | $5.0\times10^{-2}$ | $2.0$ | $1.8\times10^{1}$ |
| 30 | $6.4\times10^{-4}$ | $1.2$ | $3.3\times10^{-1}$ |
| 40 | $7.2\times10^{-7}$ | $8.2\times10^{-1}$ | $5.8\times10^{-3}$ |
:::

The relative gap is $\gamma=1/98$, and the power-iteration ratio is $\lambda_{99}/\lambda_{100}=0.99$. After 40 products the power-iteration estimate still has an absolute error of about $0.82$, whereas the largest Ritz value is correct to about eight significant digits. The bound is valid but conservative at every step. By the symmetry of this spectrum about $50.5$ and of the starting vector, the error in $\theta_1^{(k)}$ is the same as the error in $\theta_k^{(k)}$.

At $k=40$ the residual of @thm-ritz-residual for the largest Ritz pair is $3.7\times10^{-3}$, about four orders of magnitude larger than the eigenvalue error. @prp-symmetric-residual explains the difference: it bounds the distance from the Ritz value to the nearest eigenvalue by the squared residual divided by the distance $\delta$ from the Ritz value to the other eigenvalues. Here $\delta$ is about one, and the bound $1.4\times10^{-5}$ is consistent with the observed error.
:::

::: {.remark name="Lanczos and conjugate gradients"}
The conjugate gradient method of [The Conjugate Gradient Method](conjugate-gradient.md) builds the same Krylov subspace $\mathcal{K}_k(\bA,\br^{(0)})$ for a symmetric positive definite system. Its residuals are multiples of the Lanczos vectors started from $\bv_1=\br^{(0)}/\|\br^{(0)}\|_2$, and its coefficients determine the entries of $\bT_k$. [The Conjugate Gradient Method](conjugate-gradient.md) derives this correspondence and uses it to estimate the extreme eigenvalues during a CG solve.
:::

# Loss of Orthogonality and Ghost Eigenvalues

@thm-lanczos-tridiagonal relies on the exact orthogonality of $\bv_{j+1}$ to $\bv_1,\dots,\bv_{j-2}$. The Lanczos iteration never enforces this orthogonality explicitly, so rounding errors are free to destroy it.

::: {.remark name="Paige’s analysis"}
In floating-point arithmetic, the computed Lanczos vectors gradually lose mutual orthogonality. Paige showed that the loss is not random [@paige1976]. Let $(\theta_i,\tilde{\bu}_i)$ be a Ritz pair computed from $\bT_k$ with unit eigenvector $\bs_i$ ($\bT_k\bs_i=\theta_i\bs_i$, $\tilde{\bu}_i=\bV_k\bs_i$), let $s_{k,i} = \be_k^T\bs_i$ denote the $k$th entry of $\bs_i$, and let $u$ denote the unit roundoff. Paige’s analysis shows that
$$
\beta_k|s_{k,i}|\,|\tilde{\bu}_i^T\bv_{k+1}|\ \text{has a rounding-error scale of order }u\|\bA\|_2.
$$
The first factor $\beta_k|s_{k,i}|$ is the residual norm of @thm-ritz-residual. This relation describes a rounding-level scale rather than an equality or a universal estimate for each run. The new Lanczos vector $\bv_{k+1}$ can therefore acquire an $O(1)$ component along $\tilde{\bu}_i$ precisely as the residual $\beta_k|s_{k,i}|$ shrinks toward $u\|\bA\|_2$, so orthogonality is lost in the directions of converged Ritz vectors. Once orthogonality to a converged Ritz vector is lost, the iteration begins to approximate the same eigenvalue again and produces repeated copies of it, known as **ghost eigenvalues**. The number of such copies and the steps at which they appear depend on rounding and implementation; the computational exercise below asks you to observe their appearance directly.
:::

::: {.remark name="Remedies for ghost eigenvalues"}
Practical implementations use one of three strategies.

1.  **Full reorthogonalization.** We orthogonalize each new vector against all previous Lanczos vectors. This restores the behavior of exact arithmetic at the Arnoldi cost of $O(k^2n)$ operations and $O(kn)$ storage.

2.  **Selective reorthogonalization.** We orthogonalize only against converged Ritz vectors, and only when Paige’s analysis indicates that orthogonality to them has been lost. The cost is proportional to the number of converged Ritz vectors.

3.  **Cullum–Willoughby identification.** We run the iteration without reorthogonalization and discard spurious Ritz values afterward [@cullumwilloughby1985; @golubvanloan2013]: spurious copies appear as eigenvalues of both $\bT_k$ and its trailing $(k-1)\times(k-1)$ principal submatrix (obtained by deleting the first row and column of $\bT_k$), whereas simple converged eigenvalues of $\bA$ do not.
:::

# Further Exercises

::: {.exercise .derive}
For $k \geq 2$, use @thm-courant-fischer and the coordinate identification of @thm-rayleigh-ritz-optimality to show that $\theta_{k-1}^{(k)}=\max_{S}\min_{\bx\in S,\,\bx\neq\bzero}R(\bx)$, where $S$ ranges over two-dimensional subspaces of $\mathcal{K}_k$. Conclude that $\theta_{k-1}^{(k)}\leq\lambda_{n-1}$.
:::

::: {.exercise .derive}
Let $\bA$ be symmetric positive definite and assume $\bv_1^T\bq_n \neq 0$, so the acute angle $\phi\in[0,\pi/2)$ between $\bv_1$ and $\bq_n$ satisfies $\tan\phi<\infty$. Show that the power-iteration estimate satisfies $\lambda_n-\lambda^{(k-1)}\leq(\lambda_n-\lambda_1)\tan^2\phi\,(\lambda_{n-1}/\lambda_n)^{2(k-1)}$. Compare the rate with the Kaniel–Paige bound when $\gamma$ is small.
:::

::: {.exercise .compute}
Implement @def-lanczos-iteration with an option for full reorthogonalization. Reproduce the table in the example above, and plot all Ritz values against $k$ for $k\leq200$ with and without reorthogonalization. Identify the steps at which ghost copies of $\lambda_{100}$ appear, and relate them to the step at which the largest Ritz value converged.
:::

::: {#exr-lanczos-exercises .compute}
Repeat the previous computation with $\bA=\operatorname{diag}(1,2,\dots,99,110)$. Explain, using the polynomial characterization, why the largest Ritz value now converges much faster while the convergence of $\theta_1^{(k)}$ is essentially unchanged.
:::

::: reading
Horn and Johnson are a reference for the matrix structure behind the spectral results [@hornjohnson2012]. The computational treatment in Golub and Van Loan includes symmetric eigensolvers and the SVD [@golubvanloan2013]. The original Lanczos and Golub–Kahan papers show how two algorithms in these chapters first appeared [@lanczos1950; @golubkahan1965].
:::
