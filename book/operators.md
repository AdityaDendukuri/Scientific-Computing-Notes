---
title: 'Linear Operators and the Poisson Equation'
---

To approximate a differential equation numerically, we replace its unknown function by values on a grid. A local difference formula then relates each value to its neighbors and produces a sparse linear system. We derive this system for $-u''=f$ with prescribed endpoint values, then relate its eigenvalues to those of the differential operator.

::: {.example name="Three interior nodes for $-u''=f$"}
Place three equally spaced interior points $x_1=1/4$, $x_2=1/2$, $x_3=3/4$ on $(0,1)$, so the spacing is $h=1/4$, with boundary values $u_0=u(0)=0$ and $u_4=u(1)=0$. Approximating $-u''(x_i)$ by $(-u_{i-1}+2u_i-u_{i+1})/h^2$ at $i=1,2,3$ gives the $3\times 3$ sparse system
$$
16 \begin{pmatrix}
        2 & -1 & 0 \\
        -1 & 2 & -1 \\
        0 & -1 & 2
    \end{pmatrix}
    \begin{pmatrix} u_1 \\ u_2 \\ u_3 \end{pmatrix}
    =
    \begin{pmatrix} f(1/4) \\ f(1/2) \\ f(3/4) \end{pmatrix}.
$$
Because $u_0=u_4=0$, only three unknowns remain. Understanding why this matrix is symmetric positive definite, how its spectrum behaves as $n$ grows, and how the same stencil scales to higher dimensions motivates the general framework below.
:::

The boundary conditions affect both solvability and the spectrum. Keeping them in the derivation will explain why this matrix is positive definite and why its condition number grows when the grid is refined.

# Differential Operators and Discretization

::: {#def-linear-operator name="Linear Operator"}
A map $\mathcal A:X\to Y$ between vector spaces is linear if $\mathcal A(\alpha u+\beta v)=\alpha\mathcal A u+\beta\mathcal A v$ for all $u,v\in X$ and scalars $\alpha,\beta$. Here the vectors may be functions. Differentiation is a linear map from continuously differentiable functions to continuous functions. A matrix is the corresponding construction for finite lists of coordinates.
:::

::: {#def-dirichlet-poisson name="Dirichlet Poisson Problem"}
The one-dimensional Poisson problem with homogeneous Dirichlet boundary data is
$$
-u''(x)=f(x),\qquad 0<x<1,\qquad u(0)=u(1)=0.
$$
The boundary conditions are part of the problem data.
:::

::: {#def-grid-function name="Grid Function"}
For $n$ interior grid points, let $h=1/(n+1)$ and $x_i=ih$, $i=1,\dots,n$. A grid function is the vector
$$
\bu=(u_1,\dots,u_n)^T,\qquad u_i\approx u(x_i).
$$
The boundary values are fixed separately by the boundary conditions.
:::

::: {#def-finite-difference-stencil name="Finite Difference Stencil"}
Approximating $u''(x)$ on a grid with spacing $h$:
$$
u''(x_k) \approx \frac{u(x_{k-1}) - 2u(x_k) + u(x_{k+1})}{h^2}.
$$
For $u\in C^4$, Taylor expansion gives a truncation error bounded by $h^2\|u^{(4)}\|_\infty/12$.
:::

::: {#exr-finite-difference-stencil .derive}
1.  Taylor expand $u(x+h)$ and $u(x-h)$ about $x$.

2.  Add the two expansions.

3.  Solve for $u''(x)$.

4.  Identify the leading error term and prove the $O(h^2)$ claim in @def-finite-difference-stencil.
:::

At an interior node, the difference formula gives $-u_{i-1}+2u_i-u_{i+1}=h^2f(x_i)$. The endpoint values $u_0=u_{n+1}=0$ are known, so only $u_1,\ldots,u_n$ are unknowns. Writing one such equation per interior node gives the matrix below.

::: {.exercise .check}
Starting from the $n=3$ system in the opening example, replace the homogeneous boundary data with $u(0)=\alpha$ and $u(1)=\beta$. Show that the $3\times 3$ coefficient matrix stays the same and determine the exact changes in the first and last entries of the right-hand side.
:::

::: {#def-discrete-laplacian-1d name="1-D Discrete Laplacian"}
Discretizing $-d^2/dx^2$ on $[0,1]$ with $u(0)=u(1)=0$ yields the tridiagonal system $\bT \bu = \boldsymbol{f}$, where $\bu=(u_1,\dots,u_n)^T$, $\boldsymbol{f}=(f(x_1),\dots,f(x_n))^T$, and
$$
\bT = \frac{1}{h^2} \operatorname{tridiag}(-1, 2, -1) \in \fR^{n \times n}.
$$
:::

::: {.remark name="Sparsity"}
Each row of $\bT$ uses only the grid point and its two neighbors. This locality is why finite difference matrices are sparse.
:::

::: {#thm-laplacian-eigenvalues name="Spectrum Convergence"}
The eigenvalues of the 1-D discrete Laplacian $\bT\in\fR^{n\times n}$ in @def-discrete-laplacian-1d are
$$
\lambda_k = \frac{4}{h^2} \sin^2\!\left(\frac{k\pi}{2(n+1)}\right), \qquad k = 1, \dots, n,
$$
with corresponding eigenvectors $(\bv_k)_j = \sin(jk\pi h)$, $j=1,\dots,n$. For each fixed $k$, as $n \to \infty$ (so $h = 1/(n+1) \to 0$), $\lambda_k \to k^2 \pi^2$, which are the eigenvalues of the continuous operator $-d^2/dx^2$ with homogeneous Dirichlet boundary conditions $u(0)=u(1)=0$.
:::

::: proof
Fix $k \in \{1,\dots,n\}$ and set $(\bv_k)_j = \sin(jk\pi h)$ for $j=1,\dots,n$ ($h=1/(n+1)$); the formula automatically satisfies $(\bv_k)_0 = (\bv_k)_{n+1} = 0$, and $\bv_k \neq \bzero$ since $(\bv_k)_1 = \sin(k\pi h) > 0$. Applying row $j$ of $\bT$ and using $\sin(A-B)+\sin(A+B)=2\sin A\cos B$ and $1-\cos\theta = 2\sin^2(\theta/2)$ yields
$$
\begin{align*}
    (\bT\bv_k)_j
    &= \frac{1}{h^2}\bigl(2\sin(jk\pi h) - \sin((j-1)k\pi h) - \sin((j+1)k\pi h)\bigr) \\
    &= \frac{2}{h^2}\bigl(1 - \cos(k\pi h)\bigr)\sin(jk\pi h)
     = \frac{4}{h^2}\sin^2\!\left(\frac{k\pi h}{2}\right)(\bv_k)_j.
\end{align*}
$$
Since $\frac{k\pi h}{2} \in (0,\pi/2)$ strictly increases with $k$, the $n$ eigenvalues $\lambda_1 < \dots < \lambda_n$ are distinct and exhaust $\sigma(\bT)$. For fixed $k$ as $h\to 0$, $\sin(k\pi h/2) = \frac{k\pi h}{2} + O(h^3)$ gives
$$
\lambda_k = \frac{4}{h^2}\left(\frac{k\pi h}{2} + O(h^3)\right)^2 = k^2\pi^2 + O(h^2) \to k^2\pi^2,
$$
matching the continuous Dirichlet eigenvalues of $-d^2/dx^2$ on $(0,1)$.
:::

::: {#exr-laplacian-eigenvalues .check}
Verify @thm-laplacian-eigenvalues directly on the $n=3$ matrix from the opening example by computing $\bT\bv_k$ for $k=1,2,3$ and comparing with $\lambda_k$. Then replace the Dirichlet boundary conditions by homogeneous Neumann conditions $u'(0)=u'(1)=0$ discretized via $u_0=u_1$ and $u_{n+1}=u_n$: show that the constant vector $\mathbf{1}$ lies in the null space of the resulting matrix, so $\lambda=0$ is an eigenvalue.
:::

::: {#thm-poisson-structure name="Discrete Poisson Structure"}
The matrix $\bT$ in @def-discrete-laplacian-1d is sparse, symmetric positive definite, and has 2-norm condition number
$$
\kappa_2(\bT) = \frac{4}{\pi^2 h^2} + O(1) = \Theta(h^{-2}) \qquad \text{as } h \to 0.
$$
:::

::: proofmap
Rewrite $\bu^T\bT\bu$ as squared forward differences for SPD, then bound $\lambda_{\max}/\lambda_{\min}$ via @thm-laplacian-eigenvalues.
:::

::: proof
Sparsity and symmetry are immediate from $\bT = \frac{1}{h^2}\operatorname{tridiag}(-1, 2, -1)$. For any $\bu \in \fR^n$ with $u_0 = u_{n+1} = 0$, regrouping terms (the endpoint squares $u_0^2, u_{n+1}^2$ vanish) gives
$$
\begin{align*}
    \bu^T \bT \bu
    &= \frac{1}{h^2} \sum_{i=1}^n u_i (2u_i - u_{i-1} - u_{i+1})
     = \frac{1}{h^2} \sum_{i=0}^n (u_{i+1} - u_i)^2 \geq 0.
\end{align*}
$$
Equality forces $u_{i+1} = u_i$ for all $i$; since $u_0 = 0$, this gives $\bu = \bzero$, so $\bT$ is SPD.

By @thm-laplacian-eigenvalues (using $n\pi h = \pi - \pi h$, so $\sin(n\pi h/2) = \cos(\pi h/2)$),
$$
\begin{align*}
    \lambda_{\min} &= \lambda_1 = \frac{4}{h^2}\sin^2\!\left(\frac{\pi h}{2}\right) = \pi^2 + O(h^2), \\
    \lambda_{\max} &= \lambda_n = \frac{4}{h^2}\cos^2\!\left(\frac{\pi h}{2}\right) = \frac{4}{h^2} + O(1),
\end{align*}
$$
whence
$$
\kappa_2(\bT) = \frac{\lambda_{\max}}{\lambda_{\min}} = \frac{4/h^2 + O(1)}{\pi^2 + O(h^2)} = \frac{4}{\pi^2 h^2} + O(1) = \Theta(h^{-2}).
$$
:::

::: {#exr-poisson-structure .explore}
Count the nonzero entries of $\bT$. Then replace the Dirichlet boundary conditions by periodic conditions on $n \geq 3$ grid points with spacing $h = 1/n$ and wrap-around conventions $u_0 = u_n$, $u_{n+1} = u_1$, and form the analogous matrix. Find a nonzero vector in its null space. Which step in the positive-definiteness proof of @thm-poisson-structure fails, and what compatibility condition must the right-hand side satisfy?
:::

::: {#def-poisson-2d name="Two-Dimensional Five-Point Discrete Laplacian"}
Discretizing the two-dimensional Poisson equation $-\Delta u = -(u_{xx}+u_{yy}) = f$ on $(0,1)^2$ with homogeneous Dirichlet boundary conditions on an $m \times m$ interior grid of spacing $h = 1/(m+1)$ gives a sparse linear system of size $N = m^2$. Ordering the unknowns $(u_{i,j})_{1\le i,j\le m}$ row by row yields the five-point stencil at each interior node:
$$
\frac{4u_{i,j} - u_{i-1,j} - u_{i+1,j} - u_{i,j-1} - u_{i,j+1}}{h^2} = f(x_i, y_j),
$$
with boundary values set to zero. The resulting $m^2 \times m^2$ matrix has diagonal entries $4h^{-2}$ and up to four off-diagonal entries $-h^{-2}$ per row connecting horizontal and vertical grid neighbors; equivalently, it is the Kronecker sum
$$
\bT_{\mathrm{2D}} = \bT_m \otimes \bI_m + \bI_m \otimes \bT_m \in \fR^{m^2 \times m^2},
$$
where $\bT_m$ is the $m \times m$ 1-D discrete Laplacian of @def-discrete-laplacian-1d. The same nearest-neighbor coupling stencil also governs spatial diffusion between adjacent voxels in reaction–diffusion models.
:::

# Operator Norms and Conditioning

::: {#def-bounded-operator name="Boundedness"}
Let $(X, \|\cdot\|_X)$ and $(Y, \|\cdot\|_Y)$ be normed vector spaces. A linear operator $\mathcal{A}: X \to Y$ is **bounded** if there exists a constant $C < \infty$ such that
$$
\|\mathcal{A}u\|_Y \leq C \|u\|_X \qquad \text{for all } u \in X.
$$
The smallest such constant is the operator norm $\|\mathcal{A}\|_{X \to Y} = \sup_{u \neq 0} \|\mathcal{A}u\|_Y / \|u\|_X$. Every matrix between finite-dimensional spaces is bounded. By contrast, whether a differential operator is bounded depends on the domain and the chosen norms; for example, on functions on $[0,1]$ equipped with the $L^2$ norm $\|u\|_{L^2} = \bigl(\int_0^1 |u(x)|^2\,dx\bigr)^{1/2}$, differentiation amplifies high-frequency oscillations without bound.
:::

::: {.remark name="Asymptotic conditioning vs. unboundedness"}
The condition-number estimate in @thm-poisson-structure uses two separate facts: the smallest eigenvalue approaches the positive constant $\pi^2$, whereas the largest grows like $4h^{-2}$. Thus halving $h$ approximately quadruples the condition number. This is consistent with the unboundedness of the differential operator in the $L^2$ norm, but unboundedness alone is not a proof of the estimate for a discretization.
:::

::: {.remark name="Solver consequence"}
Dense Gaussian elimination ignores sparsity. For Poisson matrices, sparse Cholesky, CG with preconditioning, multigrid, or FFT-based solvers are the natural algorithms, depending on geometry and boundary conditions.
:::

# Further Exercises

::: {.exercise .compute}
Build $\bT$ for $n=50$ and plot its eigenvalues vs. $k^2 \pi^2$ using @thm-laplacian-eigenvalues.
:::

::: {.exercise .check}
Show that $\kappa_2(\bT) \to \infty$ as $n \to \infty$ using @thm-poisson-structure.
:::

::: {.exercise .compute}
Assemble the two-dimensional Poisson matrix $\bT_{\mathrm{2D}}$ of @def-poisson-2d on an $m\times m$ interior grid, with $N=m^2$ unknowns. Compare sparse direct solves under natural and fill-reducing orderings. Relate the factorization times and factor nonzero counts to the estimates in [Symmetric Positive Definite Matrices](positive-definite.md); explain why timings alone cannot prove an asymptotic bound.
:::

::: {.exercise .derive}
Using @def-bounded-operator, prove that the differentiation operator $d/dx$ is unbounded on $(C^1[0,1], \|\cdot\|_{L^2})$ by evaluating $\|u_k'\|_{L^2}/\|u_k\|_{L^2}$ for $u_k(x) = \sin(k\pi x)$.
:::

::: reading
LeVeque develops finite differences with close attention to consistency, stability, and boundary conditions [@leveque2007]. Strang connects the same model problems to broader ideas in applied mathematics and computation [@strang2007].
:::
