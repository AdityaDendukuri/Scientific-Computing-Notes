---
title: 'Jacobi, Gauss–Seidel, and SOR Methods'
---

Each row of a linear system can be solved for its diagonal unknown when that diagonal entry is nonzero. Jacobi uses the old values of every other unknown. Gauss–Seidel uses new values as soon as they are available. Relaxation changes how far each such update is taken. We derive these choices and then determine sufficient conditions for convergence.

For the matrix formulas we use $\bA=\bD-\bL_A-\bU_A$, where $\bD$ is diagonal and $-\bL_A$, $-\bU_A$ are the strictly lower and upper parts of $\bA$. The minus signs are a convention. For example, if $a_{21}=1$, then $(L_A)_{21}=-1$.

# The Jacobi Method

Jacobi uses the diagonal as an easily solved approximation to the matrix. Strict diagonal dominance is a sufficient convergence condition, but is not part of the definition. It computes the $(k+1)$-th estimate of each unknown $x_i$ exclusively from the $k$-th estimates of all other variables.

::: {#def-jacobi-iteration name="Jacobi Iteration"}
Let $\bA \in \fR^{n \times n}$ have nonzero diagonal entries $a_{ii} \neq 0$. The Jacobi method is the stationary iteration of @def-stationary-iteration given by the splitting $\bM = \bD$ and $\mathbf{N} = \bL_A + \bU_A$. In component form, the update is
$$
x_i^{(k+1)} = \frac{1}{a_{ii}} \left( b_i - \sum_{j \neq i} a_{ij} x_j^{(k)} \right), \qquad i = 1, 2, \dots, n.
$$
In matrix notation, the iteration is given by
$$
\bx^{(k+1)} = \bT_J \bx^{(k)} + \bc_J,
$$
where $\bT_J = \bD^{-1}(\bL_A + \bU_A) = \bI - \bD^{-1}\bA$ is the Jacobi iteration matrix and $\bc_J = \bD^{-1}\bb$.
:::

::: {.remark name="Parallel execution and memory"}
Because each component $x_i^{(k+1)}$ depends only on values from the previous iteration vector $\bx^{(k)}$, all $n$ components can be computed concurrently. This fine-grained parallelism makes Jacobi attractive on vector and GPU hardware. However, it requires double buffering in memory to store $\bx^{(k)}$ and $\bx^{(k+1)}$ simultaneously.
:::

# The Gauss–Seidel Method

The Gauss–Seidel method uses updated variable values as soon as they become available within a sweep. This changes the iteration matrix, so its convergence must be examined separately.

::: {#def-gs-iteration name="Gauss–Seidel Iteration"}
Let $\bA \in \fR^{n \times n}$ have nonzero diagonal entries. The Gauss–Seidel method is the stationary iteration of @def-stationary-iteration given by the triangular splitting $\bM = \bD - \bL_A$ and $\mathbf{N} = \bU_A$. In component form, the update is
$$
x_i^{(k+1)} = \frac{1}{a_{ii}} \left( b_i - \sum_{j < i} a_{ij} x_j^{(k+1)} - \sum_{j > i} a_{ij} x_j^{(k)} \right), \qquad i = 1, 2, \dots, n.
$$
In matrix notation, the iteration is given by
$$
(\bD - \bL_A) \bx^{(k+1)} = \bU_A \bx^{(k)} + \bb \iff \bx^{(k+1)} = \bT_{GS} \bx^{(k)} + \bc_{GS},
$$
where $\bT_{GS} = (\bD - \bL_A)^{-1}\bU_A$ is the Gauss–Seidel iteration matrix and $\bc_{GS} = (\bD - \bL_A)^{-1}\bb$.
:::

::: {.exercise .check}
Compute the Jacobi and Gauss–Seidel iteration matrices for $\bA = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$. Find their spectral radii and verify that $\rho(\bT_{GS}) = \rho(\bT_J)^2$.
:::

::: {.remark name="Sequential dependencies and in-place updates"}
Because the calculation of $x_i^{(k+1)}$ requires the newly computed values $x_1^{(k+1)}, \dots, x_{i-1}^{(k+1)}$, the standard Gauss–Seidel sweep is inherently sequential. However, it permits in-place updates, in which new values immediately overwrite old values in a single vector. For the standard Poisson problem in the natural ordering, the Gauss–Seidel spectral radius is the square of the Jacobi spectral radius. Such a comparison needs structure and does not hold for arbitrary matrices.
:::

::: {.example name="Comparison of one Jacobi and Gauss–Seidel step"}
Consider the linear system
$$
\begin{pmatrix} 4 & 1 & 0 \\ 1 & 4 & 1 \\ 0 & 1 & 4 \end{pmatrix}
    \begin{pmatrix} x_1 \\ x_2 \\ x_3 \end{pmatrix}
    =
    \begin{pmatrix} 5 \\ 6 \\ 5 \end{pmatrix},
$$
whose exact solution is $\bx^* = (1, 1, 1)^T$. Let the initial guess be $\bx^{(0)} = (0, 0, 0)^T$.

- **Jacobi Step:**
  $$
  \begin{align*}
          x_1^{(1)} &= \frac{1}{4}(5 - 0 - 0) = 1.25, \\
          x_2^{(1)} &= \frac{1}{4}(6 - 0 - 0) = 1.50, \\
          x_3^{(1)} &= \frac{1}{4}(5 - 0 - 0) = 1.25, \qquad \implies \bx_J^{(1)} = \begin{pmatrix} 1.25 \\ 1.50 \\ 1.25 \end{pmatrix}.
      \end{align*}
  $$

- **Gauss–Seidel Step:**
  $$
  \begin{align*}
          x_1^{(1)} &= \frac{1}{4}(5 - 0 - 0) = 1.25, \\
          x_2^{(1)} &= \frac{1}{4}(6 - (1.25) - 0) = \frac{4.75}{4} = 1.1875, \\
          x_3^{(1)} &= \frac{1}{4}(5 - (1.1875) - 0) = \frac{3.8125}{4} \approx 0.9531, \qquad \implies \bx_{GS}^{(1)} \approx \begin{pmatrix} 1.2500 \\ 1.1875 \\ 0.9531 \end{pmatrix}.
      \end{align*}
  $$

The Gauss–Seidel iterate is closer to the true solution $(1, 1, 1)^T$ because the update for $x_2$ immediately used the new value of $x_1$, and the update for $x_3$ used the new value of $x_2$.
:::

# Convergence Theorems

::: {#thm-diag-dom-convergence name="Convergence Under Strict Diagonal Dominance"}
A matrix $\bA \in \fR^{n \times n}$ is strictly diagonally dominant if
$$
|a_{ii}| > \sum_{j \neq i} |a_{ij}| \qquad \text{for all } i = 1, 2, \dots, n.
$$
If $\bA$ is strictly diagonally dominant, then both the Jacobi iteration and the Gauss–Seidel iteration converge for any initial guess $\bx^{(0)} \in \fR^n$.
:::

::: proofmap
Invoke @thm-iteration-convergence using $\|\bT_J\|_\infty < 1$ for Jacobi and a maximal-entry eigenvector contradiction for Gauss–Seidel.
:::

::: proof
Strict diagonal dominance implies $|a_{ii}| > 0$ for all $i$, so $\bD$ and $\bD - \bL_A$ are nonsingular.

*Jacobi:* Since $(\bT_J)_{ij} = -a_{ij}/a_{ii}$ for $i \neq j$ and $0$ for $i = j$, strict diagonal dominance gives
$$
\|\bT_J\|_\infty = \max_{1 \leq i \leq n} \sum_{j \neq i} \frac{|a_{ij}|}{|a_{ii}|} < 1.
$$
For any eigenpair $(\lambda, \bv)$ ($\bv \neq \bzero$), $|\lambda|\|\bv\|_\infty = \|\bT_J\bv\|_\infty \leq \|\bT_J\|_\infty \|\bv\|_\infty$, so $\rho(\bT_J) \leq \|\bT_J\|_\infty < 1$, and @thm-iteration-convergence yields convergence (and nonsingularity of $\bA$).

*Gauss–Seidel:* Let $\bT_{GS}\bv = \lambda\bv$ with $\bv \neq \bzero$, normalized so $\|\bv\|_\infty = |v_p| = 1$. Row $p$ of $\bU_A\bv = \lambda(\bD - \bL_A)\bv$ reads
$$
-\sum_{j > p} a_{pj} v_j = \lambda a_{pp} v_p + \lambda \sum_{j < p} a_{pj} v_j,
$$
so the triangle inequality and $|v_j| \leq 1$ give $|\lambda||a_{pp}| \leq \sum_{j > p} |a_{pj}| + |\lambda|\sum_{j < p} |a_{pj}|$. If $|\lambda| \geq 1$, dividing by $|\lambda|$ yields
$$
|a_{pp}| \leq \frac{1}{|\lambda|} \sum_{j > p} |a_{pj}| + \sum_{j < p} |a_{pj}| \leq \sum_{j \neq p} |a_{pj}|,
$$
contradicting strict diagonal dominance. Hence $\rho(\bT_{GS}) < 1$, and @thm-iteration-convergence applies.
:::

::: {#thm-spd-gs-convergence name="Convergence of Gauss–Seidel for Symmetric Positive Definite Systems"}
If $\bA \in \fR^{n \times n}$ is symmetric positive definite, then the Gauss–Seidel method converges for every initial vector $\bx^{(0)} \in \fR^n$. The Jacobi method, however, is not guaranteed to converge for arbitrary SPD matrices.
:::

::: proof
Set $\phi(\bx) = \tfrac12\bx^T\bA\bx - \bb^T\bx$. Since $\bA^T = \bA$ and $\bA\bx^* = \bb$,
$$
\phi(\bx^* + \be) - \phi(\bx^*) = \be^T(\bA\bx^* - \bb) + \tfrac12\be^T\bA\be = \tfrac12\|\be\|_{\bA}^2.
$$
Before updating coordinate $i$ of the current iterate $\by$, let $r_i = b_i - (\bA\by)_i$. Since $a_{ii} = \be_i^T\bA\be_i > 0$, shifting coordinate $i$ by $d$ gives
$$
\phi(\by + d\be_i) - \phi(\by) = -d r_i + \tfrac12 a_{ii} d^2 = \tfrac12 a_{ii}(d - r_i/a_{ii})^2 - \frac{r_i^2}{2a_{ii}}.
$$
Gauss–Seidel chooses the unique minimizer $d = r_i/a_{ii}$, reducing $\phi$ by $\tfrac12 a_{ii} d^2 \geq 0$. Summing over a sweep reduces $\phi$ strictly unless every $d = 0$, in which case $\by$ never changes, every $r_i = 0$, and $\by = \bx^*$.

Thus $\|\bT_{GS}\be\|_{\bA} < \|\be\|_{\bA}$ for every $\be \neq \bzero$. By continuity on the compact sphere $\{\be : \|\be\|_{\bA} = 1\}$, $q = \max_{\|\be\|_{\bA}=1} \|\bT_{GS}\be\|_{\bA} < 1$, so homogeneity yields $\|\be^{(k)}\|_{\bA} \leq q^k \|\be^{(0)}\|_{\bA} \to 0$.

For Jacobi, take the SPD matrix $\bA = \tfrac14\bI + \tfrac34\mathbf{1}\mathbf{1}^T \in \fR^{3 \times 3}$, with eigenvalues $1/4$ (on $\mathbf{1}^\perp$) and $5/2$ (on $\mathbf{1}$). Since $\bD = \bI$, $\bT_J = \bI - \bA$ has eigenvalue $-3/2$ on $\mathbf{1}$, so $\rho(\bT_J) = 3/2 > 1$ and Jacobi diverges by @thm-iteration-convergence (see @saad2003).
:::

::: {.exercise .explore}
Consider the $3\times 3$ family $\bA(\alpha) = (1-\alpha)\bI + \alpha\mathbf{1}\mathbf{1}^T$ for $\alpha \in (0, 1)$, which includes the counterexample $\alpha=3/4$ in the proof of @thm-spd-gs-convergence. Show that $\bA(\alpha)$ is SPD for all $\alpha \in (0,1)$, find the exact range of $\alpha$ for which Jacobi converges, and compute $\rho(\bT_{GS})$ at $\alpha = 3/4$ to confirm Gauss–Seidel convergence.
:::

# Successive Over-Relaxation (SOR)

In an SOR sweep, compute the value proposed by a Gauss–Seidel coordinate update and take a fraction $\omega$ of the change. Values $0<\omega<1$ shorten the change. Values $\omega>1$ extend it. This can accelerate convergence for a suitable matrix and parameter, but can also cause divergence.

::: {#def-sor name="Successive Over-Relaxation Scheme"}
Let $\bA \in \fR^{n \times n}$ have nonzero diagonal entries and let $\omega > 0$ be a relaxation parameter. The SOR method is the stationary iteration of @def-stationary-iteration given by the splitting $\bM_\omega = \frac{1}{\omega}\bD - \bL_A$ and $\mathbf{N}_\omega = \left( \frac{1}{\omega} - 1 \right)\bD + \bU_A$. In component form, the update is
$$
x_i^{(k+1)} = (1 - \omega) x_i^{(k)} + \frac{\omega}{a_{ii}} \left( b_i - \sum_{j < i} a_{ij} x_j^{(k+1)} - \sum_{j > i} a_{ij} x_j^{(k)} \right).
$$
Its iteration matrix is
$$
\bT_\omega = (\bD - \omega \bL_A)^{-1} \left( (1 - \omega)\bD + \omega \bU_A \right).
$$
:::

::: {#lem-kahan-sor name="Kahan’s Necessary Condition for SOR"}
For any matrix $\bA \in \fR^{n \times n}$ with nonzero diagonal entries and any $\omega \in \fR$, the SOR iteration matrix $\bT_\omega$ satisfies
$$
\rho(\bT_\omega) \geq |\omega - 1|.
$$
Consequently, by @thm-iteration-convergence, SOR can converge for all initial guesses only if $0 < \omega < 2$.
:::

::: proof
Since $\bD - \omega\bL_A$ is lower triangular with diagonal $\bD$ and $(1-\omega)\bD + \omega\bU_A$ is upper triangular with diagonal $(1-\omega)\bD$,
$$
|\omega - 1|^n = \left|\frac{\det\bigl((1-\omega)\bD + \omega\bU_A\bigr)}{\det(\bD - \omega\bL_A)}\right| = |\det(\bT_\omega)| = \prod_{i=1}^n |\lambda_i| \leq \rho(\bT_\omega)^n.
$$
Taking $n$-th roots yields $\rho(\bT_\omega) \geq |\omega - 1|$ [@saad2003]; thus $\rho(\bT_\omega) < 1$ requires $0 < \omega < 2$.
:::

::: {.exercise .check}
For $\bA = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$, form the SOR iteration matrix $\bT_\omega$ explicitly and compute $\rho(\bT_\omega)$ at $\omega \in \{1/2, 1, 3/2, 2\}$. Verify Kahan’s bound $\rho(\bT_\omega) \geq |\omega - 1|$ (@lem-kahan-sor) at each value and check where equality is attained.
:::

::: {#thm-sor-optimal name="Ostrowski–Reich Theorem and the Optimal Parameter"}
If $\bA$ is symmetric positive definite, then the SOR iteration converges for every $\bx^{(0)} \in \fR^n$ if and only if the relaxation parameter satisfies
$$
0 < \omega < 2.
$$
For the one-dimensional Dirichlet Poisson matrix in its natural ordering, with Jacobi spectral radius $\rho(\bT_J)=\cos(\pi h)<1$, the optimal relaxation parameter that minimizes $\rho(\bT_\omega)$ is
$$
\omega^* = \frac{2}{1 + \sqrt{1 - \rho(\bT_J)^2}}.
$$
With this optimal choice, the spectral radius satisfies $\rho(\bT_{\omega^*}) = \omega^* - 1$.
:::

::: proofmap
Necessity follows from @lem-kahan-sor; sufficiency pairs the relaxed coordinate energy decrease with the unit-sphere compactness of @thm-spd-gs-convergence.
:::

::: proof
Necessity ($0 < \omega < 2$) follows immediately from @lem-kahan-sor. For sufficiency, let $0 < \omega < 2$ and $\phi(\bx) = \tfrac12\bx^T\bA\bx - \bb^T\bx$. With residual $r_i = b_i - (\bA\by)_i$ before updating coordinate $i$, SOR steps by $d_i = \omega r_i / a_{ii}$ (so $r_i = a_{ii} d_i / \omega$), giving
$$
\phi(\by) - \phi(\by + d_i\be_i)
    = r_i d_i - \tfrac12 a_{ii} d_i^2
    = \frac{a_{ii}(2 - \omega)}{2\omega} d_i^2.
$$
Because $a_{ii} > 0$ and $0 < \omega < 2$, the prefactor is positive. Summing over a sweep strictly reduces $\phi$ unless every $d_i = 0$, i.e., every $r_i = 0$ and $\by = \bx^*$. By the energy identity and unit-sphere compactness from @thm-spd-gs-convergence, $q = \max_{\|\be\|_{\bA}=1}\|\bT_\omega\be\|_{\bA} < 1$, so $\|\be^{(k)}\|_{\bA} \leq q^k\|\be^{(0)}\|_{\bA} \to 0$.

The optimal-parameter formula for 1-D Dirichlet Poisson is stated without proof; see @saad2003.
:::

::: {.remark name="Acceleration for discrete Poisson equations"}
For the 1D discrete Laplacian on a grid with spacing $h$, the Jacobi spectral radius is $\rho(\bT_J) = \cos(\pi h) \approx 1 - \frac{1}{2}\pi^2 h^2$. Consequently, Jacobi and Gauss–Seidel require $O(h^{-2}) = O(n^2)$ iterations to converge. With optimal SOR, $\omega^* \approx 2 - 2\pi h$, yielding $\rho(\bT_{\omega^*}) \approx 1 - 2\pi h$. This reduces the required iteration count to $O(h^{-1}) = O(n)$, providing an order-of-magnitude computational speedup.
:::

# Further Exercises

::: {.exercise .check}
Let $\bA = \begin{pmatrix} 1 & 2 \\ 2 & 1 \end{pmatrix}$. Show that $\bA$ is symmetric but indefinite, and prove that both Jacobi and Gauss–Seidel diverge.
:::

::: {#exr-jacobi-gs-exercises .compute}
Write a Julia program to solve the 1D discrete Poisson equation with $n=50$ grid points using Jacobi, Gauss–Seidel, and optimal SOR. Plot the residual norm versus iteration number on a semilogarithmic scale.
:::
