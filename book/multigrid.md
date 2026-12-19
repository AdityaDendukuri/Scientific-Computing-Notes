---
title: 'Multigrid Methods'
---

A local iteration can quickly remove oscillations from an error while barely changing a smooth error. A coarse grid represents that smooth part with fewer unknowns. Multigrid combines the inexpensive local updates with corrections computed on successively coarser grids. We first analyze the updates, then derive the equation that the coarse correction must solve.

# Oscillating Error and the Smoothing Property

Weighted Jacobi and Gauss–Seidel converge slowly as stand-alone solvers because smooth error components decay slowly. Their value as smoothers is that they reduce oscillatory error in a few sweeps. Unweighted Jacobi has a high-frequency exception, derived below. A Fourier analysis of the error makes this asymmetry precise, and multigrid is built on it. The smoother removes the oscillatory error components, and the remaining smooth error is passed to a coarser grid, where it becomes oscillatory and cheap to resolve.

**Frequency-Dependent Error Decay in Jacobi Iteration** Throughout this section we work with the $h^2$-scaled 1D Dirichlet Poisson matrix $\bA = \operatorname{tridiag}(-1, 2, -1) \in \fR^{n \times n}$ with boundary values $x_0 = x_{n+1} = 0$. The Jacobi update (@def-jacobi-iteration) reads
$$
x_i^{(k+1)} = \tfrac{1}{2}\bigl(x_{i-1}^{(k)} + x_{i+1}^{(k)}\bigr) + \tfrac{1}{2}b_i, \qquad i = 1, \dots, n.
$$
Each new value is the *average of its two neighbors* plus a source term. Consider two extreme error profiles at some iteration:

- *Oscillatory error*: neighboring values often have opposite signs, so averaging damps many high-frequency modes rapidly. The exact alternating mode is an exception for unweighted Jacobi: its sign flips without shrinking. Weighted Jacobi or Gauss–Seidel supplies the smoothing used in multigrid.

- *Smooth error* ($e_i \propto \sin(ij\pi h)$ for small mode index $j$): neighbors of node $i$ carry nearly the same value as $e_i$ itself, so their average barely moves things. The error barely changes per sweep.

Jacobi acts as a local *averaging filter* that pulls each value toward the mean of its neighbors. Oscillations cancel in that average, whereas smooth trends do not. Starting from a random initial guess, the error spans all frequencies. With weighted Jacobi or Gauss–Seidel, the oscillatory error is reduced first. The remaining smooth error motivates a correction on a coarser grid. Error and residual have different spectral weights, so both should be interpreted through the operator.

::: {#def-mg-fourier-modes name="Fourier Modes on a Uniform Grid"}
Consider the 1D model problem with the $n \times n$ tridiagonal matrix $\bA = \operatorname{tridiag}(-1, 2, -1)$ (the 1-D discrete Laplacian of @def-discrete-laplacian-1d scaled by $h^2$). Let $h = 1/(n+1)$. For the nested grids below take $n=2m+1$. By @thm-laplacian-eigenvalues, the *Fourier modes* are the vectors
$$
\phi^{(k)}_j = \sin(kj\pi h), \quad j = 1,\ldots,n, \quad k = 1,\ldots,n.
$$
These form an orthogonal basis for $\fR^n$ (as eigenvectors of symmetric $\bA$ with distinct eigenvalues) and diagonalize $\bA$:
$$
\bA\phi^{(k)} = \lambda_k\,\phi^{(k)}, \qquad \lambda_k = 2 - 2\cos(k\pi h) = 4\sin^2\!\Bigl(\frac{k\pi h}{2}\Bigr).
$$
Small $k$ yields long-wavelength (smooth) modes, while large $k$ yields short-wavelength (oscillatory) modes.
:::

::: {#thm-mg-jacobi-eigenvalues name="Eigenvalues of the Jacobi Iteration Matrix"}
For the 1D model problem, the Jacobi iteration matrix $\bT_J = \bI - \tfrac{1}{2}\bA$ has eigenvalues
$$
\mu_k = \cos(k\pi h), \quad k = 1, \ldots, n,
$$
with eigenvectors $\phi^{(k)}$ from @def-mg-fourier-modes. After $\nu$ Jacobi sweeps, mode $k$ of the error is scaled by $\mu_k^\nu = \cos^\nu(k\pi h)$.
:::

::: proof
Since $\bD = 2\bI$ and $\bA\phi^{(k)} = \lambda_k\phi^{(k)}$ with $\lambda_k = 2 - 2\cos(k\pi h)$,
$$
\bT_J\phi^{(k)}
    = \left(\bI - \tfrac{1}{2}\bA\right)\phi^{(k)}
    = \left(1 - \frac{\lambda_k}{2}\right)\phi^{(k)}
    = \cos(k\pi h)\,\phi^{(k)}.
$$
Expanding $\be^{(0)} = \sum_{k=1}^n c_k\phi^{(k)}$, linearity gives $\be^{(\nu)} = \bT_J^\nu\be^{(0)} = \sum_{k=1}^n c_k\mu_k^\nu\phi^{(k)}$.
:::

::: {.exercise .compute name="Observing oscillating error"}
Set $n = 63$, $\bb = \bzero$, and $\bx^* = \bzero$, so the error equals the iterate exactly. Run Jacobi and Gauss–Seidel from the same random initial vector $\bx^{(0)} \sim \mathcal{N}(0, \bI)$.

1.  Plot the error profile $\be^{(k)} = \bx^{(k)}$ at iterations $k = 0, 1, 3, 10, 20$. Describe how the spectral composition of the error changes. Observe the behavior of the high-frequency components.

2.  Decompose $\be^{(k)}$ into Fourier mode amplitudes $\hat{e}_j^{(k)} = \langle \be^{(k)}, \phi^{(j)}\rangle / \|\phi^{(j)}\|_2^2$ (@def-mg-fourier-modes) and plot $|\hat{e}_j^{(k)}|$ vs. $j$ at the same iterations. Which modes decay fast, which persist?

3.  Using $\mu_j = \cos(j\pi h)$ from @thm-mg-jacobi-eigenvalues, predict the amplitude of mode $j$ after $k$ Jacobi sweeps as a function of $|\hat{e}_j^{(0)}|$. Does your plot match the prediction?

4.  After 20 sweeps, what does the remaining error look like? Argue, using the eigenvalue formula, why no fine-grid iteration alone can efficiently eliminate it, motivating a coarse-grid correction.
:::

::: {#def-mg-frequency-modes name="Low- and High-Frequency Modes"}
With respect to a grid of mesh size $h = 1/(n+1)$, partition the $n$ Fourier modes of @def-mg-fourier-modes by frequency:

- *Low-frequency (smooth) modes*: $k = 1, \ldots, \lfloor n/2 \rfloor$, where $k\pi h \in (0, \pi/2)$. These satisfy $\mu_k = \cos(k\pi h) \in (0,1)$, and for small $k$, $\mu_k \approx 1 - (k\pi h)^2/2 \approx 1$, so these modes decay slowly.

- *High-frequency (oscillatory) modes*: $k = \lfloor n/2 \rfloor + 1, \ldots, n$, where $k\pi h \in [\pi/2, \pi)$.
:::

::: {.remark name="High-frequency oscillation of unweighted Jacobi"}
Standard Jacobi ($\omega = 1$) is a poor smoother, because the highest-frequency mode ($k = n$) satisfies $\mu_n = \cos(n\pi h) = \cos(\pi n/(n+1)) \approx -1$, so the iterate oscillates in sign rather than decaying. *Weighted (damped) Jacobi* with $\omega = 2/3$ fixes this by controlling the entire high-frequency band.
:::

::: {#def-mg-weighted-jacobi name="Weighted Jacobi Iteration"}
The *weighted Jacobi* method introduces a damping parameter $\omega \in (0,1)$:
$$
\bx^{(k+1)} = \bx^{(k)} + \omega\bD^{-1}\bigl(\bb - \bA\bx^{(k)}\bigr),
$$
with iteration matrix $\bT_\omega = \bI - \omega\bD^{-1}\bA$ and eigenvalues
$$
\mu_k(\omega) = 1 - \omega(1 - \cos(k\pi h)).
$$
The standard multigrid choice is $\omega = 2/3$.
:::

::: {#thm-mg-smoothing name="Smoothing Property of Weighted Jacobi"}
For the 1D model problem with $\omega = 2/3$, the *smoothing factor* over the high-frequency modes of @def-mg-frequency-modes satisfies
$$
\bar{\mu} = \max_{\lfloor n/2\rfloor < k \leq n}\,|\mu_k(2/3)| \leq \frac{1}{3}.
$$
That is, every high-frequency component of the error is reduced to at most $1/3$ of its amplitude in a single weighted Jacobi step.
:::

::: proof
With $\bD = 2\bI$ and $\lambda_k = 2 - 2\cos(k\pi h)$, the eigenvalues of $\bT_\omega = \bI - \omega\bD^{-1}\bA$ are
$$
\mu_k(\omega) = 1 - \tfrac{\omega}{2}\bigl(2 - 2\cos(k\pi h)\bigr) = 1 - \omega + \omega\cos(k\pi h).
$$
At $\omega = 2/3$, high-frequency indices ($k > \lfloor n/2 \rfloor$) satisfy $k\pi h \in [\pi/2, \pi)$, so $-1 < \cos(k\pi h) \leq 0$ and hence
$$
-\tfrac{1}{3} < \mu_k(2/3) = \tfrac{1}{3} + \tfrac{2}{3}\cos(k\pi h) \leq \tfrac{1}{3},
    \qquad |\mu_k(2/3)| \leq \tfrac{1}{3}.
$$
Orthogonality of the sine modes gives the same contraction factor $1/3$ per sweep on the high-frequency subspace.
:::

::: {.remark name="Multi-sweep damping and residual smoothness"}
After $\nu$ weighted Jacobi sweeps, every high-frequency error component is reduced to at most $(1/3)^\nu$ of its amplitude. The remaining error is dominated by *smooth* modes, which are nearly constant on the scale of $h$. This smooth, slowly-varying error is the target of the coarse-grid correction in multigrid.
:::

::: example
**Eigenvalue spectrum of $\bT_{2/3}$ for $n = 15$, $h = 1/16$.**

The eigenvalues $\mu_k = 1 - \tfrac{2}{3}(1 - \cos(k\pi/16))$ for selected $k$:

- $k = 1$ (smoothest): $\mu_1 \approx 0.987$ (minimal decay per sweep).

- $k = 4$: $\mu_4 = 1 - \tfrac{2}{3}(1 - \cos(\pi/4)) \approx 0.805$ (slow decay).

- $k = 8$: $\mu_8 = 1 - \tfrac{2}{3}(1 - \cos(\pi/2)) = 1/3 \approx 0.333$.

- $k = 12$: $\mu_{12} = 1 - \tfrac{2}{3}(1 - \cos(3\pi/4)) \approx -0.138$ (rapid decay).

- $k = 15$ (most oscillatory): $\mu_{15} \approx -0.321$ (magnitude bounded by $1/3$).

Modes $k \geq 8$ all satisfy $|\mu_k| \leq 1/3$, confirming the smoothing property. Modes $k \leq 7$ range from $0.46$ to $0.99$ and are weakly damped by the smoother.
:::

# The Two-Grid Correction Scheme

A smooth error on a fine grid of mesh size $h$ looks *oscillatory* on a coarser grid of mesh size $2h$. More precisely, the smooth fine-grid modes ($k < n/2$) oscillate at wavelength $> 4h$ (more than two coarse-grid spacings $2h$) and are well-represented on the coarse grid. Once the high-frequency components have been attenuated by the smoother, the remaining error lives in a low-dimensional smooth subspace that a direct solve on a coarse grid of size $n/2$ can eliminate efficiently.

::: {#def-mg-prolongation name="Prolongation Operator"}
The *prolongation* (or interpolation) operator $\bP: \fR^{m} \to \fR^{n}$ (where $m = (n-1)/2$ for grids satisfying $n = 2m+1$) transfers a coarse-grid vector to the fine grid by *linear interpolation*. For a coarse-grid vector $\bv \in \fR^m$, the fine-grid vector $\bP\bv \in \fR^n$ is defined by
$$
(\bP\bv)_{2j} = v_j, \qquad (\bP\bv)_{2j-1} = \tfrac{1}{2}(v_{j-1} + v_j), \quad j = 1, \ldots, m,
$$
with boundary conventions $v_0 = v_{m+1} = 0$ and the final midpoint value $(\bP\bv)_{2m+1}=v_m/2$. In matrix form, $\bP$ is $n \times m$ with entries $1$ at coarse-grid points and $\tfrac{1}{2}$ weights at fine-grid midpoints.
:::

::: {#def-mg-restriction name="Restriction Operator"}
The *restriction* operator $\bR: \fR^{n} \to \fR^{m}$ transfers a fine-grid vector to the coarse grid. The standard *full-weighting restriction* averages each coarse point with its fine-grid neighbors:
$$
(\bR\bw)_j = \tfrac{1}{4}w_{2j-1} + \tfrac{1}{2}w_{2j} + \tfrac{1}{4}w_{2j+1}, \quad j = 1, \ldots, m.
$$
In matrix form, $\bR = \tfrac{1}{2}\bP^T$. This choice ensures that the Galerkin coarse-grid operator $\bA_c = \bR\bA\bP$ is SPD whenever $\bA$ is SPD.
:::

::: {.remark name="Variational principle and Galerkin scaling"}
The relationship $\bR = \tfrac{1}{2}\bP^T$ is called the *variational principle* and preserves symmetry and positive definiteness of $\bA_c$, since $\bP$ has full column rank. Accuracy of the coarse space requires a separate approximation argument. For the physical scaling $\bA=h^{-2}\operatorname{tridiag}(-1,2,-1)$, $\bA_c$ is the natural $2h$ finite-difference matrix. If the factor $h^{-2}$ is omitted on the fine grid, the inherited coarse matrix is $\tfrac14\operatorname{tridiag}(-1,2,-1)$. This special property simplifies analysis but does not hold in general for variable-coefficient or higher-dimensional problems.
:::

Let $\boldsymbol\epsilon=\bx^*-\tilde{\bx}$ be the correction we would like to make. Although it is unknown, its equation is known: $\bA\boldsymbol\epsilon=\br$. Approximate the correction by a prolongated coarse vector $\bP\be_c$, and require the restricted residual of this equation to vanish. This gives
$$
\bR(\br-\bA\bP\be_c)=\bzero,
 \qquad (\bR\bA\bP)\be_c=\bR\br.
$$
This derives both the coarse matrix and its right-hand side. We transfer the residual because it supplies an equation for the unknown error.

::: {#def-mg-two-grid name="Two-Grid Correction Scheme"}
Given $\bA\bx = \bb$ on the fine grid, one step of the *two-grid (TG) method* from an iterate $\bx^{(0)}$ is:

1.  **Pre-smoothing:** Apply $\nu_1 \geq 0$ smoother steps to get $\tilde{\bx}$.

2.  **Residual:** Compute $\br = \bb - \bA\tilde{\bx}$.

3.  **Restrict:** Form the coarse residual $\br_c = \bR\br \in \fR^m$.

4.  **Coarse solve:** Solve $\bA_c\be_c = \br_c$ exactly for $\be_c \in \fR^m$.

5.  **Prolong and correct:** Set $\hat{\bx} = \tilde{\bx} + \bP\be_c$.

6.  **Post-smoothing:** Apply $\nu_2 \geq 0$ smoother steps to $\hat{\bx}$ to get $\bx^{(1)}$.

The coarse-grid system $\bA_c\be_c = \br_c$ solves the *residual equation*: if $\bx^* - \tilde{\bx}$ is smooth and lies in the range of $\bP$, this recovers the error exactly.
:::

::: {#thm-mg-ideal-cgc name="Ideal Coarse-Grid Correction"}
Assume $\bA_c = \bR\bA\bP$ is nonsingular. If the error $\boldsymbol{\epsilon} = \bx^* - \tilde{\bx}$ lies in the range of $\bP$ (i.e., $\boldsymbol{\epsilon} = \bP\boldsymbol{\delta}$ for some $\boldsymbol{\delta} \in \fR^m$), then the two-grid correction of @def-mg-two-grid recovers the exact solution: $\hat{\bx} = \bx^*$.
:::

::: proof
Since $\bA\bx^* = \bb$ and $\bx^* - \tilde{\bx} = \bP\boldsymbol\delta$, the fine and restricted residuals satisfy
$$
\br = \bb - \bA\tilde{\bx} = \bA\bP\boldsymbol\delta, \qquad
    \br_c = \bR\br = \bR\bA\bP\boldsymbol\delta = \bA_c\boldsymbol\delta.
$$
Because $\bA_c$ is nonsingular, the unique solution of $\bA_c\be_c = \br_c$ is $\be_c = \boldsymbol\delta$, whence $\hat{\bx} = \tilde{\bx} + \bP\be_c = \tilde{\bx} + \bP\boldsymbol\delta = \bx^*$ [@briggshensonmccormick2000].
:::

::: {.exercise .check}
Take $n=7$, $\bA=\operatorname{tridiag}(-1,2,-1)$, $\bb=\mathbf1$, and $\bx^{(0)}=\bzero$. Write out $\bP$ and $\bR$ from @def-mg-prolongation and @def-mg-restriction, and compute $\bA_c=\bR\bA\bP$. Compare the true residual norms after four weighted Jacobi sweeps and after a two-grid step with two pre- and two post-sweeps. Count the coarse solve as well as the smoothing work. Does a lower residual alone establish a lower total cost?
:::

# The Multigrid V-Cycle

The two-grid method replaces the fine-grid iteration matrix with one that damps all error components, at the cost of an exact coarse-grid solve. For large problems the coarse grid may itself be large. Multigrid applies the idea recursively. Instead of solving the coarse-grid problem exactly, it applies the two-grid scheme again at the coarser level, and so on, until the coarsest grid is trivially small (a single unknown). This gives the *V-cycle*.

::: {#def-mg-hierarchy name="Multigrid Grid Hierarchy"}
For $n = 2^L - 1$, define $L$ nested grids with mesh sizes $h_\ell = 2^{-\ell}$, giving $n_\ell = 2^\ell - 1$ interior points at level $\ell = 1, \ldots, L$. The finest grid is $\ell = L$ (mesh size $h$) and the coarsest is $\ell = 1$ (a single point). At each level $\ell$ we have a system matrix $\bA_\ell$ (built via Galerkin: $\bA_{\ell-1} = \bR_\ell\bA_\ell\bP_\ell$), restriction $\bR_\ell: \fR^{n_\ell} \to \fR^{n_{\ell-1}}$, and prolongation $\bP_\ell: \fR^{n_{\ell-1}} \to \fR^{n_\ell}$.
:::

::: {#def-mg-vcycle name="Multigrid V-Cycle"}
$\mathtt{MG}(\ell,\, \bx,\, \bb)$: one multigrid V-cycle at level $\ell$, returning an improved approximation to $\bA_\ell\bx = \bb$:

1.  **Base case** ($\ell = 1$): return $\bA_1^{-1}\bb$ (exact solve on a $1 \times 1$ system).

2.  **Pre-smoothing:** $\bx \leftarrow S_\ell^{\nu_1}(\bx,\,\bb)$ ($\nu_1$ steps of the smoother at level $\ell$).

3.  **Restrict residual:** $\br_{\ell-1} \leftarrow \bR_\ell(\bb - \bA_\ell\bx)$.

4.  **Coarse-grid correction:** $\be_{\ell-1} \leftarrow \mathtt{MG}(\ell-1,\,\bzero,\,\br_{\ell-1})$.

5.  **Correct:** $\bx \leftarrow \bx + \bP_\ell\be_{\ell-1}$.

6.  **Post-smoothing:** $\bx \leftarrow S_\ell^{\nu_2}(\bx,\,\bb)$ ($\nu_2$ steps of the smoother).

7.  Return $\bx$.

Calling $\mathtt{MG}$ once as the coarse-grid solver in step 4 gives the V-cycle. Calling it twice gives the *W-cycle*, which is more robust on difficult problems at higher cost.
:::

::: {.remark name="V-cycle vs. W-cycle recursion"}
A single V-cycle descends from the finest level $L$ to the coarsest level $1$ (the “down stroke”) applying pre-smoothing and restriction, then ascends back (the “up stroke”) applying prolongation and post-smoothing. Typical choices are $\nu_1 = \nu_2 = 1$ or $2$. The W-cycle replaces the single recursive call in step 4 with two calls, more aggressively correcting smooth error with work governed by $W(n)=2W(n/2)+O(n)$ in one dimension, hence $O(n\log n)$. In two or three dimensions, geometric coarsening gives a smaller recursion ratio and a W-cycle can still cost $O(n)$.
:::

::: {.remark name="Mesh-independent convergence"}
For the standard Dirichlet Poisson problem, suitable smoothing and coarse-grid approximation give a V-cycle contraction in the energy norm with a factor $q<1$ independent of mesh size. This is a convergence theorem about the whole cycle, not a consequence of the smoothing estimate alone. Its proof is beyond the present development; see [@briggshensonmccormick2000]. For a new discretization, transfer rule, or smoother, uniform convergence needs to be established again. The complexity estimate below is independent of that convergence question.
:::

::: {.exercise .derive}
Let $\bC=\bI-\bP(\bR\bA\bP)^{-1}\bR\bA$. Prove that $\bC\bP=\bzero$ and $\bC^2=\bC$. For $\bR=c\bP^T$ with $c>0$, show that $\bP^T\bA\bC=\bzero$ and that $\bC$ is an orthogonal projection in the energy inner product. Deduce $\|\bC\be\|_{\bA}\leq\|\be\|_{\bA}$. Why does this only give a nonexpansive map, rather than a mesh-independent strict contraction?
:::

::: {.remark name="Optimal $O(n)$ asymptotic complexity"}
For classical iterations on the 1D Poisson problem, $\rho(\bT_J) = \cos(\pi h) \approx 1 - \pi^2h^2/2 \to 1$ as $h \to 0$, requiring $O(h^{-2})=O(n^2)$ Jacobi iterations for a fixed reduction of the slowest mode. With the V-cycle, the number of iterations to reach a fixed tolerance is bounded by a constant independent of $n$. The cost per V-cycle is $O(n)$ (geometric series over levels), making the total cost $O(n)$, which is the optimal asymptotic complexity for this class of problems.
:::

::: {#thm-mg-vcycle-complexity name="$O(n)$ Complexity of the V-Cycle"}
Assume a fixed number of smoothing sweeps, at most $C n_\ell$ operations for smoothing, residuals, and transfers at level $\ell$ (with $C$ independent of $\ell$ and $L$), a constant coarsest-grid solve cost $C_0$, and geometric coarsening $n_\ell \leq r^{L-\ell} n_L$ for a constant $r \in (0, 1)$ (for instance, $r = 1/2$ in 1D and $r = 1/4$ in 2D). With $n = n_L$ unknowns on the finest level, each V-cycle (@def-mg-vcycle) requires $O(n)$ floating-point operations, independent of the number of levels $L$.
:::

::: proof
A V-cycle makes one recursive call per level, so each level $\ell \geq 2$ incurs at most $C n_\ell$ local operations across descent and ascent. Using $n_\ell \leq r^{L-\ell} n$ (in @def-mg-hierarchy, $2^{L-\ell}(2^\ell - 1) \leq 2^L - 1$ gives $r = 1/2$ in 1D and $r = 1/4$ in 2D),
$$
W(n) \leq C \sum_{\ell=1}^L n_\ell + C_0
         \leq C n \sum_{j=0}^{L-1} r^j + C_0
         < \frac{C}{1 - r} n + C_0,
$$
which is $O(n)$ with constant $C/(1-r)$ independent of $L$.
:::

::: example
**Multigrid vs. classical iterations on the 2D Poisson problem.**

Discretize $-\Delta u = f$ on the unit square with an $n \times n$ grid ($h = 1/(n+1)$) via the five-point discrete Laplacian of @def-poisson-2d, giving $N = n^2$ unknowns. Approximate iteration counts to reduce the residual by $10^{-8}$, and total work (in floating-point operations):

::: center
| Method            | Iterations | Work/iter |  Total work  |
|:------------------|-----------:|:---------:|:------------:|
| Jacobi            |   $O(n^2)$ |  $O(N)$   |   $O(N^2)$   |
| Gauss–Seidel      |   $O(n^2)$ |  $O(N)$   |   $O(N^2)$   |
| Optimal SOR       |     $O(n)$ |  $O(N)$   | $O(N^{3/2})$ |
| Multigrid V-cycle |     $O(1)$ |  $O(N)$   |    $O(N)$    |
:::

The table states asymptotic work for a fixed tolerance under the model assumptions. Actual cycle counts depend on the right-hand side, initial error, norm, and stopping test; measure them in the implementation exercises below.
:::

::: {.exercise .compute name="Smoothing property"}
For the $n = 15$ 1D model problem:

1.  Compute the eigenvalues $\mu_k$ of the standard Jacobi ($\omega = 1$, @thm-mg-jacobi-eigenvalues) and weighted Jacobi ($\omega = 2/3$, @def-mg-weighted-jacobi) iteration matrices. Plot $|\mu_k|$ as a function of $k$ on a single figure.

2.  Starting from a random initial error $\be^{(0)} \in \fR^{15}$, apply 3 steps of each method. Plot the initial and final errors, and describe qualitatively how each method reshapes the error.

3.  Identify the “worst-case” mode (largest $|\mu_k|$) for each method over the high-frequency range $k > 7$. Why is the standard Jacobi smoother inadequate for multigrid?
:::

::: {.exercise .compute name="Two-grid implementation"}
Implement the two-grid correction scheme (@def-mg-two-grid) for the 1D model problem with $n = 2^m - 1$ interior points.

1.  Write `restrict(r)` using the full-weighting formula (@def-mg-restriction) and `prolongate(e)` using linear interpolation (@def-mg-prolongation) for transferring between a fine grid and the next coarser grid.

2.  Implement `two_grid(A, b, x0, nu1, nu2)` with $\nu_1$ pre-smoothing and $\nu_2$ post-smoothing steps of weighted Jacobi ($\omega = 2/3$) and an exact coarse-grid solve via `solve(factor_lu(A), b)` from [LU Factorization](lu.md).

3.  For $m = 6$ ($n = 63$), plot residual norm versus iteration count for: (a) weighted Jacobi alone, (b) repeated two-grid cycling. Use a semi-log scale. Estimate the per-cycle convergence factor $\rho$ for the two-grid method.
:::

::: {.exercise .compute name="Multigrid V-cycle"}
Extend the two-grid implementation to a full V-cycle (@def-mg-vcycle).

1.  Implement `vcycle(x, b, A_list, level, nu1, nu2)` recursively. At level 1 (a single unknown), solve exactly. Test first on the two-grid case to verify it matches your two-grid implementation.

2.  Run the V-cycle on the 1D Poisson problem with $n = 2^{10} - 1 = 1023$ and $\nu_1 = \nu_2 = 1$. Measure the empirical convergence factor $\rho_k = \|\br^{(k)}\| / \|\br^{(k-1)}\|$ for $k = 1, \ldots, 15$. Is it approximately constant (mesh-independent)?

3.  Repeat for $n = 2^{12} - 1 = 4095$. Compare the convergence factors. Then vary $\nu_1 = \nu_2 \in \{1, 2, 3\}$ and report the convergence factor versus the extra cost per cycle.
:::

::: {.remark name="Choosing a solver"}
The structure of the coefficient matrix determines the method. The following summary collects the recommendations of the preceding sections.

1.  **Dense symmetric positive definite.** Cholesky factorization (@thm-cholesky), with $n^3/3$ flops and no pivoting.

2.  **Large sparse symmetric positive definite.** Preconditioned conjugate gradients ([The Conjugate Gradient Method](conjugate-gradient.md)) or multigrid, with $O(\operatorname{nnz}(\bA))$ work per iteration.

3.  **Dense general square.** Gaussian elimination with partial pivoting (@def-lup), with $2n^3/3$ flops and the backward error of @thm-gepp-backward-error.

4.  **Large sparse general square.** Preconditioned GMRES ([The Generalized Minimal Residual (GMRES) Method](gmres.md)).

5.  **Overdetermined with full column rank.** Householder QR (@thm-least-squares-qr), which avoids the squared condition number of the normal equations.

6.  **Rank-deficient or nearly rank-deficient.** The SVD (@thm-svd-least-squares), which determines the numerical rank and the minimum-norm solution.
:::

::: reading
Saad and Greenbaum give complementary treatments of Krylov methods and preconditioning [@saad2003; @greenbaum1997]. The original conjugate-gradient and GMRES papers remain readable [@hestenesstiefel1952; @saadschultz1986]. For multigrid, the tutorial by Briggs, Henson, and McCormick is a natural next step [@briggshensonmccormick2000].
:::
