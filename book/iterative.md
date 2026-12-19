---
title: 'Iterative Methods for Linear Systems'
---

A sparse matrix can have a factorization that is too expensive to store. Iterative methods instead improve an approximate solution through matrix–vector products and simpler solves. Their cost depends both on the cost of one correction and on how many corrections are needed.

For an approximation $\bx$, compute the residual $\br=\bb-\bA\bx$. The exact correction satisfies $\bA\boldsymbol\delta=\br$. Solving that equation exactly would be the original task again. We instead solve $\bM\boldsymbol\delta=\br$ with a matrix $\bM$ that is cheap to use, and add the correction to $\bx$.

# Matrix Splittings and Stationary Iterations

The correction update is $\bx^{(k+1)}=\bx^{(k)}+\bM^{-1}(\bb-\bA\bx^{(k)})$. The inverse here denotes a solve with $\bM$, rather than a matrix to form. Rearranging this expression gives the traditional splitting $\bA=\bM-\mathbf N$ and the recurrence below. The same $\bM$ is used at every step, which explains the word *stationary*.

::: {#def-stationary-iteration name="Stationary Iteration"}
Given a splitting $\bA = \bM - \mathbf{N}$ with $\bM$ nonsingular, the corresponding stationary iteration computes successive approximations via the fixed-point recurrence
$$
\bM\bx^{(k+1)} = \mathbf{N}\bx^{(k)} + \bb \iff \bx^{(k+1)} = \bT\bx^{(k)} + \bc,
$$
where $\bT = \bM^{-1}\mathbf{N} = \bI - \bM^{-1}\bA$ is the **iteration matrix** and $\bc = \bM^{-1}\bb$ is the modified right-hand side vector.
:::

::: {.exercise .check}
Consider the matrix $\bA = \begin{pmatrix} 4 & 1 \\ 2 & 3 \end{pmatrix}$ and the splitting $\bM = 4\bI$. Compute the iteration matrix $\bT = \bI - \bM^{-1}\bA$, find its eigenvalues, and evaluate its spectral radius $\rho(\bT)$.
:::

::: {.remark name="Consistency vs. convergence"}
The exact solution is a fixed point because its residual is zero. That fact establishes consistency of the iteration, but does not imply convergence to the fixed point. The correction must reduce every possible error direction. The following spectral-radius criterion states exactly when this occurs.
:::

# Convergence Theory and the Spectral Radius

The convergence of a linear stationary iteration is determined entirely by the spectral properties of the iteration matrix $\bT$.

::: {.exercise .check}
For the scalar equation $ax=b$ with $a>0$, use the correction $\delta=(b-ax)/m$ with $m>0$. Derive the error relation $e^{(k+1)}=(1-a/m)e^{(k)}$. Determine the values of $a/m$ for which the errors decrease, alternate in sign, remain unchanged in magnitude, or grow. The matrix criterion extends this calculation to all eigenvector directions.
:::

::: {#def-spectral-radius name="Spectral Radius"}
Let $\bT \in \fR^{n \times n}$ with spectrum $\sigma(\bT) \subset \fC$. The spectral radius of $\bT$ is defined as the maximum modulus among all its eigenvalues:
$$
\rho(\bT) = \max \{ |\lambda| : \lambda \in \sigma(\bT) \}.
$$
:::

::: {#thm-gelfand name="Gelfand’s Spectral Radius Theorem"}
For any matrix norm $\|\cdot\|$ induced by a vector norm on $\fC^n$ and any matrix $\bT \in \fR^{n \times n}$,
$$
\rho(\bT) = \lim_{k \to \infty} \|\bT^k\|^{1/k}.
$$
In particular, for any $\varepsilon > 0$, there exists an induced matrix norm $\|\cdot\|_*$ such that $\|\bT\|_* \leq \rho(\bT) + \varepsilon$.
:::

::: proofmap
Bound below via a maximal eigenvector, and above via Schur triangularization (@thm-schur), diagonal similarity scaling, and norm equivalence.
:::

::: proof
Pick an eigenpair $(\lambda, \bv)$ with $|\lambda| = \rho(\bT)$ and $\bv \neq \bzero$. For every $k \geq 1$,
$$
\rho(\bT)^k \|\bv\| = \|\bT^k \bv\| \leq \|\bT^k\|\,\|\bv\|,
$$
so $\rho(\bT) \leq \|\bT^k\|^{1/k}$ and hence $\liminf_{k \to \infty} \|\bT^k\|^{1/k} \geq \rho(\bT)$.

Now fix $\varepsilon > 0$. By Schur triangularization (@thm-schur), $\bT = \bQ\bU\bQ^*$ with $\bQ$ unitary and $\bU$ upper triangular ($u_{ii} \in \sigma(\bT)$). Set $\bD = \operatorname{diag}(1, \eta, \dots, \eta^{n-1})$ for $\eta > 0$; then $(\bD^{-1}\bU\bD)_{ij} = \eta^{j-i} u_{ij}$, so choosing $\eta > 0$ small enough yields
$$
\|\bD^{-1}\bU\bD\|_\infty
    = \max_{1 \leq i \leq n} \left( |u_{ii}| + \sum_{j=i+1}^n \eta^{j-i} |u_{ij}| \right)
    \leq \rho(\bT) + \varepsilon.
$$
Equip $\fC^n$ with $\|\bx\|_* = \|\bD^{-1}\bQ^*\bx\|_\infty$. Setting $\by = \bD^{-1}\bQ^*\bx$ gives the induced norm
$$
\|\bT\|_*
    = \sup_{\by \neq \bzero} \frac{\|\bD^{-1}\bU\bD\by\|_\infty}{\|\by\|_\infty}
    = \|\bD^{-1}\bU\bD\|_\infty
    \leq \rho(\bT) + \varepsilon.
$$
By norm equivalence (@thm-norm-equivalence-intro), $\|\bB\| \leq C \|\bB\|_*$ for a constant $C > 0$, so submultiplicativity gives
$$
\|\bT^k\|^{1/k}
    \leq C^{1/k} \|\bT^k\|_*^{1/k}
    \leq C^{1/k} \|\bT\|_*
    \leq C^{1/k} \bigl(\rho(\bT) + \varepsilon\bigr).
$$
Letting $k \to \infty$ gives $\limsup_{k \to \infty} \|\bT^k\|^{1/k} \leq \rho(\bT) + \varepsilon$; since $\varepsilon > 0$ is arbitrary, $\lim_{k \to \infty} \|\bT^k\|^{1/k} = \rho(\bT)$.
:::

::: {.exercise .check}
Consider the non-normal matrix $\bT = \begin{pmatrix} 1/2 & 10 \\ 0 & 1/2 \end{pmatrix}$.

1.  Compute $\rho(\bT)$, $\|\bT\|_\infty$, and $\|\bT\|_2$, showing that both standard matrix norms exceed $1$ even though $\rho(\bT) < 1$.

2.  Compute $\bT^k$ explicitly for $k \geq 1$ and verify that $\|\bT^k\|_\infty^{1/k} \to \rho(\bT)$ even though $\|\bT^k\|_\infty$ grows initially.

3.  Using $\bD = \operatorname{diag}(1, \eta)$ from the proof of @thm-gelfand, find an explicit $\eta > 0$ for which $\|\bD^{-1}\bT\bD\|_\infty \leq 3/4$.
:::

::: {#thm-iteration-convergence name="Fundamental Convergence Criterion for Stationary Iterations"}
Let $\bA, \bM \in \fR^{n \times n}$ be nonsingular with splitting $\bA = \bM - \mathbf{N}$ and iteration matrix $\bT = \bM^{-1}\mathbf{N}$ as in @def-stationary-iteration. The stationary iteration $\bx^{(k+1)} = \bT\bx^{(k)} + \bc$ converges to the unique solution $\bx^* = \bA^{-1}\bb$ for every initial guess $\bx^{(0)} \in \fR^n$ if and only if
$$
\rho(\bT) < 1.
$$
Moreover, whenever $\bM$ is nonsingular and $\rho(\bT) < 1$, the matrix $\bA = \bM(\bI - \bT)$ is automatically nonsingular.
:::

::: proofmap
Reduce convergence to $\bT^k \to \bzero$, prove sufficiency via Gelfand’s adapted norm (@thm-gelfand), and prove necessity by testing eigenvectors.
:::

::: proof
If $\bM$ is nonsingular and $\rho(\bT) < 1$, then $1 \notin \sigma(\bT)$, so $\bI - \bT$ and $\bA = \bM(\bI - \bT)$ are nonsingular.

Set $\be^{(k)} = \bx^{(k)} - \bx^*$. Subtracting $\bx^* = \bT\bx^* + \bc$ from $\bx^{(k+1)} = \bT\bx^{(k)} + \bc$ gives
$$
\be^{(k+1)} = \bT\be^{(k)}, \qquad \text{so} \qquad \be^{(k)} = \bT^k \be^{(0)}.
$$
Since $\be^{(0)} = \bx^{(0)} - \bx^*$ ranges over all of $\fR^n$, we have $\be^{(k)} \to \bzero$ for every $\bx^{(0)} \in \fR^n$ if and only if $\bT^k \to \bzero$.

*Sufficiency:* If $\rho(\bT) < 1$, @thm-gelfand with $\varepsilon = (1 - \rho(\bT))/2$ provides an induced norm $\|\cdot\|_*$ satisfying
$$
\|\bT\|_* \leq \rho(\bT) + \varepsilon = \frac{1 + \rho(\bT)}{2} < 1,
$$
whence $\|\be^{(k)}\|_* \leq \|\bT\|_*^k \|\be^{(0)}\|_* \to 0$.

*Necessity:* If $\bT^k \to \bzero$ on $\fR^n$, then for any complex vector $\bv = \ba + i\bb \in \fC^n$ ($\ba,\bb \in \fR^n$), $\bT^k\bv = \bT^k\ba + i\bT^k\bb \to \bzero$. Applying this to any eigenpair $(\lambda, \bv)$ ($\bv \neq \bzero$) gives $\lambda^k\bv = \bT^k\bv \to \bzero$, forcing $|\lambda| < 1$ and thus $\rho(\bT) < 1$.
:::

::: {.remark name="Asymptotic convergence rate and iteration count"}
When $0 < \rho(\bT) < 1$, the quantity $-\log_{10} \rho(\bT)$ represents the asymptotic rate of convergence, measuring the number of decimal digits of accuracy gained per iteration. To reduce the initial error by a relative tolerance factor $\varepsilon$, the required number of iterations satisfies
$$
k \approx \frac{\ln(1/\varepsilon)}{-\ln \rho(\bT)}.
$$
If $\rho(\bT) = 0.99$, we have $-\ln(0.99) \approx 0.01005$, which requires approximately $230$ iterations to reduce the error by a factor of ten. As $\rho(\bT) \to 1$, convergence slows drastically.
:::

# Krylov Subspaces and Matrix-Free Solvers

A stationary method applies the same splitting at every step. A Krylov method instead chooses the iterate $\bx^{(k)}$ from the affine space $\bx^{(0)}+\mathcal{K}_k(\bA,\br^{(0)})$, where $\mathcal{K}_k$ is the Krylov subspace of @def-krylov-subspace generated by the initial residual. The basis for this space is built by the Arnoldi process of [Krylov Subspaces and the Arnoldi Process](arnoldi.md), or by the Lanczos recurrence when $\bA$ is symmetric. The conjugate gradient and GMRES methods differ in the optimality criterion used to select $\bx^{(k)}$.

::: {#thm-krylov-polynomial name="Krylov Polynomial Representation"}
Let $\bx^{(0)}$ be an initial guess with residual $\br^{(0)} = \bb - \bA\bx^{(0)}$. A vector $\bx^{(k)}$ belongs to the affine Krylov space $\bx^{(0)} + \mathcal{K}_k(\bA, \br^{(0)})$ if and only if
$$
\bx^{(k)} = \bx^{(0)} + p_{k-1}(\bA)\br^{(0)}
$$
for some polynomial $p_{k-1} \in \mathcal{P}_{k-1}$ of degree at most $k-1$. Its residual vector then satisfies
$$
\br^{(k)} = \bb - \bA\bx^{(k)} = q_k(\bA)\br^{(0)},
$$
where $q_k(t) = 1 - t p_{k-1}(t)$ ranges over all polynomials in $\mathcal{P}_k$ satisfying the normalization constraint $q_k(0) = 1$.
:::

::: proof
By @def-krylov-subspace, $\bx^{(k)} - \bx^{(0)} \in \mathcal{K}_k(\bA, \br^{(0)})$ if and only if $\bx^{(k)} - \bx^{(0)} = \sum_{j=0}^{k-1} c_j \bA^j \br^{(0)} = p_{k-1}(\bA)\br^{(0)}$ for some $p_{k-1} \in \mathcal{P}_{k-1}$. Substituting gives
$$
\br^{(k)}
    = \bb - \bA\bigl(\bx^{(0)} + p_{k-1}(\bA)\br^{(0)}\bigr)
    = \bigl(\bI - \bA p_{k-1}(\bA)\bigr)\br^{(0)}
    = q_k(\bA)\br^{(0)},
$$
where $q_k(t) = 1 - t p_{k-1}(t) \in \mathcal{P}_k$ satisfies $q_k(0) = 1$. Conversely, any $q_k \in \mathcal{P}_k$ with $q_k(0) = 1$ yields $p_{k-1}(t) = (1 - q_k(t))/t \in \mathcal{P}_{k-1}$, completing the bijection.
:::

::: {.exercise .check}
Let $\bA = \operatorname{diag}(2, 5)$, $\bb = (2, 5)^T$, and $\bx^{(0)} = \bzero$. Using @thm-krylov-polynomial, construct the unique degree-$2$ polynomial $q_2$ with $q_2(0) = 1$ that satisfies $q_2(2) = q_2(5) = 0$. Extract the corresponding degree-$1$ polynomial $p_1(t) = (1 - q_2(t))/t$ and verify that $\bx^{(2)} = p_1(\bA)\br^{(0)}$ recovers the exact solution $(1,1)^T$.
:::

::: {.remark name="Matrix-free computation"}
Krylov subspace methods never require explicit access to the individual entries of $\bA$. They interact with the linear operator exclusively by computing matrix–vector products $\bv \mapsto \bA\bv$. Consequently, linear systems can be solved efficiently even when the matrix is defined implicitly as a differential operator or a numerical simulation routine.
:::

::: {#def-stopping-criteria name="Stopping Criteria for Iterative Solvers"}
Because the true error $\be^{(k)} = \bx^{(k)} - \bx^*$ is unobservable, termination is determined using the computable residual vector $\br^{(k)} = \bb - \bA\bx^{(k)}$. Common stopping criteria include:

1.  **Relative residual test:** $\frac{\|\br^{(k)}\|_2}{\|\bb\|_2} \leq \texttt{tol}$.

2.  **Preconditioned relative residual test:** $\frac{\|\bM^{-1}\br^{(k)}\|_2}{\|\bM^{-1}\bb\|_2} \leq \texttt{tol}$.

3.  **Step difference test:** $\frac{\|\bx^{(k+1)} - \bx^{(k)}\|_2}{\|\bx^{(k+1)}\|_2} \leq \texttt{tol}$.
:::

::: {.exercise .derive}
Prove that if $\|\bT\| < 1$ for some induced matrix norm, then for every $k \geq 1$ the error satisfies $\|\be^{(k)}\| \leq \frac{\|\bT\|}{1 - \|\bT\|} \|\bx^{(k)} - \bx^{(k-1)}\|$.
:::

Relative tests require a nonzero denominator; for $\bb=\bzero$, use an absolute residual tolerance. A small step alone can also signal stagnation. Recompute the true residual before accepting convergence, and use the residual–error bound to interpret its size. The normwise backward-error denominator $\|\bA\|\|\bx^{(k)}\|+\|\bb\|$ from @thm-linear-system-backward-error often gives a more useful scale than $\|\bb\|$ alone.

# Further Exercises

::: {.exercise .compute}
For $\bA=\begin{pmatrix}4&1\\2&3\end{pmatrix}$ and $\bM=4\bI$, determine how many iterations guarantee $\|\be^{(k)}\|_\infty\leq10^{-6}\|\be^{(0)}\|_\infty$. Compare a bound from $\|\bT\|_\infty$ with the asymptotic estimate from $\rho(\bT)$. Why are these different kinds of estimates?
:::

::: {#exr-iterative-exercises .derive}
Let $\bA \in \fR^{n \times n}$ and let $\br^{(0)} \in \fR^n$. @lem-krylov-invariant shows that $\dim\mathcal{K}_k(\bA,\br^{(0)})$ stops growing once the Krylov subspace is invariant. Prove the complementary statement: before that step, the dimension increases by exactly one at each step.
:::
