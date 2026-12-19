---
title: 'Matrix Exponentials and Krylov Subspace Actions'
---

The scalar equation $u'=au$ has solution $u(t)=e^{ta}u(0)$. For the linear initial-value problem @eq-linear-ivp, we seek a matrix that advances every initial vector in the same way, producing @eq-matrix-exponential-action. Replacing scalar powers by matrix powers in the exponential series defines that matrix.

For a large sparse matrix, the full exponential can be dense even though applying $\bA$ to a vector is cheap. If only one initial state $\bv$ is given, our computational objective is the vector $e^{t\bA}\bv$ in @eq-matrix-exponential-action. We construct an approximation in a Krylov subspace and use the defect in the differential equation to assess its error. The later sensitivity and logarithm constructions extend this calculation to estimating model parameters.

$$
\bu'(t)=\bA\bu(t),\qquad\bu(0)=\bv,
$$ {#eq-linear-ivp}

$$
\bu(t)=e^{t\bA}\bv.
$$ {#eq-matrix-exponential-action}

# The Exponential and Its Algebraic Properties

::: {#def-matrix-exponential name="The Matrix Exponential"}
For any square matrix $\bA \in \fC^{n \times n}$, the matrix exponential is defined by the power series
$$
e^{\bA} = \sum_{k=0}^\infty \frac{\bA^k}{k!} = \bI + \bA + \frac{1}{2}\bA^2 + \frac{1}{6}\bA^3 + \dots
$$
:::

::: {#prp-matrix-exponential-derivative name="Convergence and Derivative of $e^{t\bA}$"}
For every $\bA \in \fC^{n \times n}$ and $t \in \fR$, the series in @def-matrix-exponential converges absolutely in any submultiplicative matrix norm, satisfies $e^{0\bA} = \bI$, and is differentiable with
$$
\frac{d}{dt} e^{t\bA} = \bA e^{t\bA} = e^{t\bA}\bA.
$$
Consequently, $\bu(t) = e^{t\bA}\bv$ in @eq-matrix-exponential-action solves the initial-value problem @eq-linear-ivp.
:::

::: proof
In any submultiplicative norm $\|\cdot\|$, $\|(t\bA)^k/k!\| \leq (T\|\bA\|)^k/k!$ for $|t| \leq T$, whose scalar sum is $e^{T\|\bA\|}$. Thus the series and its termwise derivative converge absolutely and uniformly on $[-T,T]$:
$$
\frac{d}{dt}e^{t\bA}
    = \sum_{k=1}^\infty \frac{k t^{k-1}\bA^k}{k!}
    = \bA \sum_{j=0}^\infty \frac{(t\bA)^j}{j!}
    = \bA e^{t\bA} = e^{t\bA}\bA.
$$
Evaluating at $t = 0$ gives $e^{0\bA} = \bI$, so $\bu(t) = e^{t\bA}\bv$ solves @eq-linear-ivp.
:::

::: {.exercise .check}
Compute $e^{t\bA}$ directly from @def-matrix-exponential for the nilpotent matrix $\bA = \begin{pmatrix}0&1\\0&0\end{pmatrix}$, and verify @prp-matrix-exponential-derivative directly. Why does this calculation not require diagonalization?
:::

::: {#thm-matrix-exponential-properties name="Algebraic Properties of the Matrix Exponential"}
Let $\bA, \bB \in \fC^{n \times n}$.

1.  If $\bA$ and $\bB$ commute ($\bA\bB = \bB\bA$), then $e^{\bA+\bB} = e^\bA e^\bB$. If they do not commute, this equality fails in general.

2.  The matrix exponential is always nonsingular, with inverse $(e^\bA)^{-1} = e^{-\bA}$.

3.  For any nonsingular similarity transform $\bS$, $e^{\bS\bA\bS^{-1}} = \bS e^\bA \bS^{-1}$. In particular, if $\bA = \bQ\boldsymbol{\Lambda}\bQ^{-1}$ is diagonalizable, then $e^\bA = \bQ \operatorname{diag}(e^{\lambda_1}, \dots, e^{\lambda_n}) \bQ^{-1}$.

4.  The determinant satisfies Jacobi’s formula: $\det(e^\bA) = e^{\operatorname{tr}(\bA)}$.
:::

::: proof
Absolute convergence (@prp-matrix-exponential-derivative) justifies regrouping series products. When $\bA\bB = \bB\bA$, the binomial theorem applies to each degree-$k$ Cauchy-product term:
$$
e^{\bA}e^{\bB}
    = \sum_{k=0}^\infty \frac{1}{k!}\sum_{j=0}^k \binom{k}{j}\bA^j\bB^{k-j}
    = \sum_{k=0}^\infty \frac{(\bA+\bB)^k}{k!}
    = e^{\bA+\bB};
$$
without commutativity, mixed products cannot be collected into $(\bA+\bB)^k$. Setting $\bB = -\bA$ gives $e^{\bA}e^{-\bA} = e^{-\bA}e^{\bA} = e^{\bzero} = \bI$, proving (2).

By induction, $(\bS\bA\bS^{-1})^k = \bS\bA^k\bS^{-1}$ ($k \geq 0$), so termwise substitution yields $e^{\bS\bA\bS^{-1}} = \bS e^{\bA}\bS^{-1}$; diagonal $\bA$ exponentiates entrywise, giving the diagonalizable formula.

For (4), take a Schur decomposition $\bA = \bQ\bT\bQ^*$ (@thm-schur), so $e^{\bA} = \bQ e^{\bT}\bQ^*$. Each $\bT^k$ is upper triangular with diagonal entries $t_{ii}^k$, so $e^{\bT}$ is upper triangular with diagonal entries $e^{t_{ii}}$, and similarity invariance of determinant and trace gives
$$
\det(e^{\bA}) = \det(e^{\bT}) = \prod_{i=1}^n e^{t_{ii}} = e^{\sum_{i=1}^n t_{ii}} = e^{\operatorname{tr}(\bA)}
$$
without assuming diagonalizability [@higham2008].
:::

::: {.exercise .check}
1.  Construct two $2\times 2$ noncommuting matrices $\bA,\bB$ (for example, $\bA=\begin{pmatrix}0&1\\0&0\end{pmatrix}$ and $\bB=\begin{pmatrix}1&0\\0&0\end{pmatrix}$) and verify by direct computation that $e^{\bA+\bB} \neq e^{\bA}e^{\bB}$.

2.  Compute $e^{\bJ}$ explicitly for the defective Jordan block $\bJ = \begin{pmatrix}\lambda&1\\0&\lambda\end{pmatrix}$ using @thm-matrix-exponential-properties(1) with $\bJ = \lambda\bI + \bN$, and verify Jacobi’s formula $\det(e^{\bJ}) = e^{\operatorname{tr}(\bJ)}$.
:::

::: {.remark name="Storage and the exponential action"}
Classical methods for computing the full $n \times n$ matrix $e^{\bA}$ rely on scaling and squaring with rational Padé approximants—rational functions $r_{mm}(z)=p_m(z)/q_m(z)$ of degree $m$ whose Taylor expansion matches $e^z$ through degree $2m$ [@molervanloan2003; @higham2008]. Evaluating an $[m/m]$ Padé approximant requires computing matrix powers and solving matrix linear systems, incurring $O(n^3)$ operations. More critically, even when $\bA$ is sparse, the exponential $e^{t\bA}$ is typically dense: storing $e^{t\bA}$ for $n = 10^6$ requires eight terabytes of memory in double precision. Many evolution calculations require only the action $e^{t\bA}\bv$ in @eq-matrix-exponential-action, which can be approximated without forming the full exponential.
:::

# Krylov Subspace Approximation of the Exponential Action

To compute the action @eq-matrix-exponential-action for large sparse $\bA$, we project the evolution onto an expanding Krylov subspace $\mathcal{K}_m(\bA, \bv) = \operatorname{span}\{\bv, \bA\bv, \dots, \bA^{m-1}\bv\}$ built by the Arnoldi iteration (@def-arnoldi-iteration).

::: {#thm-krylov-expm name="Arnoldi Galerkin Approximation of $e^{t\bA}\bv$"}
Let $\bA \in \fC^{n \times n}$ and let $\bv \in \fC^n$ be nonzero with $\beta = \|\bv\|_2$. Assume $m$ steps of the Arnoldi iteration (@def-arnoldi-iteration) starting from $\bv_1 = \bv / \beta$ proceed without breakdown before step $m$, yielding the Arnoldi factorization (@thm-arnoldi-factorization)
$$
\bA \bV_m = \bV_m \bH_m + h_{m+1,m}\bv_{m+1}\be_m^T,
$$
where $\bV_m \in \fC^{n \times m}$ has orthonormal columns spanning $\mathcal{K}_m(\bA,\bv)$ and $\bH_m = \bV_m^* \bA \bV_m \in \fC^{m \times m}$ is upper Hessenberg. Then the unique trajectory $\bu_m(t) \in \mathcal{K}_m(\bA,\bv)$ satisfying $\bu_m(0) = \bv$ and the Galerkin orthogonality condition $\bV_m^*\big(\bu_m'(t) - \bA\bu_m(t)\big) = \bzero$ for all $t \in \fR$ is
$$
\bu_m(t) = \beta \bV_m e^{t\bH_m}\be_1.
$$
:::

::: proof
Any trajectory in $\mathcal{K}_m(\bA,\bv)$ has unique coordinates $\bu_m(t) = \bV_m\bz_m(t)$ ($\bz_m(t) \in \fC^m$). Using $\bV_m^*\bV_m = \bI_m$ and $\bH_m = \bV_m^*\bA\bV_m$, the Galerkin condition in @eq-linear-ivp becomes
$$
\bV_m^*\big(\bV_m\bz_m'(t) - \bA\bV_m\bz_m(t)\big) = \bzero \iff \bz_m'(t) = \bH_m\bz_m(t),
$$
while $\bu_m(0) = \bv = \beta\bV_m\be_1 \iff \bz_m(0) = \beta\be_1$. By @prp-matrix-exponential-derivative and linear ODE uniqueness, $\bz_m(t) = \beta e^{t\bH_m}\be_1$, giving $\bu_m(t) = \beta\bV_m e^{t\bH_m}\be_1$ (exact when $h_{m+1,m} = 0$, since then $\bA\bV_m = \bV_m\bH_m$).
:::

An approximate trajectory $\bu_m(t)$ can match the initial value $\bv$ yet fail to satisfy @eq-linear-ivp. Its defect $\bu_m'-\bA\bu_m$ is computable directly from the projected solution. Subtracting the approximate equation from the exact one produces a forced linear equation for the error, and variation of constants shows how past defects propagate to the final time.

::: {#thm-krylov-expm-error name="Residual Representation and A Posteriori Error Bound"}
Under the hypotheses of @thm-krylov-expm, the defect of $\bu_m(t) = \beta\bV_m e^{t\bH_m}\be_1$ in @eq-linear-ivp satisfies
$$
\bu_m'(t) - \bA\bu_m(t) = -\beta h_{m+1,m} [\be_m^T e^{t\bH_m}\be_1] \bv_{m+1}.
$$
Integrating the defect via variation of constants yields, for all $t \in \fR$, the exact error identity
$$
e^{t\bA}\bv - \beta \bV_m e^{t\bH_m}\be_1 = \beta h_{m+1,m} \int_0^t e^{(t-\tau)\bA} \bv_{m+1} [\be_m^T e^{\tau\bH_m}\be_1]\,d\tau.
$$
If $t \geq 0$ and $\bA$ generates a contractive semigroup satisfying $\|e^{\tau\bA}\|_2 \leq 1$ for all $\tau \geq 0$, then
$$
\|e^{t\bA}\bv - \beta \bV_m e^{t\bH_m}\be_1\|_2 \leq \beta |h_{m+1,m}| \int_0^t |\be_m^T e^{\tau\bH_m}\be_1|\,d\tau.
$$
:::

::: proofmap
Evaluate the defect via the Arnoldi relation, integrate the error ODE by variation of constants, and apply contractivity.
:::

::: proof
With $\bz_m(t) = \beta e^{t\bH_m}\be_1$ (so $\bz_m' = \bH_m\bz_m$, @thm-krylov-expm), substituting $\bA\bV_m = \bV_m\bH_m + h_{m+1,m}\bv_{m+1}\be_m^T$ (@thm-arnoldi-factorization) gives
$$
\bu_m'(t) - \bA\bu_m(t)
    = \bV_m\bH_m\bz_m(t) - (\bV_m\bH_m + h_{m+1,m}\bv_{m+1}\be_m^T)\bz_m(t)
    = -\beta h_{m+1,m}[\be_m^T e^{t\bH_m}\be_1]\bv_{m+1}.
$$
The error $\be(t) = \bu(t) - \bu_m(t)$ satisfies $\be' - \bA\be = \bA\bu_m - \bu_m'$ with $\be(0) = \bzero$. Multiplying by $e^{-t\bA}$ (@prp-matrix-exponential-derivative, @thm-matrix-exponential-properties(2)) gives $\frac{d}{dt}[e^{-t\bA}\be(t)] = e^{-t\bA}[\bA\bu_m(t) - \bu_m'(t)]$; integrating on $[0,t]$ and multiplying by $e^{t\bA}$ yields
$$
\be(t) = \beta h_{m+1,m}\int_0^t e^{(t-\tau)\bA}\bv_{m+1}[\be_m^T e^{\tau\bH_m}\be_1]\,d\tau.
$$
For $t \geq 0$, taking the $2$-norm and using $\|e^{(t-\tau)\bA}\|_2 \leq 1$ ($t-\tau \geq 0$) and $\|\bv_{m+1}\|_2 = 1$ gives the stated bound (without contractivity or for $t < 0$, $\|e^{(t-\tau)\bA}\|_2$ stays inside the integral).
:::

::: {.exercise .derive}
Repeat the norm estimate of @thm-krylov-expm-error in the $1$-norm. Explain why the right-hand side acquires the factor $\|\bv_{m+1}\|_1$ when the Arnoldi basis is Euclidean-orthonormal. For a finite column-conservative Markov generator (see [Markov Chains, Continuous Generators, and the CME](markov.md), @prp-uniformization), use uniformization to show that $\|e^{t\bA}\|_1=1$ for $t \geq 0$, and explain why this does not imply Euclidean contractivity $\|e^{t\bA}\|_2 \leq 1$.
:::

::: {.remark name="Superlinear convergence of Krylov actions"}
Hochbruck and Lubich bound the error of the Krylov approximation in terms of the spectrum and the time step [@hochbrucklubich1997]. For a symmetric negative semidefinite matrix with eigenvalues in $[-4\rho,0]$ and a unit vector $\|\bv\|_2 = 1$ (equivalently, for the relative error $\|e^{\tau\bA}\bv - \bu_m(\tau)\|_2/\|\bv\|_2$), the error in approximating $e^{\tau\bA}\bv$ from $\mathcal{K}_m(\bA,\bv)$ is bounded by a constant multiple of $e^{-m^2/(5\rho\tau)}$ when $\sqrt{4\rho\tau}\leq m\leq2\rho\tau$, and decays superlinearly in $m$ for $m\geq2\rho\tau$. The relevant scale is therefore $\rho\tau$, not $\|\bA\|_2$ alone, and in the first regime the required Krylov dimension grows only like $\sqrt{\rho\tau}$. The same paper gives analogous bounds for non-Hermitian matrices whose numerical range $W(\bA) = \{\bx^*\bA\bx : \bx\in\fC^n,\ \|\bx\|_2 = 1\}$ lies in a known region of the left half-plane. The projected approximation also adapts to the spectrum seen from $\bv$ rather than to the full matrix norm alone. Grid-independent convergence requires additional spectral or semigroup assumptions and should be checked for the discretization at hand.
:::

::: {.remark name="Contour integrals for the matrix exponential"}
An alternative to Krylov projection uses the Cauchy integral formula for matrix functions [@higham2008],
$$
e^{t\bA}\bv = \frac{1}{2\pi i}\int_\Gamma e^{ts}(s\bI - \bA)^{-1}\bv\,ds,
$$
where $\Gamma$ is a contour enclosing the spectrum of $\bA$. When the spectrum lies in the left half-plane—as for Markov generators and discretized diffusion operators—$\Gamma$ can be deformed into a Talbot-type contour wrapping around the negative real axis so that $e^{ts}$ decays exponentially along its tails. Parametrizing $\Gamma$ and applying the $N$-point trapezoid rule reduces the integral to $N$ independent shifted linear solves $(s_k\bI - \bA)^{-1}\bv$, each costing $O(n^2)$ operations after a single Hessenberg reduction by @thm-hessenberg-shifted-solve. By the same analytic-strip mechanism behind spectral trapezoidal convergence (@thm-periodic-trapezoidal-spectral), the quadrature error decays geometrically in $N$, and a few tens of nodes often reach double-precision accuracy [@weidemantrefethen2007]. For very large sparse matrices where dense Hessenberg reduction is prohibitive, the Krylov approximation of @thm-krylov-expm is usually preferred.
:::

# The Continuous-Adjoint Sensitivity Formula

In parameter inference, we estimate unknown coefficients in an evolution model from discrete observations. Consider an affine generator family

$$
\bA(\btheta) = \bA_0 + \sum_{j=1}^{M_{\mathrm{lib}}} \theta_j \bA_j,
$$ {#eq-affine-generator}

where $\bA_0 \in \fC^{n\times n}$ is a baseline operator, the matrices $\bA_j \in \fC^{n\times n}$ represent candidate physical mechanisms, and $\btheta = (\theta_1, \dots, \theta_{M_{\mathrm{lib}}})^T \in \fR^{M_{\mathrm{lib}}}$ is a vector of unknown real rate parameters.

Suppose the prediction $\by$ is compared with observed data through a real scalar loss function $\ell$. To adjust a parameter, we need the derivative of that comparison with respect to $\theta_j$. Differentiating the ODE gives one forward calculation for each parameter. An adjoint rearranges the chain rule so that all parameters share a single backward propagation. For complex states we use the real differential convention $d\ell=\operatorname{Re}[(\nabla_{\by}\ell)^*d\by]$.

::: {#thm-adjoint-gradient-expm name="Adjoint Gradient Formula for Exponential Actions"}
Let $\bA(\btheta)$ be the affine generator family @eq-affine-generator with real parameters $\btheta \in \fR^{M_{\mathrm{lib}}}$, let $h \in \fR$, and let $\bv \in \fC^n$ be independent of $\btheta$. Let $\by(\btheta) = e^{h\bA(\btheta)}\bv$, and let $\ell(\by)$ be a real differentiable scalar loss with endpoint gradient $\nabla_{\by}\ell$. Then the partial derivative of $\ell(\by(\btheta))$ with respect to $\theta_j$ is
$$
\frac{\partial \ell}{\partial \theta_j} = h \operatorname{Re} \int_0^1 \blambda(s)^* \bA_j \bm{f}(s)\,ds,
$$
where the forward path $\bm{f}(s)$ and adjoint path $\blambda(s)$ are defined by
$$
\bm{f}(s) = e^{sh\bA(\btheta)}\bv, \qquad \blambda(s) = e^{(1-s)h\bA(\btheta)^*} \nabla_{\by}\ell, \qquad 0 \leq s \leq 1.
$$
:::

::: proof
Write $\bA = \bA(\btheta)$. By @prp-matrix-exponential-derivative, $\bm{f}'(s) = h\bA\bm{f}(s)$ with $\bm{f}(0) = \bv$ and $\by = \bm{f}(1)$. Differentiating in $\theta_j$ via @eq-affine-generator ($\partial\bA/\partial\theta_j = \bA_j$, $\partial\bv/\partial\theta_j = \bzero$), $\bg_j(s) = \partial\bm{f}(s)/\partial\theta_j$ satisfies
$$
\bg_j'(s) = h\bA\bg_j(s) + h\bA_j\bm{f}(s), \qquad \bg_j(0) = \bzero.
$$
Variation of constants at $s = 1$ gives $\partial\by/\partial\theta_j = \bg_j(1) = h\int_0^1 e^{(1-s)h\bA}\bA_j\bm{f}(s)\,ds$. By the chain rule and $(e^{(1-s)h\bA^*})^* = e^{(1-s)h\bA}$ (termwise conjugate transposition of @def-matrix-exponential for real $h$),
$$
\frac{\partial \ell}{\partial \theta_j}
    = \operatorname{Re}\!\left((\nabla_{\by}\ell)^*\frac{\partial\by}{\partial\theta_j}\right)
    = h\operatorname{Re}\int_0^1 \big(e^{(1-s)h\bA^*}\nabla_{\by}\ell\big)^*\bA_j\bm{f}(s)\,ds
    = h\operatorname{Re}\int_0^1 \blambda(s)^*\bA_j\bm{f}(s)\,ds.
$$
:::

::: {.exercise .check}
Check @thm-adjoint-gradient-expm when $A(\theta)=\theta$ is scalar, $v=1$, and $\ell(y)=\tfrac12(y-y_{\mathrm{obs}})^2$. Differentiate $y=e^{h\theta}$ directly, then evaluate the adjoint integral. Why does its integrand become independent of $s$ in this example?
:::

::: {.remark name="The adjoint sharing principle"}
Evaluating a separate directional Fréchet derivative $L_{\exp}(h\bA, h\bA_j) = \left.\frac{d}{d\varepsilon}e^{h(\bA + \varepsilon\bA_j)}\right|_{\varepsilon=0}$ for each candidate matrix $\bA_j$ [@higham2008] repeats the forward exponential propagation $M_{\mathrm{lib}}$ times. @thm-adjoint-gradient-expm separates propagation from the candidate directions: we compute the forward path $\bm{f}$ and adjoint path $\blambda$ once per observation interval, and evaluate their contractions against every $\bA_j$ via numerical quadrature.
:::

# Shared Krylov Spaces and Quadrature

To evaluate the bilinear integral of @thm-adjoint-gradient-expm numerically, we approximate both paths using independent forward and adjoint Krylov spaces (@thm-krylov-expm), and integrate the contraction using Gauss–Legendre quadrature (@thm-gauss-legendre-fundamental).

::: {#def-bilinear-quadrature name="Bilinear Quadrature Evaluation"}
Assume $\bv \neq \bzero$ and $\nabla_{\by}\ell \neq \bzero$ (otherwise $\frac{\partial\ell}{\partial\theta_j} = 0$ identically). Let $\mathcal{K}_{m_f}(\bA, \bv)$ have Arnoldi basis $\bV_f$ and Hessenberg matrix $\bH_f$ with $\beta_f = \|\bv\|_2$, and let $\mathcal{K}_{m_a}(\bA^*, \nabla_{\by}\ell)$ have Arnoldi basis $\bV_a$ and Hessenberg matrix $\bH_a$ with $\beta_a = \|\nabla_{\by}\ell\|_2$. Map the $n_q$-point Gauss–Legendre nodes and weights $(\xi_q,\omega_q)$ on $[-1,1]$ (@thm-gauss-legendre-fundamental) to $[0,1]$ via $s_q = (1+\xi_q)/2$ and $w_q = \omega_q/2$ (so $\sum_{q=1}^{n_q} w_q = 1$). At each node $s_q \in [0, 1]$, form the path approximations
$$
\bm{f}^{(q)} = \beta_f \bV_f e^{s_q h \bH_f}\be_1, \qquad \blambda^{(q)} = \beta_a \bV_a e^{(1-s_q) h \bH_a}\be_1.
$$
The bilinear quadrature approximation to the coefficient gradient in @thm-adjoint-gradient-expm is
$$
\frac{\partial \ell}{\partial \theta_j} \approx h \sum_{q=1}^{n_q} w_q \operatorname{Re}\left[ (\blambda^{(q)})^* \bA_j \bm{f}^{(q)} \right].
$$
:::

::: {.remark name="One-sided termination in refinement heuristics"}
Using @thm-krylov-expm-error, define the forward and adjoint Krylov a posteriori residual indicators on $[0,h]$ by
$$
\rho_f = \beta_f |h_{m_f+1,m_f}^{(f)}| \int_0^h |\be_{m_f}^T e^{\tau\bH_f}\be_1|\,d\tau,
    \qquad
    \rho_a = \beta_a |h_{m_a+1,m_a}^{(a)}| \int_0^h |\be_{m_a}^T e^{\tau\bH_a}\be_1|\,d\tau.
$$
A naive stopping diagnostic tests the product $\rho_f \rho_a$. If the forward path hits an invariant subspace, then $h_{m_f+1,m_f}^{(f)} = 0$ and $\rho_f = 0$, causing $\rho_f \rho_a$ to vanish even when the adjoint path is at depth $m_a = 1$ or $2$ and completely unresolved. Reliable stopping criteria therefore monitor $\rho_f$ and $\rho_a$ separately.
:::

::: {.exercise .explore name="One-sided termination"}
Construct a nonnormal $3 \times 3$ matrix $\bA$ and vectors $\bv, \nabla_{\by}\ell$ such that $\bv$ is an exact eigenvector of $\bA$ (yielding forward residual $\rho_f = 0$ at step $m_f = 1$), while $\nabla_{\by}\ell$ is not an eigenvector of $\bA^*$. Compute $\rho_f$ and $\rho_a$ at $m_f = m_a = 1$ and explain why product heuristics $\rho_f\rho_a$ fail in this setting.
:::

# Matrix Logarithms and Generator Recovery

A discrete observation map records evolution over a fixed interval. In the scalar case, recovering a decay rate from a positive multiplier uses $a=h^{-1}\log k$. For oscillations, the exponential loses integer multiples of $2\pi$ in phase. The principal matrix logarithm chooses one branch, but recovering the actual generator also requires that its frequencies fall within that branch.

::: {#def-matrix-logarithm name="The Matrix Logarithm"}
Let $\bK \in \fC^{n \times n}$ have no eigenvalues on the closed negative real axis $(-\infty, 0]$. The principal matrix logarithm $\log(\bK)$ is the unique matrix $\bA$ such that $e^\bA = \bK$ and every eigenvalue $\lambda$ of $\bA$ satisfies $|\operatorname{Im}(\lambda)| < \pi$ [@higham2008].
:::

::: {.exercise .check name="Logarithm branch cuts"}
Let an evolution operator have an oscillatory eigenvalue $\lambda = -\gamma + i\omega$ with $\omega = 50\pi$. Using @def-matrix-logarithm, determine the supremum of observation intervals $h > 0$ (requiring $h < \pi/\omega$) that avoid branch-cut crossing in the principal matrix logarithm of $e^{h\bA}$.
:::

# Further Exercises

::: {.exercise .check name="Dense versus action complexity"}
A sparse matrix $\bA \in \fR^{n \times n}$ with $n = 2 \times 10^5$ has $15$ nonzero entries per row. Compute the memory (in gigabytes, using 8-byte double precision) required to store $e^{h\bA}$ as a dense array, and compare this with storing $\bA$ in CSR format and storing $m = 40$ Arnoldi basis vectors for @thm-krylov-expm.
:::

::: {.exercise .derive name="Adjoint sharing"}
Let an overcomplete library @eq-affine-generator contain $M_{\mathrm{lib}} = 200$ candidate directions. Let each forward and adjoint Krylov construction use $m$ matrix-vector products, and count products with $\bA$ or $\bA^*$ separately from contractions with candidate matrices $\bA_j$. Compare rebuilding a forward and adjoint path separately for each of the $200$ coefficients with sharing the two paths across all coefficients at $n_q = 5$ quadrature nodes (@def-bilinear-quadrature). State the cost model for a candidate contraction, and explain why the number of candidates and nodes alone does not determine the cost of directional Fréchet derivatives.
:::

::: {#exr-matrix-exponential-exercises .compute name="Taylor versus Krylov convergence"}
For the 1D discrete Laplacian $\bA$ with $\|\bA\|_2 = 4 \times 10^4$ and $t = 10^{-2}$, compare the polynomial degrees suggested by a direct Taylor remainder bound and by the Hochbruck–Lubich Krylov estimate. State every estimate you use, since neither degree is determined by $\|\bA\|_2$ alone.
:::

::: reading
Higham gives the general theory of matrix functions, Fréchet derivatives, and the principal matrix logarithm [@higham2008]. Moler and Van Loan explain why apparently reasonable methods for the matrix exponential can fail, Weideman and Trefethen develop optimal contour-integral quadrature, and Al-Mohy and Higham develop a modern action method that avoids forming the exponential [@molervanloan2003; @weidemantrefethen2007; @almohyhigham2011].
:::
