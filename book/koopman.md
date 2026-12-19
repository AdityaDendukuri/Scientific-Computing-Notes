---
title: 'Koopman Theory, EDMD, and Continuous Generators'
---

An observation of a dynamical system may be a function of its state, such as position, energy, or a molecule count. Instead of asking how the state changes, we can ask how each such function changes after one step. Composition with the state update defines the Koopman operator.

This operator is linear in the observed function even when the state update is nonlinear. Its function space may be infinite dimensional. We first examine that distinction, then fit matrices on selected functions using least squares. For reaction models, the same construction relates the evolution of expected observations to the master equation.

# Koopman Operator Theory

::: {#def-koopman-observables name="Nonlinear Dynamics and Observables"}
Consider a discrete-time dynamical system
$$
\bx^{(k+1)} = \mathbf{F}(\bx^{(k)}), \qquad \bx \in \mathcal{M} \subseteq \fR^n.
$$
Choose a complex vector space $\mathcal F$ of scalar observables $g: \mathcal{M} \to \fC$ invariant under composition with $\mathbf F$ (real-valued observables are included; complex values are allowed so that complex eigenvalues and eigenfunctions belong to $\mathcal F$). For an $L^2$ space, the measure and assumptions ensuring that composition is well defined must be specified. The **Koopman operator** $\mathcal{K}: \mathcal{F} \to \mathcal{F}$ is defined by
$$
(\mathcal{K}g)(\bx) = g(\mathbf{F}(\bx)).
$$
The operator $\mathcal{K}$ is linear on $\mathcal{F}$, even when the underlying map $\mathbf{F}$ is nonlinear.
:::

::: {#prp-koopman-linearity name="Linearity of the Koopman Operator"}
The Koopman operator $\mathcal{K}$ of @def-koopman-observables satisfies
$$
\mathcal{K}(\alpha g_1 + \beta g_2) = \alpha \mathcal{K} g_1 + \beta \mathcal{K} g_2
$$
for all scalars $\alpha, \beta \in \fC$ and observables $g_1, g_2 \in \mathcal{F}$.
:::

::: {.exercise .check}
Evaluate both sides of @prp-koopman-linearity at an arbitrary state $\bx$ and expand $(\alpha g_1+\beta g_2)(\mathbf F(\bx))$. Which operation is linear here, and which map may remain nonlinear?
:::

::: {.exercise .explore}
For the state update $F(x)=x^3$, compute the images of $g_1(x)=x$ and $g_2(x)=x^3$ under @def-koopman-observables. Show that $\operatorname{span}\{x,x^3\}$ is not invariant under composition with $F$. Which further monomials appear if you repeatedly add the missing images? Explain why linearity of the operator does not imply that these two observables give an exact finite-dimensional matrix model.
:::

::: {#def-koopman-eigenfunctions name="Koopman Eigenfunctions and Eigenvalues"}
A nonzero observable $\varphi \in \mathcal{F}$ is a Koopman eigenfunction with eigenvalue $\mu \in \fC$ if
$$
\mathcal{K}\varphi = \mu \varphi.
$$
Along system trajectories, Koopman eigenfunctions evolve linearly:
$$
\varphi(\bx^{(k)}) = \mu^k \varphi(\bx^{(0)}).
$$
A sufficiently rich collection of Koopman eigenfunctions can provide coordinates in which part of the nonlinear dynamics evolves linearly. Such a collection need not exist globally, and finite dictionaries generally give only a projected approximation.
:::

# Dynamic Mode Decomposition (DMD) and EDMD

Suppose a scalar state is observed in pairs $(x_m,y_m)$. Fitting one multiplier asks for $\min_a\sum_m(y_m-ax_m)^2$. Provided not all $x_m$ vanish, the answer is $a=\sum_mx_my_m/\sum_mx_m^2$. DMD applies this least-squares calculation to vectors, placing each observation in a column. This orientation differs from PCA ([Principal Component Analysis (PCA)](pca.md)), where observations were rows.

::: {#def-dmd-algorithm name="Dynamic Mode Decomposition (DMD)"}
Given snapshot matrices $\bX, \bY \in \fR^{n \times M}$ where $\bY$ advances $\bX$ by time step $h > 0$:
$$
\bX = [\bx_1, \bx_2, \dots, \bx_M], \qquad \bY = [\by_1, \by_2, \dots, \by_M], \qquad \by_m = \mathbf{F}(\bx_m),
$$
DMD [@schmid2010; @tu2014] seeks the best-fit linear map $\bA_* = \bY \bX^\dagger$ in the Frobenius norm (@def-pseudoinverse).

To compute a reduced model of rank $1 \leq r \leq \operatorname{rank}(\bX)$:

1.  Compute the rank-$r$ truncated SVD $\bX \approx \bU_r \bsigma_r \bV_r^T$ (with invertible $\bsigma_r \in \fR^{r\times r}$).

2.  Project onto the span of the retained left singular vectors (the proper orthogonal decomposition, or POD, subspace): $\widetilde{\bA} = \bU_r^T \bY \bV_r \bsigma_r^{-1} \in \fR^{r \times r}$.

3.  Compute the eigendecomposition $\widetilde{\bA} \bw_i = \mu_i \bw_i$, where $\mu_i \in \fC$ and $\bw_i \in \fC^r$ may be complex even for real data.

4.  Form the **exact DMD modes** $\boldsymbol{\phi}_i = \bY \bV_r \bsigma_r^{-1} \bw_i \in \fC^n$ [@tu2014] (distinct from the **projected DMD modes** $\bU_r \bw_i$, which lie strictly inside $\mathcal{R}(\bU_r)$ [@schmid2010]).
:::

::: {#prp-dmd-least-squares name="DMD as a Least-Squares Fit"}
Using the pseudoinverse of @def-pseudoinverse, the minimum-Frobenius-norm solution of
$$
\min_{\bA \in \fR^{n\times n}}\|\bY-\bA\bX\|_F
$$
is $\bA_*=\bY\bX^\dagger$. If $\bX_r = \bU_r\bsigma_r\bV_r^T$ is a rank-$r$ truncated SVD ($1 \leq r \leq \operatorname{rank}(\bX)$) and $\bA_r = \bY\bX_r^\dagger = \bY\bV_r\bsigma_r^{-1}\bU_r^T$ (equal to $\bA_*$ when $r = \operatorname{rank}(\bX)$), then:

1.  The projection of $\bA_r$ onto $\mathcal{R}(\bU_r)$ is $\widetilde{\bA} = \bU_r^T\bA_r\bU_r = \bU_r^T\bY\bV_r\bsigma_r^{-1}$.

2.  For every eigenpair $(\mu_i,\bw_i)$ of $\widetilde{\bA}$ with $\mu_i \neq 0$, the exact DMD mode $\boldsymbol{\phi}_i = \bY\bV_r\bsigma_r^{-1}\bw_i$ is nonzero and satisfies $\bA_r \boldsymbol{\phi}_i = \mu_i \boldsymbol{\phi}_i$.
:::

::: proofmap
Decouple $\|\bY - \bA\bX\|_F^2$ by rows via @thm-svd-least-squares, then substitute $\bX_r^\dagger$ to verify $\widetilde{\bA}$ and $\bA_r\boldsymbol{\phi}_i = \mu_i\boldsymbol{\phi}_i$.
:::

::: proof
Writing rows $i$ of $\bA$ and $\bY$ as $\ba_i^T$ and $\br_i^T$, the objective decouples across rows:
$$
\|\bY - \bA\bX\|_F^2 = \sum_{i=1}^n \|\br_i - \bX^T\ba_i\|_2^2.
$$
By @thm-svd-least-squares and @def-pseudoinverse, the unique minimum-Euclidean-norm minimizer for row $i$ is $\ba_i = (\bX^T)^\dagger\br_i = (\bX^\dagger)^T\br_i$. Stacking rows gives $\bA_* = \bY\bX^\dagger$, minimizing $\|\bA\|_F^2 = \sum_{i=1}^n \|\ba_i\|_2^2$.

Since $\bsigma_r$ is invertible, $\bX_r^\dagger = \bV_r\bsigma_r^{-1}\bU_r^T$ and $\bA_r = \bY\bV_r\bsigma_r^{-1}\bU_r^T$. Using $\bU_r^T\bU_r = \bI_r$,
$$
\bU_r^T\bA_r\bU_r = \bU_r^T\bY\bV_r\bsigma_r^{-1}(\bU_r^T\bU_r) = \widetilde{\bA}.
$$
If $\widetilde{\bA}\bw_i = \mu_i\bw_i$ with $\mu_i \neq 0$, then $\bU_r^T\boldsymbol{\phi}_i = \widetilde{\bA}\bw_i = \mu_i\bw_i \neq \bzero$ (so $\boldsymbol{\phi}_i \neq \bzero$) and
$$
\bA_r\boldsymbol{\phi}_i = \bY\bV_r\bsigma_r^{-1}(\bU_r^T\boldsymbol{\phi}_i) = \bY\bV_r\bsigma_r^{-1}(\mu_i\bw_i) = \mu_i\boldsymbol{\phi}_i.
$$
:::

::: {#def-edmd name="Extended Dynamic Mode Decomposition (EDMD)"}
Extended DMD [@williamsetal2015] generalizes DMD (@def-dmd-algorithm) by lifting state data through a dictionary of observables $\boldsymbol{\psi}(\bx) = (\psi_1(\bx), \dots, \psi_K(\bx))^T \in \fR^K$.

Form the lifted data matrices
$$
\boldsymbol{\Psi}_X = [\boldsymbol{\psi}(\bx_1), \dots, \boldsymbol{\psi}(\bx_M)] \in \fR^{K \times M}, \qquad
    \boldsymbol{\Psi}_Y = [\boldsymbol{\psi}(\by_1), \dots, \boldsymbol{\psi}(\by_M)] \in \fR^{K \times M}.
$$
The finite-dimensional representation $\widehat{\bK}_h \in \fR^{K \times K}$ of the Koopman operator minimizes $\|\boldsymbol{\Psi}_Y - \bK \boldsymbol{\Psi}_X\|_F^2$ with minimum Frobenius norm:
$$
\widehat{\bK}_h = \boldsymbol{\Psi}_Y \boldsymbol{\Psi}_X^\dagger = (\boldsymbol{\Psi}_Y \boldsymbol{\Psi}_X^T)(\boldsymbol{\Psi}_X \boldsymbol{\Psi}_X^T)^\dagger.
$$
In numerical computation, evaluate $\boldsymbol{\Psi}_Y\boldsymbol{\Psi}_X^\dagger$ via a thin SVD or QR factorization of $\boldsymbol{\Psi}_X^T$ rather than forming the normal-equation Gram matrix $\boldsymbol{\Psi}_X\boldsymbol{\Psi}_X^T$, which squares the condition number $\kappa_2(\boldsymbol{\Psi}_X)$. Left eigenvectors of $\widehat{\bK}_h$ yield approximations to Koopman eigenfunctions.
:::

::: {.exercise .derive}
Let a row vector $\bw^T \in \fC^{1\times K}$ satisfy $\bw^T\widehat{\bK}_h=\mu\bw^T$ in @def-edmd, and define $g(\bx)=\bw^T\boldsymbol\psi(\bx)$. If the fitted relation $\boldsymbol\psi(\mathbf{F}(\bx))=\widehat{\bK}_h\boldsymbol\psi(\bx)$ were exact, prove $g(\mathbf{F}(\bx))=\mu g(\bx)$ (@def-koopman-eigenfunctions). With a nonzero fit residual $\br(\bx) = \boldsymbol{\psi}(\mathbf{F}(\bx)) - \widehat{\bK}_h\boldsymbol{\psi}(\bx)$, express the eigenfunction error. Why does a small training residual not guarantee the identity at unobserved states?
:::

::: {.remark name="EDMD as a Galerkin method"}
When the dictionary consists of the coordinate functions $\boldsymbol{\psi}(\bx)=\bx$, the data matrices reduce to $\bX$ and $\bY$, and EDMD reduces to the least-squares map of @prp-dmd-least-squares. For a richer dictionary of functions that are linearly independent in $L^2(\mu)$, if the sample pairs $(\bx_m, \mathbf{F}(\bx_m))$ are drawn i.i.d. from $\mu$ (or along an ergodic trajectory with invariant measure $\mu$), the matrices $\boldsymbol{\Psi}_Y\boldsymbol{\Psi}_X^T/M$ and $\boldsymbol{\Psi}_X\boldsymbol{\Psi}_X^T/M$ converge as $M\to\infty$ to the corresponding $L^2(\mu)$ inner-product matrices, and $\widehat{\bK}_h$ converges to the orthogonal Galerkin projection of $\mathcal{K}$ onto $\operatorname{span}\{\psi_1,\dots,\psi_K\}$ [@williamsetal2015]. Enlarging the dictionary therefore raises a separate approximation question: how well that span represents the Koopman eigenfunctions of interest.
:::

# CME Koopman Generator and Polynomial Closure

::: {.remark name="Koopman generator for continuous Markov jump processes"}
For a continuous-time Markov process governed by the CME $\dot{\bp}(t) = \bA(\bc) \bp(t)$ (@def-cme), the expectation of an observable $g(\bx)$ evolves according to $\frac{d}{dt}\mathbb{E}[g(\bx(t))] = \frac{d}{dt} \sum_{\bx} g(\bx) p(\bx, t) = \sum_{\bx} g(\bx) [\bA(\bc)\bp(t)]_{\bx} = \sum_{\bx} [\bA(\bc)^T g](\bx) p(\bx, t)$. The Koopman infinitesimal generator $\mathcal{A}$ is the formal adjoint of the master operator: $\mathcal{A} = \bA(\bc)^T$.
:::

::: {#def-cme-koopman-generator name="CME Koopman Generator"}
For a chemical reaction network (@def-cme) with stoichiometric change vectors $\bnu_k \in \fZ^S$ and propensities $\alpha_k(\bx; \bc) = c_k h_k(\bx)$, the **CME Koopman generator** acts on an observable $g$ by
$$
(\mathcal{A}g)(\bx) = \sum_{k=1}^R \alpha_k(\bx; \bc) \Big( g(\bx + \bnu_k) - g(\bx) \Big).
$$
:::

The generator contains a difference $g(\bx+\bnu)-g(\bx)$, so it can reduce polynomial degree before multiplication by the propensity raises it. For instance, if $g(x)=x^2$, then $(x+1)^2-x^2=2x+1$. Multiplying by a constant or linear propensity leaves degree at most two. A quadratic propensity can produce degree three. This degree count determines whether finitely many moments form a closed system.

::: {#thm-polynomial-closure name="Polynomial Closure in Chemical Kinetics"}
Under mass-action kinetics—where each reaction’s propensity is proportional to the number of distinct reactant combinations present in state $\bx \in \mathbb{N}_0^S$—let $\nu_{ks}^- \in \mathbb{N}_0$ denote the number of reactant molecules of species $s$ consumed by reaction $k$, so that the combinatorial factor is the falling-factorial polynomial
$$
h_k(\bx) = \prod_{s=1}^S \frac{x_s^{(\nu_{ks}^-)}}{\nu_{ks}^-!},
    \qquad x_s^{(0)} = 1,
    \qquad x_s^{(m)} = x_s(x_s - 1)\cdots(x_s - m + 1) \quad (m \geq 1).
$$
Let $\mathcal{P}_d$ denote the space of polynomials in $\bx$ of total degree at most $d$, and let $\mathcal{A}$ be the CME Koopman generator of @def-cme-koopman-generator.

1.  **Unimolecular networks:** If all reactions have total reactant order $\sum_{s=1}^S \nu_{ks}^- \leq 1$ (including immigration, conversion, and first-order degradation), then $\mathcal{A}\mathcal{P}_d \subseteq \mathcal{P}_d$ for all $d \geq 0$. The subspace $\mathcal{P}_d$ is invariant under $\mathcal{A}$, yielding exact finite-dimensional moment closure.

2.  **Bimolecular networks:** If all reactions have total reactant order $\sum_{s=1}^S \nu_{ks}^- \leq 2$, then $\mathcal{A}\mathcal{P}_d \subseteq \mathcal{P}_{d+1}$. A quadratic propensity can produce degree-$(d+1)$ terms, so the moment equations generally fail to close at degree $d$ unless additional cancellations, conservation laws, or invariant subspaces are present.
:::

::: proof
For $d = 0$, $g \in \mathcal{P}_0$ is constant, so $g(\bx + \bnu_k) - g(\bx) = 0$ and $\mathcal{A}g = 0$. For $d \geq 1$ and $g \in \mathcal{P}_d$, multivariate Taylor expansion gives
$$
g(\bx + \bnu_k) - g(\bx) = \sum_{j=1}^d \frac{1}{j!}(\bnu_k \cdot \nabla)^j g(\bx) \in \mathcal{P}_{d-1},
$$
since each directional derivative lowers polynomial degree by at least one. By @def-cme-koopman-generator,
$$
(\mathcal{A}g)(\bx) = \sum_{k=1}^R c_k h_k(\bx)\big(g(\bx + \bnu_k) - g(\bx)\big),
$$
where $\deg(h_k) = \sum_{s=1}^S \nu_{ks}^-$. Thus $\deg(h_k) \leq 1$ yields $\deg(\mathcal{A}g) \leq 1 + (d-1) = d$, so $\mathcal{A}\mathcal{P}_d \subseteq \mathcal{P}_d$ (closing the linear moment ODE on $\mathcal{P}_d$); $\deg(h_k) \leq 2$ yields $\deg(\mathcal{A}g) \leq 2 + (d-1) = d+1$, so $\mathcal{A}\mathcal{P}_d \subseteq \mathcal{P}_{d+1}$ (degree-$(d+1)$ terms may survive depending on the network).
:::

::: {.exercise .check name="Bimolecular moment hierarchy"}
Consider the dimerization reaction $2A \xrightarrow{c} B$ with state $\bx = (x_A, x_B)^T$. Using @thm-polynomial-closure, the stoichiometry is $\bnu = (-2, 1)^T$ and, writing $x = x_A$ for the copy number of species $A$, the mass-action propensity is $\alpha(\bx) = c x(x-1)/2$.

1.  Compute $(\mathcal{A}g)(\bx)$ (@def-cme-koopman-generator) for $g(\bx) = x$. Show that the result is quadratic in $x$.

2.  Explain why computing $\frac{d}{dt}\mathbb{E}[x]$ requires knowledge of the second moment $\mathbb{E}[x^2]$.
:::

# Continuous Generator Estimation

::: {.remark name="Discrete-to-continuous inversion"}
Given an EDMD estimate of the discrete Koopman operator $\widehat{\bK}_h \approx \exp(h\mathcal{A})$ over a sampling interval $h > 0$ (@def-edmd), the continuous generator is estimated via the principal matrix logarithm (@def-matrix-logarithm):
$$
\widehat{\bA} = \frac{1}{h} \log(\widehat{\bK}_h).
$$
If $\widehat{\bK}_h$ is real and has no eigenvalues on the closed negative real axis $(-\infty,0]$, then its principal matrix logarithm exists, is unique, and is real [@higham2008]. A matrix with eigenvalues on $(-\infty,0]$ may possess non-principal logarithms, but not the principal logarithm used here.
:::

::: {.remark name="Projection and finite-time closure bias"}
Even without sampling noise, projecting finite-time evolution onto a finite-dimensional observable subspace $\mathcal{F}_K = \operatorname{span}\{\psi_1,\dots,\psi_K\}$ introduces structural bias when $\mathcal{F}_K$ is not invariant under $\mathcal{A}$ (as in bimolecular networks in @thm-polynomial-closure). If $P$ denotes orthogonal projection onto $\mathcal{F}_K$, the exact projected finite-time generator satisfies
$$
\widehat{\bA}_h = h^{-1}\log\left( P e^{h\mathcal{A}} |_{\mathcal{F}_K} \right) \neq P\mathcal{A}|_{\mathcal{F}_K}.
$$
Unless $\mathcal{F}_K$ is invariant under $\mathcal{A}$, projection and exponentiation do not commute. The resulting finite-time closure bias can be expanded in powers of $h$, but its leading order depends on which terms leave $\mathcal{F}_K$; any rate such as $O(h^r)$ therefore requires a separately defined closure depth and corresponding assumptions.
:::

::: {#thm-log-noise-explosion name="Sensitivity of Recovered Decay Rates"}
Let $h > 0$ be the sampling interval, and let $\lambda_i < 0$ be a real continuous eigenvalue of the generator $\mathcal{A}$, corresponding to the discrete Koopman eigenvalue $\mu_i = \exp(h \lambda_i) \in (0, 1)$, so that
$$
\lambda_i = \frac{1}{h} \ln \mu_i.
$$
The sensitivity of $\lambda_i$ with respect to perturbations in $\mu_i$ is
$$
\left|\frac{d\lambda_i}{d\mu_i}\right| = \frac{1}{h \mu_i} = \frac{1}{h \exp(h \lambda_i)}.
$$
At fixed $h > 0$, as $-\lambda_i \to \infty$ (fast decaying modes), $\mu_i \to 0$ exponentially fast and the noise amplification factor diverges:
$$
\lim_{-\lambda_i \to \infty} \left|\frac{d\lambda_i}{d\mu_i}\right| = \infty.
$$
A tiny statistical fluctuation $\Delta \mu_i$ in data-driven EDMD induces an exponentially magnified error $\Delta \lambda_i$ in the recovered decay rate.
:::

::: proof
Inverting $\mu = e^{h\lambda} > 0$ ($h > 0$) gives $\lambda = h^{-1}\ln\mu$, so
$$
\left|\frac{d\lambda}{d\mu}\right| = \frac{1}{h\mu} = \frac{e^{-h\lambda}}{h},
$$
which diverges as $-\lambda \to \infty$ at fixed $h > 0$. Moreover, for any perturbation with $\mu + \Delta\mu > 0$,
$$
\Delta\lambda
    = \frac{1}{h}\ln\!\left(1 + \frac{\Delta\mu}{\mu}\right)
    = \frac{\Delta\mu}{h\mu} + O\!\left(\frac{(\Delta\mu)^2}{h\mu^2}\right)
    \qquad (|\Delta\mu| \ll \mu),
$$
so the linear sensitivity holds when $|\Delta\mu| \ll \mu$, while $\mu + \Delta\mu \leq 0$ crosses the branch cut where no real scalar logarithm exists.
:::

::: {.exercise .compute}
Fix $h = 0.1$ and $\lambda = -20$ in @thm-log-noise-explosion, so $\mu = e^{-2} \approx 0.1353$.

1.  Compute both the exact rate error $\Delta\lambda = h^{-1}\ln(1 + \Delta\mu/\mu)$ and its linear approximation $\Delta\mu/(h\mu)$ for $\Delta\mu \in \{-0.01, -0.05, -0.10, -0.13\}$.

2.  Describe the behavior of $\Delta\lambda$ as $\Delta\mu \downarrow -\mu$. Distinguish this singular breakdown (and the loss of a real principal logarithm for $\Delta\mu \leq -\mu$) from a large but locally linear perturbation.
:::

# Further Exercises

::: {.exercise .check name="DMD residual"}
Compute $\bA_*=\bY\bX^\dagger$ for a rank-one snapshot matrix and verify directly that the residual $\bY-\bA_*\bX$ is orthogonal to the row space of $\bX$, as predicted by @prp-dmd-least-squares.
:::

::: {.exercise .derive name="Polynomial closure in unimolecular reaction networks"}
Consider the reversible isomerization network $A \underset{c_2}{\overset{c_1}{\rightleftharpoons}} B$. Let $x_1, x_2$ denote the copy numbers of species $A$ and $B$.

1.  Write down the propensities $\alpha_1(\bx) = c_1 x_1$ and $\alpha_2(\bx) = c_2 x_2$, and the stoichiometry vectors $\bnu_1 = (-1, 1)^T$ and $\bnu_2 = (1, -1)^T$.

2.  Apply the Koopman generator $\mathcal{A}$ (@def-cme-koopman-generator) to the linear observable $g(\bx) = x_1$. Show that $(\mathcal{A}g)(\bx) = -c_1 x_1 + c_2 x_2$, which is strictly linear.

3.  Apply $\mathcal{A}$ to the second-order observable $g(\bx) = x_1^2$. Show that $(\mathcal{A}g)(\bx)$ contains only polynomials of degree at most $2$.

4.  Verify how this example illustrates @thm-polynomial-closure(1) for unimolecular networks.
:::

::: {#exr-koopman-cme-exercises .compute name="Sensitivity of recovered decay rates"}
Suppose a continuous dynamical system has decay rates $\lambda_1 = -1$ and $\lambda_2 = -50$. Data snapshots are collected at sampling interval $h = 0.1$.

1.  Compute the true discrete eigenvalues $\mu_1 = \exp(h\lambda_1)$ and $\mu_2 = \exp(h\lambda_2)$.

2.  Suppose statistical noise perturbs the discrete estimates by $\Delta \mu = 10^{-3}$. Compute the resulting linear perturbation $\Delta \lambda_1 \approx \frac{\Delta \mu}{h \mu_1}$ using @thm-log-noise-explosion.

3.  Compute the resulting linear perturbation $\Delta \lambda_2 \approx \frac{\Delta \mu}{h \mu_2}$.

4.  Explain why recovering continuous generators from discrete snapshots may benefit from regularized regression, and explain why regularization cannot recover a fast mode that the sampling interval $h$ has suppressed below the noise level.
:::

::: reading
Koopman’s original paper gives the operator viewpoint for Hamiltonian systems [@koopman1931]. Schmid introduces dynamic mode decomposition in its fluid-mechanics form, Tu et al. analyze exact versus projected DMD modes, and Williams, Kevrekidis, and Rowley connect dictionary-based EDMD to the Koopman Galerkin projection [@schmid2010; @tu2014; @williamsetal2015].
:::
