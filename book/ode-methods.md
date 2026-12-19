---
title: 'Numerical Methods for Ordinary Differential Equations'
---

A differential equation gives the rate of change of a state. To compute a trajectory, we must turn that rate into a finite step. We begin with the simplest construction, then distinguish the error made in one step from the error accumulated over an interval.

Accuracy as the step size tends to zero does not settle how large a step we can use. A numerical solution can grow even when the exact solution decays. We study this restriction through a scalar test equation, then consider higher-order methods and the behavior of oscillating mechanical systems.

# Initial Value Problems and Well-Posedness

::: {#def-ode-ivp name="Initial Value Problem"}
An initial value problem (IVP) for a system of ordinary differential equations has the form
$$
\by'(t) = \boldsymbol{f}(t, \by(t)), \qquad \by(t_0) = \by_0,
$$
where $t \in [t_0, T]$ and $\by(t) \in \fR^m$. The function $\boldsymbol{f}: [t_0, T] \times \fR^m \to \fR^m$ is the vector field.
:::

::: example
For $y'=-y$ and $y(0)=1$, the exact solution is $y(t)=e^{-t}$. At time $t_n$, the derivative suggests the linear approximation $y(t_n+h)\approx y(t_n)+hy'(t_n)$. Replacing the exact value by the current approximation gives
$$
y_{n+1}=y_n-hy_n=(1-h)y_n.
$$
This is forward Euler. Repeating the step gives $y_n=(1-h)^n$. We can already ask two different questions: does it approach $e^{-t_n}$ as $h$ decreases, and does it decay for a fixed $h$?
:::

::: {.exercise .check}
Compute four Euler steps with $h=1/2$ and compare with $e^{-2}$. Repeat with $h=2$ and $h=3$. When does the numerical sequence alternate in sign? When does its magnitude grow? Explain why the differential equation itself has none of this growth.
:::

Before analyzing a method, we need an exact solution to compare it with. The next theorem gives a sufficient existence and uniqueness condition. Its global Lipschitz assumption is stronger than the local assumptions often used in ODE theory, but guarantees a solution throughout the stated finite interval.

::: {#thm-ode-existence-uniqueness name="Picard–Lindelöf Existence and Uniqueness"}
Let $\boldsymbol{f}(t, \by)$ be continuous in $t$ and uniformly Lipschitz continuous in $\by$ on the domain $[t_0, T] \times \fR^m$:
$$
\|\boldsymbol{f}(t, \bu) - \boldsymbol{f}(t, \bv)\| \leq L \|\bu - \bv\| \qquad \text{for all } \bu, \bv \in \fR^m,
$$
where $L < \infty$ is the Lipschitz constant. Then the IVP (@def-ode-ivp) has a unique continuously differentiable solution $\by(t)$ on $[t_0, T]$.
:::

::: proofmap
Rewrite the IVP as an integral fixed-point map, apply Picard contraction in $\|\cdot\|_\infty$ on subintervals ($L\Delta < 1$), and march across $[t_0, T]$.
:::

::: proof
Integrating the ODE gives the equivalent integral equation
$$
\by(t) = \by_0 + \int_{t_0}^t \boldsymbol{f}(s, \by(s))\,ds
$$
(which directly yields the unique $C^1$ solution on $[t_0, T]$ if $L = 0$). For $L > 0$, choose $\Delta > 0$ with $q = L\Delta < 1$, set $I = [t_0, \min(t_0 + \Delta, T)]$, and equip $C(I, \fR^m)$ with $\|\bu\|_\infty = \sup_{t \in I} \|\bu(t)\|$. The integral map $(\mathcal{T}\bu)(t) = \by_0 + \int_{t_0}^t \boldsymbol{f}(s, \bu(s))\,ds$ is a contraction:
$$
\|\mathcal{T}\bu - \mathcal{T}\bv\|_\infty \leq q\|\bu - \bv\|_\infty.
$$
Starting from any $\bu_0 \in C(I, \fR^m)$, the iterates $\bu_{j+1} = \mathcal{T}\bu_j$ satisfy $\|\bu_{j+1} - \bu_j\|_\infty \leq q^j\|\bu_1 - \bu_0\|_\infty$, so for all $r \geq 1$,
$$
\|\bu_{j+r} - \bu_j\|_\infty
    \leq \sum_{l=j}^{j+r-1} q^l \|\bu_1 - \bu_0\|_\infty
    \leq \frac{q^j}{1 - q}\|\bu_1 - \bu_0\|_\infty \to 0.
$$
Thus $\{\bu_j\}$ is uniformly Cauchy and, by completeness of $C(I, \fR^m)$, converges uniformly to a continuous limit $\by$. Since $\|\mathcal{T}\bu_j - \mathcal{T}\by\|_\infty \leq q\|\bu_j - \by\|_\infty \to 0$, passing to the limit in $\bu_{j+1} = \mathcal{T}\bu_j$ yields $\by = \mathcal{T}\by$. Any two fixed points satisfy $\|\by - \tilde{\by}\|_\infty \leq q\|\by - \tilde{\by}\|_\infty$, forcing $\by = \tilde{\by}$.

Because $L$ is global, repeating the same construction from each right endpoint covers $[t_0, T]$ in finitely many subintervals of length at most $\Delta$. By the fundamental theorem of calculus, $\by$ is continuously differentiable and solves the IVP on $[t_0, T]$.
:::

::: {.exercise .explore}
Consider the scalar initial value problem $y' = y^2$ with $y(0) = 1$.

1.  Solve the IVP explicitly and show that the solution blows up at $t = 1$, so no continuous solution exists on $[0, 2]$.

2.  Explain which hypothesis of @thm-ode-existence-uniqueness fails for $f(t, y) = y^2$ on $[0, 2] \times \fR$, and why the global Lipschitz condition is needed to guarantee existence on the entire interval $[t_0, T]$.
:::

# Time-Stepping Methods

The exact increment satisfies $\by(t_{n+1})-\by(t_n)=\int_{t_n}^{t_{n+1}}\boldsymbol f(t,\by(t))\,dt$. Approximating this integral by its left endpoint, right endpoint, or trapezoidal rule gives three basic methods. The right-endpoint methods contain the unknown new state on both sides, so each step requires solving equations.

::: {#def-euler-methods name="Forward Euler, Backward Euler, and Trapezoidal Methods"}
For time step $h = t_{n+1} - t_n$:

1.  **Forward Euler (explicit):** $\by_{n+1} = \by_n + h \boldsymbol{f}(t_n, \by_n)$.

2.  **Backward Euler (implicit):** $\by_{n+1} = \by_n + h \boldsymbol{f}(t_{n+1}, \by_{n+1})$.

3.  **Trapezoidal Rule (implicit Crank–Nicolson):**
    $$
    \by_{n+1} = \by_n + \frac{h}{2} \left[ \boldsymbol{f}(t_n, \by_n) + \boldsymbol{f}(t_{n+1}, \by_{n+1}) \right].
    $$
:::

# Consistency, Stability, and the Discrete Gronwall Lemma

A numerical time-stepping method is convergent if the computed trajectory approaches the exact trajectory as the step size $h \to 0$. We quantify error at each step and track its accumulation over a finite time interval.

::: {#def-ode-local-error name="Local Truncation Error and One-Step Defect"}
Let $\by_{n+1} = \Phi_h(t_n, \by_n)$ denote an autonomous or non-autonomous one-step method. The local truncation error is the defect of the exact solution:
$$
\boldsymbol{\tau}_{n+1} = \frac{\by(t_{n+1}) - \Phi_h(t_n, \by(t_n))}{h}.
$$
The method is **consistent of order $p$** if $\|\boldsymbol{\tau}_{n+1}\| = O(h^p)$ as $h \to 0$ for all sufficiently smooth solutions.
:::

There are two common error conventions. The unnormalized one-step defect is the numerator in this definition and is $h\boldsymbol\tau_{n+1}$. Our local truncation error divides it by $h$. For forward Euler, Taylor expansion gives a defect of order $h^2$ and a local truncation error of order $h$. Both statements describe the same calculation.

::: {#lem-discrete-gronwall name="Discrete Gronwall Lemma"}
Let $\{e_n\}_{n=0}^N$ be a sequence of non-negative real numbers satisfying the linear recurrence
$$
e_{n+1} \leq (1 + \alpha) e_n + \beta, \qquad n = 0, 1, \dots, N-1,
$$
where $\alpha, \beta \geq 0$. For $\alpha>0$,
$$
e_n \leq e^{n \alpha} e_0 + \beta \frac{e^{n \alpha} - 1}{\alpha}.
$$
For $\alpha=0$, the corresponding bound is $e_n\leq e_0+n\beta$.
:::

::: proof
If $\alpha = 0$, $e_{n+1} \leq e_n + \beta$ iterates directly to $e_n \leq e_0 + n\beta$. For $\alpha > 0$, induction on $n$ (base $n=0$ trivial; multiplying by $1+\alpha$ and adding $\beta$ advances $n$ to $n+1$) gives
$$
e_n \leq (1 + \alpha)^n e_0 + \beta \sum_{j=0}^{n-1} (1 + \alpha)^j
        = (1 + \alpha)^n e_0 + \beta \frac{(1 + \alpha)^n - 1}{\alpha}.
$$
Since $1 + \alpha \leq e^\alpha$ and $e_0, \beta \geq 0$, replacing $(1 + \alpha)^n$ by $e^{n\alpha}$ yields the claimed bound.
:::

::: {#thm-local-to-global-ode name="Fundamental Theorem of One-Step Convergence"}
Let $\Phi_h$ be a consistent one-step method of order $p$ (@def-ode-local-error) applied to an IVP satisfying the Lipschitz condition of @thm-ode-existence-uniqueness with constant $L$. Suppose the one-step map satisfies $\|\Phi_h(t, \bu) - \Phi_h(t, \bv)\| \leq (1 + \Lambda h) \|\bu - \bv\|$ for some constant $\Lambda \geq 0$ (for example, $\Lambda = L$ for Forward Euler).
Then on the fixed interval $[t_0, T]$ with $Nh = T - t_0$, the global error $\be_n = \by(t_n) - \by_n$ satisfies
$$
\max_{0 \leq n \leq N} \|\be_n\| \leq e^{\Lambda(T - t_0)} \|\be_0\| + \frac{e^{\Lambda(T - t_0)} - 1}{\Lambda} \max_{1 \leq k \leq N} \|\boldsymbol{\tau}_k\|,
$$
where the quotient is interpreted as $T-t_0$ when $\Lambda=0$.
Consequently, when the numerical and exact solutions use the same initial value, a one-step defect of order $O(h^{p+1})$ yields a global error of order $O(h^p)$.
:::

::: proofmap
Split $\be_{n+1}$ into Lipschitz-propagated error plus local defect $h\boldsymbol{\tau}_{n+1}$, then apply Discrete Gronwall (@lem-discrete-gronwall).
:::

::: proof
By @def-ode-local-error, $\by(t_{n+1}) = \Phi_h(t_n, \by(t_n)) + h\boldsymbol{\tau}_{n+1}$, so
$$
\be_{n+1} = \bigl[\Phi_h(t_n, \by(t_n)) - \Phi_h(t_n, \by_n)\bigr] + h\boldsymbol{\tau}_{n+1}.
$$
Setting $\tau_{\max} = \max_{1 \leq k \leq N} \|\boldsymbol{\tau}_k\|$, the triangle inequality and the Lipschitz bound on $\Phi_h$ give
$$
\|\be_{n+1}\| \leq (1 + \Lambda h)\|\be_n\| + h\tau_{\max}.
$$
Applying @lem-discrete-gronwall with $\alpha = \Lambda h$ and $\beta = h\tau_{\max}$ (using $nh = t_n - t_0 \leq T - t_0$) yields, for $\Lambda > 0$,
$$
\|\be_n\| \leq e^{\Lambda(t_n - t_0)}\|\be_0\| + \frac{e^{\Lambda(t_n - t_0)} - 1}{\Lambda}\tau_{\max}
              \leq e^{\Lambda(T - t_0)}\|\be_0\| + \frac{e^{\Lambda(T - t_0)} - 1}{\Lambda}\tau_{\max},
$$
and for $\Lambda = 0$, $\|\be_n\| \leq \|\be_0\| + nh\tau_{\max} \leq \|\be_0\| + (T - t_0)\tau_{\max}$. When $\be_0 = \bzero$ and $\tau_{\max} = O(h^p)$, the fixed-$T$ factor yields global error $O(h^p)$.
:::

# Euler Methods, Stability Functions, and Stiffness

::: {#def-ode-stability name="Stability Function, A-Stability, and L-Stability"}
Applied to the Dahlquist scalar test equation $y' = \lambda y$ with $\lambda \in \fC$ and $z = h\lambda$, a one-step linear method produces $y_{n+1} = R(z) y_n$, where $R(z)$ is its **stability function**.

- The **region of absolute stability** is $\mathcal{S} = \{z \in \fC : |R(z)| \leq 1\}$.

- A method is **A-stable** if the entire closed left half-plane lies in $\mathcal{S}$, i.e., $\fC^- = \{z \in \fC : \operatorname{Re}(z) \leq 0\} \subseteq \mathcal{S}$.

- A method is **L-stable** if it is A-stable and strongly damps arbitrarily stiff decay modes: $\lim_{z \to -\infty} R(z) = 0$.
:::

::: {#thm-euler-stability-functions name="Stability Functions for Euler and Trapezoidal Methods"}
For the three methods of @def-euler-methods, the stability functions of @def-ode-stability are
$$
R_{\mathrm{FE}}(z) = 1 + z, \qquad
    R_{\mathrm{BE}}(z) = \frac{1}{1 - z}, \qquad
    R_{\mathrm{TR}}(z) = \frac{1 + z/2}{1 - z/2}.
$$
Forward Euler has bounded stability region $\mathcal{S}_{\mathrm{FE}} = \{z \in \fC : |1 + z| \leq 1\}$ (intersecting the real axis in $[-2, 0]$, so for real $\lambda < 0$ stability requires $h \leq 2/|\lambda|$). Backward Euler and the Trapezoidal Rule are A-stable, and Backward Euler is additionally L-stable whereas the Trapezoidal Rule is not.
:::

::: proof
With $z = h\lambda$, substituting $f(t, y) = \lambda y$ into @def-euler-methods gives
$$
y_{n+1} = (1 + z)y_n, \qquad (1 - z)y_{n+1} = y_n, \qquad (1 - z/2)y_{n+1} = (1 + z/2)y_n,
$$
yielding $R_{\mathrm{FE}}(z)$, $R_{\mathrm{BE}}(z)$ ($z \neq 1$), and $R_{\mathrm{TR}}(z)$ ($z \neq 2$). Thus $\mathcal{S}_{\mathrm{FE}} = \{z : |1 + z| \leq 1\}$ meets $\fR$ in $[-2, 0]$, so $\lambda < 0$ requires $h \leq 2/|\lambda|$.

For $z = x + iy \in \fC^-$ ($x \leq 0$), both denominators are nonzero and
$$
\begin{align*}
    |1 - z|^2 &= (1 - x)^2 + y^2 \geq 1, \\
    |1 - z/2|^2 - |1 + z/2|^2 &= \bigl[(1 - x/2)^2 + (y/2)^2\bigr] - \bigl[(1 + x/2)^2 + (y/2)^2\bigr] = -2x \geq 0,
\end{align*}
$$
giving $|R_{\mathrm{BE}}(z)| \leq 1$ and $|R_{\mathrm{TR}}(z)| \leq 1$ (A-stability). As $z \to -\infty$, $R_{\mathrm{BE}}(z) \to 0$ whereas $R_{\mathrm{TR}}(z) = (1/z + 1/2)/(1/z - 1/2) \to -1$, so Backward Euler is L-stable while the Trapezoidal Rule is not [@hairer1993].
:::

::: {#def-ode-stiffness name="Stiffness"}
An initial value problem is **stiff** when its solution combines widely separated timescales—typically fast-decaying transient modes (eigenvalues with large negative real parts $\operatorname{Re}(\lambda) \ll -1$) alongside a smooth, slowly varying solution component—so that an explicit method’s absolute stability condition forces the step size $h$ to be far smaller than what accuracy of the smooth solution alone requires.
:::

::: {.remark name="Explicit stability barriers for stiff systems"}
Stiffness occurs routinely in chemical reaction cascades, continuous-time master equations, and spatially discretized diffusion equations, where eigenvalue magnitudes span many orders of magnitude. Once the fast transient has decayed to negligible amplitude, an explicit method such as Forward Euler or RK4 must still keep $h|\lambda_{\max}| = O(1)$ to prevent exponential blowup, whereas an A-stable (and ideally L-stable) implicit method can advance at the smooth timescale at the cost of solving a linear or nonlinear system at each step [@hairer1993].
:::

::: {.exercise .check}
Using @thm-euler-stability-functions:

1.  Locate all $z = x + iy \in \fC$ at which $|R_{\mathrm{TR}}(z)| = 1$.

2.  Apply Backward Euler and the Trapezoidal Rule to $y' = -1000y$ ($y(0)=1$) with $h = 0.1$. Compare their first three values with the exact decay $e^{-100n}$ and explain the sign oscillation in the Trapezoidal Rule using L-stability.

3.  Preservation of amplitude on the imaginary axis does not imply exact phase: for $z = i\omega h$ ($\omega > 0$), show that $|R_{\mathrm{TR}}(i\omega h)| = 1$ and compute its phase angle $\arg R_{\mathrm{TR}}(i\omega h)$ compared with the exact phase $\omega h$.
:::

# Runge–Kutta Methods

Runge–Kutta methods achieve high orders of accuracy without storing historical steps by evaluating intermediate stages within each time step.

::: {.exercise .derive}
A first improvement on Euler is to estimate the derivative halfway through the step. Form the provisional value $\by_{n+1/2}=\by_n+(h/2)\boldsymbol f(\by_n)$ and then set $\by_{n+1}=\by_n+h\boldsymbol f(\by_{n+1/2})$. For a smooth autonomous vector field, expand this update to order $h^2$ and compare it with the exact Taylor expansion. What is its one-step defect? This two-stage construction illustrates why intermediate stages can improve the order.
:::

::: {#def-rk4 name="Classical Fourth-Order Runge–Kutta Method (RK4)"}
For an autonomous ODE $\by' = \boldsymbol{f}(\by)$, the classical RK4 method computes four stages:
$$
\begin{align*}
    \boldsymbol{k}_1 &= \boldsymbol{f}(\by_n), \\
    \boldsymbol{k}_2 &= \boldsymbol{f}\left( \by_n + \frac{h}{2}\boldsymbol{k}_1 \right), \\
    \boldsymbol{k}_3 &= \boldsymbol{f}\left( \by_n + \frac{h}{2}\boldsymbol{k}_2 \right), \\
    \boldsymbol{k}_4 &= \boldsymbol{f}\left( \by_n + h\boldsymbol{k}_3 \right),
\end{align*}
$$
and sets the update
$$
\by_{n+1} = \by_n + \frac{h}{6} \left( \boldsymbol{k}_1 + 2\boldsymbol{k}_2 + 2\boldsymbol{k}_3 + \boldsymbol{k}_4 \right).
$$
The one-step defect is $O(h^5)$. With the normalization in @def-ode-local-error, the local truncation error and the global error are both $O(h^4)$.
:::

::: {#thm-rk4-stability name="RK4 Stability Polynomial"}
Applied to the scalar linear test equation $y' = \lambda y$, the stability function (@def-ode-stability) of RK4 is
$$
R(z) = 1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{z^4}{24} = \sum_{k=0}^4 \frac{z^k}{k!}, \qquad z = h\lambda.
$$
:::

::: {.exercise .derive}
Substitute $f(y)=\lambda y$ into the four stages of @def-rk4. Express each stage as $\lambda y_n$ times a polynomial in $z=h\lambda$, and collect terms in the update to verify @thm-rk4-stability. Why does matching the exponential on this scalar test problem alone not prove order four for a nonlinear ODE?
:::

# Symplectic Integrators and Geometric Mechanics

For the oscillator $q'=v$, $v'=-q$, the exact energy $H=(q^2+v^2)/2$ is constant. Forward Euler instead multiplies this energy by $1+h^2$ at every step. A small local error can therefore accumulate into a qualitatively wrong orbit over many periods. We now construct an update from simple motions that preserve the geometry of position and momentum. The matrix identity below defines precisely the property called symplecticity.

::: {#def-velocity-verlet name="Velocity Verlet Algorithm"}
For a potential $V$ with continuous second derivatives and a separable Hamiltonian $H(\bq, \bv) = \frac{1}{2}\|\bv\|_2^2 + V(\bq)$ with equations of motion $\bq' = \bv$ and $\bv' = \bF(\bq) = -\nabla V(\bq)$, the Velocity Verlet method is:
$$
\begin{align*}
    \bv_{n+1/2} &= \bv_n + \frac{h}{2} \bF(\bq_n), \\
    \bq_{n+1} &= \bq_n + h \bv_{n+1/2}, \\
    \bv_{n+1} &= \bv_{n+1/2} + \frac{h}{2} \bF(\bq_{n+1}).
\end{align*}
$$
:::

Velocity Verlet first changes velocity with position held fixed, then changes position with velocity held fixed, and finally completes the velocity change. In one position dimension these are shears of the $(q,v)$ plane. Each preserves area. In higher dimensions, symplecticity requires the stronger matrix identity $\bJ^T\boldsymbol\Omega\bJ=\boldsymbol\Omega$, where $\boldsymbol\Omega$ pairs positions with their corresponding momenta. Volume preservation alone would not establish it.

::: {#thm-verlet-symplecticity name="Symplecticity and Area Preservation of Velocity Verlet"}
The one-step Velocity Verlet map $\Psi_h: (\bq_n, \bv_n) \mapsto (\bq_{n+1}, \bv_{n+1})$ of @def-velocity-verlet preserves the canonical symplectic structure: its Jacobian matrix $\bJ = \frac{\partial(\bq_{n+1}, \bv_{n+1})}{\partial(\bq_n, \bv_n)}$ satisfies
$$
\bJ^T\boldsymbol{\Omega}\bJ = \boldsymbol{\Omega}, \qquad \boldsymbol{\Omega} = \begin{pmatrix} \bzero & \bI \\ -\bI & \bzero \end{pmatrix}.
$$
Taking determinants of $\bJ^T\boldsymbol{\Omega}\bJ = \boldsymbol{\Omega}$ immediately yields $|\det(\bJ)| = 1$, and for Velocity Verlet the stronger orientation-preserving identity $\det(\bJ) = +1$ follows directly from its triangular block shear factors; hence Velocity Verlet preserves phase-space volume.
:::

::: proofmap
Factor $\Psi_h$ into kick–drift–kick shears, verify symplecticity (via symmetric $\nabla\bF=-\nabla^2 V$) and $\det\bJ_i=1$ per shear, and compose via the chain rule.
:::

::: proof
Factor $\Psi_h = \psi_3 \circ \psi_2 \circ \psi_1$ into kick $\psi_1(\bq,\bv) = \psi_3(\bq,\bv) = (\bq,\, \bv + \tfrac{h}{2}\bF(\bq))$ and drift $\psi_2(\bq,\bv) = (\bq + h\bv,\, \bv)$, whose Jacobians at the respective intermediate states are
$$
\bJ_1 = \begin{pmatrix} \bI & \bzero \\ \frac{h}{2}\nabla\bF(\bq_n) & \bI \end{pmatrix}, \qquad
    \bJ_2 = \begin{pmatrix} \bI & h\bI \\ \bzero & \bI \end{pmatrix}, \qquad
    \bJ_3 = \begin{pmatrix} \bI & \bzero \\ \frac{h}{2}\nabla\bF(\bq_{n+1}) & \bI \end{pmatrix}.
$$
Because $\bF = -\nabla V$ with $V \in C^2$, equality of mixed partials makes $\bS = \frac{h}{2}\nabla\bF(\bq_n) = -\frac{h}{2}\nabla^2 V(\bq_n)$ symmetric ($\bS^T = \bS$). Hence
$$
\begin{align*}
    \bJ_1^T \boldsymbol{\Omega} \bJ_1
    &= \begin{pmatrix} \bI & \bS \\ \bzero & \bI \end{pmatrix} \begin{pmatrix} \bzero & \bI \\ -\bI & \bzero \end{pmatrix} \begin{pmatrix} \bI & \bzero \\ \bS & \bI \end{pmatrix}
     = \begin{pmatrix} -\bS + \bS & \bI \\ -\bI & \bzero \end{pmatrix} = \boldsymbol{\Omega}, \\
    \bJ_2^T \boldsymbol{\Omega} \bJ_2
    &= \begin{pmatrix} \bI & \bzero \\ h\bI & \bI \end{pmatrix} \begin{pmatrix} \bzero & \bI \\ -\bI & \bzero \end{pmatrix} \begin{pmatrix} \bI & h\bI \\ \bzero & \bI \end{pmatrix}
     = \begin{pmatrix} \bzero & \bI \\ -\bI & -h\bI + h\bI \end{pmatrix} = \boldsymbol{\Omega},
\end{align*}
$$
and identically $\bJ_3^T \boldsymbol{\Omega} \bJ_3 = \boldsymbol{\Omega}$ using $\frac{h}{2}\nabla\bF(\bq_{n+1})$. By the chain rule, $\bJ = \bJ_3 \bJ_2 \bJ_1$, so
$$
\bJ^T \boldsymbol{\Omega} \bJ = \bJ_1^T \bJ_2^T (\bJ_3^T \boldsymbol{\Omega} \bJ_3) \bJ_2 \bJ_1 = \bJ_1^T (\bJ_2^T \boldsymbol{\Omega} \bJ_2) \bJ_1 = \bJ_1^T \boldsymbol{\Omega} \bJ_1 = \boldsymbol{\Omega}.
$$
Taking determinants yields $(\det\bJ)^2 = 1$ ($|\det\bJ| = 1$); moreover, each unit-diagonal block triangular shear has $\det(\bJ_i) = 1$, so $\det(\bJ) = \det(\bJ_3)\det(\bJ_2)\det(\bJ_1) = 1$.
:::

::: {.exercise .check name="Symplectic geometry of the harmonic oscillator"}
Consider the harmonic oscillator $q' = v$, $v' = -q$ with exact energy $H(q, v) = \frac{1}{2}(q^2 + v^2)$.

1.  Compute the one-step update matrix $\mathbf{M}_{\mathrm{FE}}$ for Forward Euler and show that $\det(\mathbf{M}_{\mathrm{FE}}) = 1 + h^2 > 1$.

2.  Compute the one-step update matrix $\mathbf{M}_{\mathrm{Verlet}}$ for Velocity Verlet (@def-velocity-verlet). Confirm that $\det(\mathbf{M}_{\mathrm{Verlet}}) = 1$, in agreement with @thm-verlet-symplecticity.

3.  For $0<h<2$, show that Velocity Verlet conserves the positive definite quadratic form $\tilde{H}(q, v) = \frac{1}{2}(q^2 + v^2) - \frac{h^2}{8}q^2 = H(q, v) + O(h^2)$.
:::

# Further Exercises

::: {.exercise .derive name="The discrete Gronwall lemma and Forward Euler convergence"}
Let $\by \in C^2[t_0, T]$ solve $\by' = \boldsymbol{f}(t, \by)$ with $\|\boldsymbol{f}(t, \bu) - \boldsymbol{f}(t, \bv)\| \leq L\|\bu - \bv\|$ for some $L > 0$, and assume exact initial data $\be_0 = \bzero$.

1.  Use Taylor’s theorem to show that the one-step defect of Forward Euler satisfies $\|\by(t_{n+1}) - (\by(t_n) + h\boldsymbol{f}(t_n, \by(t_n)))\| \leq \frac{h^2}{2} M_2$, where $M_2 = \max_{t \in [t_0, T]} \|\by''(t)\|$.

2.  Derive the error recurrence $\|\be_{n+1}\| \leq (1 + Lh)\|\be_n\| + \frac{h^2}{2}M_2$.

3.  Apply @lem-discrete-gronwall to establish the global error bound $\|\be_n\| \leq \frac{M_2}{2L}(e^{L(t_n - t_0)} - 1)h$.
:::

::: {.exercise .derive name="Adaptive step size control via embedded Runge–Kutta pairs"}
Starting from the exact state $\by_n = \by(t_n)$, an embedded Runge–Kutta pair computes a lower-order approximation $\by_{n+1}^{[p]}$ (one-step defect $C h^{p+1} + O(h^{p+2})$) and a higher-order approximation $\by_{n+1}^{[p+1]}$ (one-step defect $O(h^{p+2})$) sharing intermediate stages.

1.  Show that the computable local error estimate $\be_{n+1} = \by_{n+1}^{[p+1]} - \by_{n+1}^{[p]}$ satisfies $\|\be_{n+1}\| = \|C\| h^{p+1} + O(h^{p+2})$ (or $C h^{p+1} + O(h^{p+2})$ for scalar $C>0$).

2.  Given error tolerance $\varepsilon$ and current step size $h_{\mathrm{old}}$, derive the optimal step size formula $h_{\mathrm{new}} = s h_{\mathrm{old}} (\varepsilon / \|\be_{n+1}\|)^{1/(p+1)}$ with safety factor $s \in (0, 1)$.

3.  Explain why adaptive solvers reject a step and repeat with smaller $h$ when $\|\be_{n+1}\| > \varepsilon$, and why an implementation may cap the growth factor, for example by $h_{\mathrm{new}}\leq5h_{\mathrm{old}}$. Explain why the numerical cap is a design choice.
:::

::: {#exr-ode-exercises .explore name="Stiffness in a chemical cascade: implicit Euler, trapezoidal rule, and BDF2"}
Consider the stiff scalar initial value problem $\varepsilon y' = -y + \cos(t)$ with $y(0) = 0$ and $\varepsilon = 10^{-4}$ (@def-ode-stiffness).

1.  Verify that the exact solution is
    $$
    y(t) = \frac{1}{1 + \varepsilon^2}\bigl(\cos(t) + \varepsilon\sin(t) - e^{-t/\varepsilon}\bigr),
    $$
    and identify the fast boundary-layer transient $e^{-t/\varepsilon}$ and the slow quasi-steady state $\frac{1}{1+\varepsilon^2}(\cos(t) + \varepsilon\sin(t))$.

2.  Using @thm-rk4-stability, explain why explicit RK4 requires $h \lesssim 2.785 \times 10^{-4}$ throughout the entire simulation, even after the fast transient has decayed to zero.

3.  Using @thm-euler-stability-functions, compare Backward Euler and the Trapezoidal Rule at step size $h = 0.1$ ($z = -h/\varepsilon = -1000$) in the smooth regime. Compute the amplification factors $R_{\mathrm{BE}}(-1000)$ and $R_{\mathrm{TR}}(-1000)$ on the fast mode and explain how L-stability separates their behavior.

4.  *(Bonus: BDF2.)* The two-step backward differentiation formula (BDF2) for a scalar ODE $y' = f(t, y)$ is $\frac{3y_{n+1} - 4y_n + y_{n-1}}{2h} = f(t_{n+1}, y_{n+1})$. Applied to $y' = \lambda y$ with $z = h\lambda$, seeking solutions $y_n = r^n$ yields the characteristic equation $(3 - 2z)r^2 - 4r + 1 = 0$, and the method is stable at $z$ when both roots satisfy $|r| \leq 1$. Compute the roots at $z = -1000$ and as $z \to -\infty$ to show that BDF2 is both stable and strongly damping at $h = 0.1$.
:::

::: reading
Hairer, Nørsett, and Wanner give a careful account of ODE methods and their analysis [@hairer1993]. Dahlquist’s paper is the classical source for the stability barrier for linear multistep methods [@dahlquist1963]. Quarteroni, Sacco, and Saleri provide a broader numerical-analysis reference [@quarteroni2007].
:::
