---
title: 'Numerical Quadrature'
---

Numerical quadrature approximates the definite integral of a continuous function $f : [a, b] \to \fR$ by a finite linear combination of sampled function values:
$$
I(f) = \int_a^b f(x)\,dx \approx Q_n(f) = \sum_{i=0}^n w_i f(x_i).
$$
The points $x_i \in [a, b]$ are the quadrature nodes, and the scalar coefficients $w_i \in \fR$ are the quadrature weights. The design of quadrature rules balances algebraic precision, computational cost, and numerical stability.

# Degree of Exactness and Interpolatory Quadrature

The standard criterion for evaluating a quadrature rule is its algebraic precision, defined by the highest degree of polynomials it integrates without error.

::: example
On $[0, 1]$, suppose we use just the two endpoint values and seek $Q(f) = w_0 f(0) + w_1 f(1)$. Exact integration of $1$ requires $w_0 + w_1 = 1$, and exact integration of $x$ requires $w_1 = 1/2$. Thus $w_0 = w_1 = 1/2$, giving the single-panel trapezoidal rule.
:::

::: {.exercise .check name="Endpoint weights and quadratic test"}
Test the two-point rule from the example on $f(x) = x^2$: is the quadrature value above or below the exact integral? Derive the endpoint weights on a general interval $[a, b]$ in the same way, and relate the result to the area under the line joining $(a, f(a))$ and $(b, f(b))$.
:::

::: {#def-degree-of-exactness name="Degree of Exactness (Algebraic Precision)"}
A quadrature rule $Q_n$ has degree of exactness $m$ if
$$
Q_n(p) = \int_a^b p(x)\,dx \qquad \text{for all } p \in \calP_m,
$$
and there exists at least one polynomial $q \in \calP_{m+1}$ for which $Q_n(q) \neq \int_a^b q(x)\,dx$.
:::

::: {#thm-interpolatory-quadrature name="Interpolatory Quadrature Rules"}
Let $x_0, x_1, \dots, x_n$ be $n+1$ distinct nodes in $[a, b]$. The interpolatory quadrature rule approximates $I(f)$ by integrating the polynomial interpolant $P_n(x) = \sum_{i=0}^n f(x_i) L_i(x)$ in Lagrange form (@def-lagrange-form):
$$
Q_n(f) = \int_a^b P_n(x)\,dx = \sum_{i=0}^n w_i f(x_i), \qquad w_i = \int_a^b L_i(x)\,dx.
$$
Every interpolatory quadrature rule with $n+1$ distinct nodes has degree of exactness at least $n$.
:::

::: proof
By @def-lagrange-form and linearity of integration,
$$
Q_n(f) = \int_a^b P_n(x)\,dx = \sum_{i=0}^n f(x_i) \int_a^b L_i(x)\,dx = \sum_{i=0}^n w_i f(x_i).
$$
For any $p \in \calP_n$, uniqueness of interpolation (@thm-interpolation-existence-uniqueness) gives $P_n = p$, so $Q_n(p) = \int_a^b p(x)\,dx$; hence the degree of exactness is at least $n$.
:::

::: {.exercise .check name="Weight sum and Simpson’s weights"}
1.  Applying @thm-interpolatory-quadrature to $p(x) = 1$, deduce that $\sum_{i=0}^n w_i = b - a$ for every interpolatory quadrature rule on $[a, b]$.

2.  For the nodes $-1, 0, 1$ on $[-1, 1]$, integrate the three Lagrange basis polynomials explicitly to obtain Simpson’s weights $w_0 = 1/3$, $w_1 = 4/3$, $w_2 = 1/3$. Use odd symmetry to explain why this rule is exact for cubics as well as quadratics.
:::

# Peano Kernel Error Representation

A quadrature error $E(f) = \int_a^b f(x)\,dx - Q(f)$ is linear in $f$. If the rule integrates every polynomial of degree at most $m$ exactly, Taylor’s formula with integral remainder expresses the entire error through $f^{(m+1)}$ integrated against a single function—the *Peano kernel*—that depends only on the quadrature rule, not on $f$.

::: {#thm-peano-kernel name="Peano Kernel Theorem"}
Let $a < b$, and let $Q$ be a quadrature rule on $[a, b]$ with error functional $E(f) = \int_a^b f(x)\,dx - Q(f)$. If $E(p) = 0$ for all $p \in \calP_m$, then for every $f \in C^{m+1}[a, b]$,
$$
E(f) = \int_a^b f^{(m+1)}(t) K(t)\,dt,
$$
where the Peano kernel $K(t)$ is defined by applying $E$ with respect to $x$ (holding $t$ fixed) to the truncated power function:
$$
K(t) = \frac{1}{m!} E_x\!\left( (x - t)_+^m \right), \qquad (x - t)_+ = \max(0, x - t).
$$
For $m = 0$, interpret $(x - t)_+^0$ as $1$ when $x > t$ and $0$ when $x \leq t$.

If $K(t)$ does not change sign on $[a, b]$, then there exists $\xi \in (a, b)$ such that
$$
E(f) = \frac{f^{(m+1)}(\xi)}{(m+1)!} E(x^{m+1}).
$$
:::

::: proof
Extending Taylor’s integral remainder about $a$ from $[a, x]$ to $[a, b]$ via $(x - t)_+^m$ gives
$$
f(x) = \sum_{k=0}^m \frac{f^{(k)}(a)}{k!}(x - a)^k + \frac{1}{m!} \int_a^b f^{(m+1)}(t) (x - t)_+^m\,dt.
$$
Applying $E$ annihilates the degree-$m$ Taylor polynomial. Interchanging $E_x$ with integration—by linearity for the finite quadrature sum and Fubini’s theorem over the compact triangle $a \leq t \leq x \leq b$ for the continuous integrand—gives
$$
E(f) = \int_a^b f^{(m+1)}(t) \left[\frac{1}{m!} E_x\!\left((x - t)_+^m\right)\right] dt = \int_a^b f^{(m+1)}(t) K(t)\,dt.
$$

Now assume $K$ does not change sign on $[a, b]$ (if $K \equiv 0$, both sides vanish for any $\xi \in (a, b)$). Since $K$ is piecewise continuous and not identically zero, $|K| > 0$ on some nonempty open subinterval $J \subset (a, b)$, so $\int_a^b |K(t)|\,dt > 0$. The weighted average
$$
\mu = \frac{\int_a^b f^{(m+1)}(t) |K(t)|\,dt}{\int_a^b |K(t)|\,dt}
$$
lies between $m_0 = \min_{[a, b]} f^{(m+1)}$ and $M_0 = \max_{[a, b]} f^{(m+1)}$. If $m_0 < \mu < M_0$, the Intermediate Value Theorem gives $\xi \in (a, b)$ with $f^{(m+1)}(\xi) = \mu$; if $\mu = m_0$ (or symmetrically $\mu = M_0$), then $\int_a^b (f^{(m+1)}(t) - m_0)|K(t)|\,dt = 0$ forces $f^{(m+1)} \equiv \mu$ on $J$, so any $\xi \in J$ works. Thus $E(f) = f^{(m+1)}(\xi) \int_a^b K(t)\,dt$. Testing $f(x) = x^{m+1}$ gives $\int_a^b K(t)\,dt = E(x^{m+1})/(m+1)!$.
:::

::: {.exercise .derive name="Peano kernel of the trapezoidal rule"}
Consider the single-panel trapezoidal rule on $[0, h]$ with error functional $E(f) = \int_0^h f(x)\,dx - \frac{h}{2}[f(0) + f(h)]$.

1.  Show that $E(1) = 0$ and $E(x) = 0$, so $m = 1$.

2.  Evaluate the Peano kernel $K(t) = E_x((x - t)_+) = \int_0^h (x - t)_+\,dx - \frac{h}{2}[(0 - t)_+ + (h - t)_+]$.

3.  Show that $K(t) = \frac{1}{2} t(t - h) \leq 0$ for all $t \in [0, h]$.

4.  Apply @thm-peano-kernel to compute $\int_0^h K(t)\,dt = -\frac{h^3}{12}$ and recover the single-panel error $-\frac{h^3}{12} f''(\xi)$.
:::

# Newton–Cotes Formulas and Composite Rules

Newton–Cotes rules are interpolatory quadrature formulas built on equally spaced nodes. Because high-order single-panel Newton–Cotes rules suffer from negative weights and Runge’s phenomenon ([Polynomial and Spline Interpolation](interpolation.md)), practical computations apply low-order rules on small subintervals of uniform width $h = (b - a)/N$.

::: {#def-composite-rules name="Composite Trapezoidal and Simpson’s Rules"}
Dividing $[a, b]$ ($a < b$) into $N \geq 1$ subintervals of uniform width $h = (b - a)/N$ with grid points $x_j = a + jh$:

1.  The **Composite Trapezoidal Rule** is
    $$
    T_N(f) = h \left[ \frac{f(a) + f(b)}{2} + \sum_{j=1}^{N-1} f(x_j) \right].
    $$

2.  For an even number of panels $N$, the **Composite Simpson’s Rule** is
    $$
    \begin{align*}
            S_N(f) = \frac{h}{3} \left[ f(x_0) + 4\sum_{\substack{j=1 \\ j \text{ odd}}}^{N-1} f(x_j) + 2\sum_{\substack{j=2 \\ j \text{ even}}}^{N-2} f(x_j) + f(x_N) \right].
        \end{align*}
    $$
:::

::: {#thm-composite-error-formulas name="Composite Error Formulas"}
Let $a < b$, and let $T_N$ and $S_N$ be the composite rules from @def-composite-rules with $h = (b - a)/N$.

1.  If $f \in C^2[a, b]$, then there exists $\xi_T \in (a, b)$ such that
    $$
    I(f) - T_N(f) = -\frac{b - a}{12} h^2 f''(\xi_T).
    $$

2.  If $N$ is even and $f \in C^4[a, b]$, then there exists $\xi_S \in (a, b)$ such that
    $$
    I(f) - S_N(f) = -\frac{b - a}{180} h^4 f^{(4)}(\xi_S).
    $$
:::

::: proofmap
Integrate the panel Cauchy remainder for $T_N$, apply the degree-$3$ Peano kernel on $[-1, 1]$ for $S_N$, and average over panels.
:::

::: proof
On panel $[x_j, x_{j+1}]$, @thm-interpolation-error-cauchy gives $f(x) - P_1(x) = \frac{1}{2} f''(\xi_j(x))(x - x_j)(x - x_{j+1})$. Since $(x - x_j)(x - x_{j+1}) \leq 0$ with integral $-h^3/6$, bounding $f''(\xi_j(x))$ by $\min/\max_{[x_j, x_{j+1}]} f''$ (avoiding any continuity assumption on $\xi_j$) and applying the Intermediate Value Theorem to $f''$ gives $\mu_j \in (x_j, x_{j+1})$ with panel error $-\frac{h^3}{12} f''(\mu_j)$. Summing over $N$ panels and applying the Intermediate Value Theorem to $\frac{1}{N}\sum_{j=0}^{N-1} f''(\mu_j) = f''(\xi_T)$ gives
$$
I(f) - T_N(f) = -\frac{h^3}{12} \sum_{j=0}^{N-1} f''(\mu_j) = -\frac{N h^3}{12} f''(\xi_T) = -\frac{b - a}{12} h^2 f''(\xi_T).
$$

On $[-1, 1]$, Simpson’s rule $Q(g) = \frac{1}{3}g(-1) + \frac{4}{3}g(0) + \frac{1}{3}g(1)$ is exact on $\calP_3$, so @thm-peano-kernel ($m = 3$) gives Peano kernel
$$
K(t)
    = \frac{1}{6}\!\left[\int_t^1 (x - t)^3\,dx - \frac{4}{3}(-t)_+^3 - \frac{1}{3}(1 - t)^3\right]
    = -\frac{(1 - |t|)^3(1 + 3|t|)}{72} \leq 0, \qquad t \in [-1, 1],
$$
with $\int_{-1}^1 K(t)\,dt = -1/90$, giving error $-\frac{1}{90} g^{(4)}(\tilde{\mu})$ for some $\tilde{\mu} \in (-1, 1)$. On each double panel $[x_{2j}, x_{2j+2}]$ ($c_j = x_{2j+1}$), substituting $x = c_j + ht$ contributes Jacobian $h$ and derivative factor $h^4$, yielding error $-\frac{h^5}{90} f^{(4)}(\mu_j)$ with $\mu_j \in (x_{2j}, x_{2j+2})$. Summing over $N/2$ double panels and averaging via the Intermediate Value Theorem gives $\xi_S \in (a, b)$ with
$$
I(f) - S_N(f) = -\frac{h^5}{90} \sum_{j=0}^{N/2 - 1} f^{(4)}(\mu_j) = -\frac{(N/2) h^5}{90} f^{(4)}(\xi_S) = -\frac{b - a}{180} h^4 f^{(4)}(\xi_S).
$$
:::

::: {.exercise .check name="Simpson kernel verification and single-panel tests"}
Verify the closed form $K(t) = -(1 - |t|)^3(1 + 3|t|)/72$ from the proof of @thm-composite-error-formulas separately for $t \geq 0$ and $t \leq 0$, and check that $\int_{-1}^1 K(t)\,dt = -1/90$. Then test the single-panel formulas on $f(x) = x^2$ for the trapezoidal rule and $f(x) = x^4$ for Simpson’s rule, confirming both the sign and the power of $h$.
:::

# Gauss–Legendre Quadrature

Newton–Cotes rules fix equispaced nodes and optimize only the weights. Gaussian quadrature optimizes both the nodes $x_1, \dots, x_p$ and the weights $w_1, \dots, w_p$, providing $2p$ degrees of freedom to maximize the degree of exactness.

We construct orthogonal polynomials for the unweighted integral on $[-1, 1]$ by applying the Gram–Schmidt process (@thm-gram-schmidt-algorithms) to the monomials $1, x, x^2, \dots$ under the inner product $\langle p, q \rangle = \int_{-1}^1 p(x) q(x)\,dx$, yielding the *Legendre polynomials* $P_p$ (up to normalization). Orthogonality annihilates part of the quadrature error without adding more nodes.

::: {.exercise .derive name="Two-point Gauss–Legendre rule via Gram–Schmidt"}
Apply Gram–Schmidt under $\langle p, q \rangle = \int_{-1}^1 p(x) q(x)\,dx$ to $1, x, x^2$ (leaving norms arbitrary) and show that the degree-$2$ orthogonal polynomial is proportional to $x^2 - 1/3$. Using its roots $\pm 1/\sqrt{3}$ together with exactness on $1$ and $x$, derive the two-point Gauss–Legendre rule and verify that it integrates $x^3$ exactly.
:::

::: {#lem-legendre-roots name="Roots of Orthogonal Polynomials"}
For any integer $p \geq 1$, let $P_p(x)$ be the degree-$p$ Legendre polynomial orthogonal on $[-1, 1]$ with respect to weight $w(x) \equiv 1$:
$$
\int_{-1}^1 P_p(x) q(x)\,dx = 0 \qquad \text{for all } q \in \calP_{p-1}.
$$
Then $P_p(x)$ has exactly $p$ distinct real roots, all simple and all lying in the open interval $(-1, 1)$.
:::

::: proof
Let $x_1, \dots, x_k \in (-1, 1)$ be the distinct sign-change points (odd-multiplicity roots) of $P_p$. Since $p \geq 1$, $\int_{-1}^1 P_p(x)\,dx = 0$ and $P_p \not\equiv 0$ is continuous, so $k \geq 1$.

If $k < p$, set $q(x) = \prod_{j=1}^k (x - x_j) \in \calP_k$. Then $P_p q$ changes sign nowhere on $[-1, 1]$ (both factors flip at each $x_j$; all other roots of $P_p$ have even multiplicity) and vanishes only finitely often, so $\int_{-1}^1 P_p(x) q(x)\,dx \neq 0$. Yet $\deg q = k \leq p - 1$ requires $\int_{-1}^1 P_p q\,dx = 0$, a contradiction. Hence $k \geq p$; since $\deg P_p = p$, we have $k = p$, so all $p$ roots are simple, distinct, real, and lie in $(-1, 1)$.
:::

::: {#thm-gauss-legendre-fundamental name="Fundamental Theorem of Gaussian Quadrature"}
Let $p \geq 1$, let $x_1, \dots, x_p \in (-1, 1)$ be the roots of the degree-$p$ Legendre polynomial $P_p(x)$ from @lem-legendre-roots, and let $w_i = \int_{-1}^1 L_i(x)\,dx$ be the corresponding interpolatory weights. The $p$-point Gauss–Legendre quadrature rule
$$
\int_{-1}^1 f(x)\,dx \approx \sum_{i=1}^p w_i f(x_i)
$$
has degree of exactness $2p - 1$. No $p$-point quadrature rule on $[-1, 1]$ can achieve a degree of exactness higher than $2p - 1$. Furthermore, all weights are strictly positive: $w_i > 0$ for every $i = 1, \dots, p$.
:::

::: proofmap
Divide $f \in \calP_{2p-1}$ by $P_p$ for exactness, test $\prod_{i=1}^p (x - \tilde{x}_i)^2$ for optimality, and integrate $L_i^2$ for weight positivity.
:::

::: proof
Given $f \in \calP_{2p-1}$, polynomial division yields $f = q P_p + r$ with $q, r \in \calP_{p-1}$. Orthogonality gives $\int_{-1}^1 q P_p\,dx = 0$, and $P_p(x_i) = 0$ gives $f(x_i) = r(x_i)$; since the rule is interpolatory on $p$ distinct nodes (@thm-interpolatory-quadrature),
$$
\sum_{i=1}^p w_i f(x_i) = \sum_{i=1}^p w_i r(x_i) = \int_{-1}^1 r(x)\,dx = \int_{-1}^1 f(x)\,dx.
$$

For any $p$-point rule with nodes $\tilde{x}_1, \dots, \tilde{x}_p$ and weights $\tilde{w}_i$, the polynomial $g(x) = \prod_{i=1}^p (x - \tilde{x}_i)^2 \in \calP_{2p}$ is nonnegative and not identically zero, so $\int_{-1}^1 g(x)\,dx > 0$ while $\sum_{i=1}^p \tilde{w}_i g(\tilde{x}_i) = 0$; hence degree $2p$ is unattainable.

Finally, each $L_i^2 \in \calP_{2p-2}$ is nonnegative with $L_i^2(x_i) = 1$; exactness on $\calP_{2p-1}$ yields [@stoerbulirsch2002]
$$
0 < \int_{-1}^1 L_i^2(x)\,dx = \sum_{j=1}^p w_j L_i^2(x_j) = w_i, \qquad i = 1, \dots, p.
$$
:::

# Richardson Extrapolation and Romberg Integration

When the error of a numerical method admits an asymptotic expansion in powers of $h$, Richardson extrapolation algebraically cancels leading error terms by combining approximations computed on nested grids.

::: {#thm-romberg-integration name="Euler–Maclaurin Summation and Romberg Integration"}
Let $a < b$, $m \geq 1$, and $f \in C^{2m+2}[a, b]$. The composite trapezoidal rule $T(h) = T_N(f)$ with $h = (b - a)/N$ satisfies the Euler–Maclaurin asymptotic expansion
$$
T(h) = I(f) + c_2 h^2 + c_4 h^4 + \dots + c_{2m} h^{2m} + O(h^{2m+2}),
$$
where $c_{2k} = \frac{B_{2k}}{(2k)!}[f^{(2k-1)}(b) - f^{(2k-1)}(a)]$ and $B_{2k}$ are the Bernoulli numbers (for example, $B_2 = 1/6$ and $B_4 = -1/30$). Romberg integration defines the tableau for $h_k = (b - a)/2^k$ by
$$
R(k, 0) = T(h_k), \qquad R(k, j) = \frac{4^j R(k, j-1) - R(k-1, j-1)}{4^j - 1} \quad (1 \leq j \leq k).
$$
For each fixed $1 \leq j \leq m$, column $j$ (defined for $k \geq j$) achieves order $O(h_k^{2j+2})$.
:::

::: proof
Taking the Euler–Maclaurin expansion of $T(h)$ from [@stoerbulirsch2002], we show by induction on $j \in \{0, \dots, m\}$ that for all $k \geq j$,
$$
R(k, j) = I(f) + \sum_{\ell=j+1}^{m} d_{2\ell}^{(j)} h_k^{2\ell} + O(h_k^{2m+2}),
$$
with $d_{2\ell}^{(j)}$ independent of $k$ (sum empty for $j = m$). The base case $j = 0$ is the Euler–Maclaurin expansion with $d_{2\ell}^{(0)} = c_{2\ell}$.

Assuming the expansion for $j - 1$, substituting $h_{k-1} = 2 h_k$ gives $h_{k-1}^{2\ell} = 4^\ell h_k^{2\ell}$, so for $k \geq j$,
$$
R(k, j)
    = \frac{4^j R(k, j-1) - R(k-1, j-1)}{4^j - 1}
    = I(f) + \sum_{\ell=j}^{m} \frac{4^j - 4^\ell}{4^j - 1} d_{2\ell}^{(j-1)} h_k^{2\ell} + O(h_k^{2m+2}).
$$
The $\ell = j$ term vanishes; setting $d_{2\ell}^{(j)} = \frac{4^j - 4^\ell}{4^j - 1} d_{2\ell}^{(j-1)}$ ($j + 1 \leq \ell \leq m$) completes the induction and gives $R(k, j) = I(f) + O(h_k^{2j+2})$.
:::

# Periodic Functions and Spectral Convergence

::: {#thm-periodic-trapezoidal-spectral name="Spectral Accuracy of the Trapezoidal Rule on Periodic Domains"}
Let $f$ be a smooth, $2\pi$-periodic function on $\fR$. All endpoint derivative differences in the Euler–Maclaurin expansion of @thm-romberg-integration vanish identically:
$$
f^{(2k-1)}(2\pi) - f^{(2k-1)}(0) = 0 \qquad \text{for all } k \geq 1,
$$
so every algebraic error coefficient $c_{2k}$ vanishes and the error decays faster than any power of $1/N$.

Moreover, if $f$ extends to a $2\pi$-periodic function that is analytic and bounded by $M$ in a strip $\{z \in \fC : |\operatorname{Im}(z)| < d\}$ with $d > 0$, then its Fourier coefficients satisfy $|\hat{f}_k| \leq M e^{-d|k|}$ for all $k \in \fZ$, and the composite trapezoidal rule converges exponentially:
$$
|I(f) - T_N(f)| \leq \frac{4\pi M}{1 - e^{-d}} e^{-dN} = O(e^{-dN}).
$$
:::

::: proofmap
Shift the Fourier contour into $|\operatorname{Im}(z)| < d$ for $|\hat{f}_k|$, isolate aliased modes $k = mN$ in $T_N(f)$, and sum the geometric tail.
:::

::: proof
By $2\pi$-periodicity, $f^{(r)}(2\pi) = f^{(r)}(0)$ for all $r \geq 0$, so every $c_{2k}$ in @thm-romberg-integration vanishes and $|I(f) - T_N(f)| = O(N^{-2m-2})$ for every $m \geq 1$.

Now assume $f$ is analytic with $|f(z)| \leq M$ in $|\operatorname{Im}(z)| < d$. For $k > 0$ and $0 < d' < d$, apply Cauchy’s integral theorem to $f(z)e^{-ikz}$ on the rectangle with vertices $0, 2\pi, 2\pi - id', -id'$; the vertical sides cancel by $2\pi$-periodicity, leaving
$$
\hat{f}_k = \frac{1}{2\pi} \int_0^{2\pi} f(x) e^{-ikx}\,dx = \frac{1}{2\pi} \int_0^{2\pi} f(x - id') e^{-ik(x - id')}\,dx.
$$
Since $|f(x - id')| \leq M$ and $|e^{-ik(x - id')}| = e^{-kd'}$, we get $|\hat{f}_k| \leq M e^{-kd'}$. Shifting upward to $x + id'$ for $k < 0$ (and noting $k = 0$ directly), then letting $d' \uparrow d$, gives $|\hat{f}_k| \leq M e^{-d|k|}$ for all $k \in \fZ$.

Thus $f(x) = \sum_{k=-\infty}^\infty \hat{f}_k e^{ikx}$ converges absolutely and uniformly on $\fR$ with $I(f) = 2\pi \hat{f}_0$. On $[0, 2\pi]$ with $x_j = 2\pi j/N$, $f(0) = f(2\pi)$ merges the endpoint half-weights in @def-composite-rules:
$$
T_N(f) = \frac{2\pi}{N} \sum_{j=0}^{N-1} f(x_j)
    = 2\pi \sum_{k=-\infty}^\infty \hat{f}_k \left(\frac{1}{N} \sum_{j=0}^{N-1} e^{2\pi i jk/N}\right)
    = 2\pi \sum_{m=-\infty}^\infty \hat{f}_{mN},
$$
since the inner sum equals $1$ when $N \mid k$, and $(1 - r^N)/(1 - r) = 0$ with $r = e^{2\pi i k/N} \neq 1$ otherwise. Hence $I(f) - T_N(f) = -2\pi \sum_{m \neq 0} \hat{f}_{mN}$; since $1 - e^{-dN} \geq 1 - e^{-d} > 0$ for $N \geq 1$,
$$
|I(f) - T_N(f)| \leq 4\pi M \sum_{m=1}^\infty e^{-dmN} = \frac{4\pi M e^{-dN}}{1 - e^{-dN}} \leq \frac{4\pi M}{1 - e^{-d}} e^{-dN}.
$$
:::

# Further Exercises

::: {.exercise .derive name="Method of undetermined coefficients"}
Find the nodes and weights for a symmetric 3-point rule on $[-1, 1]$ of the form $\int_{-1}^1 f(x)\,dx \approx w_0 f(-\alpha) + w_1 f(0) + w_2 f(\alpha)$.

1.  For fixed $\alpha = 1$, enforce exactness for $f(x) = 1, x, x^2$ to derive the weights of Simpson’s rule: $w_0 = 1/3$, $w_1 = 4/3$, $w_2 = 1/3$.

2.  Let $\alpha$ be a free parameter. Enforce exactness for $f(x) = 1, x^2, x^4$ to obtain the three-point Gauss–Legendre rule: $\alpha = \sqrt{3/5}$, $w_0 = w_2 = 5/9$, and $w_1 = 8/9$. Use symmetry to establish exactness for odd powers, then test $x^6$ to determine the degree of exactness.

3.  Compare the degree of exactness of both rules against @thm-gauss-legendre-fundamental.
:::

::: {.exercise .compute name="Romberg tableau construction"}
Approximate the integral $I = \int_0^1 e^{-x^2}\,dx$ using @thm-romberg-integration.

1.  Compute $T(h)$ for $h = 1, 1/2, 1/4$ using the composite trapezoidal rule.

2.  Construct the first three rows of the Romberg tableau to evaluate $R(1, 1)$, $R(2, 1)$, and $R(2, 2)$.

3.  Confirm that $R(1, 1)$ matches composite Simpson’s rule with $N = 2$.
:::

::: {.exercise .compute name="Change of interval and Gaussian quadrature"}
Let $\int_a^b f(t)\,dt$ be an integral on an arbitrary interval $[a, b]$.

1.  Derive the affine substitution $t(x) = \frac{b - a}{2} x + \frac{a + b}{2}$ mapping $x \in [-1, 1]$ to $t \in [a, b]$.

2.  Transform the 2-point Gauss–Legendre rule to $[0, 3]$ and approximate $\int_0^3 \sqrt{1 + t^3}\,dt$.

3.  Compare the result with Simpson’s rule, which uses three evaluations rather than two. Report both the error and the evaluation count.
:::

::: {#exr-quadrature-exercises .explore name="Spectral accuracy on periodic integrals"}
Consider the integral $I = \int_0^{2\pi} \frac{dx}{2 + \cos x} = \frac{2\pi}{\sqrt{3}}$.

1.  Identify the complex poles of $f(z) = \frac{1}{2 + \cos z}$ by solving $\cos z = -2$.

2.  Determine the half-width $d > 0$ of the strip of analyticity around the real axis.

3.  Evaluate $T_N(f)$ for $N = 4, 8, 16$, and confirm that $|I - T_N(f)|$ decays at the rate $e^{-dN}$ predicted by @thm-periodic-trapezoidal-spectral.
:::

::: reading
Stoer and Bulirsch give a classical numerical-analysis treatment of interpolation and quadrature [@stoerbulirsch2002]. Trefethen is especially useful for polynomial approximation, and de Boor for splines [@trefethen2013; @deboor2001]. The short paper by Clenshaw and Curtis is a good example of an algorithmic quadrature paper that remains approachable [@clenshawcurtis1960].
:::
