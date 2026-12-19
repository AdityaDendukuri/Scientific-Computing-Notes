---
title: 'Polynomial and Spline Interpolation'
---

Suppose a function is known only through sampled values at a finite set of points. To estimate values between those points, we construct a simple function that agrees exactly with the data. Interpolation differs from least squares, which allows a nonzero residual at the data points. Two distinct points determine a line; here we study how $n+1$ distinct points determine a polynomial of degree at most $n$, how the error depends on node placement, and how piecewise cubic splines avoid high-degree oscillation.

::: example
To fit a quadratic $P_2(x) = c_0 + c_1 x + c_2 x^2$ through $(0, 1)$, $(1, 2)$, and $(2, 5)$, imposing $P_2(x_i) = y_i$ yields the $3 \times 3$ linear system
$$
\begin{pmatrix}
        1 & 0 & 0 \\
        1 & 1 & 1 \\
        1 & 2 & 4
    \end{pmatrix}
    \begin{pmatrix} c_0 \\ c_1 \\ c_2 \end{pmatrix}
    =
    \begin{pmatrix} 1 \\ 2 \\ 5 \end{pmatrix},
$$
whose unique solution is $(c_0, c_1, c_2)^T = (1, 0, 1)^T$, giving $P_2(x) = 1 + x^2$. As the degree grows, solving this system in the monomial basis becomes both expensive and ill-conditioned.
:::

# Existence, Uniqueness, and the Vandermonde Matrix

::: {#thm-interpolation-existence-uniqueness name="Existence and Uniqueness of the Interpolating Polynomial"}
Let $x_0, x_1, \dots, x_n$ be $n+1$ pairwise distinct real numbers, and let $y_0, y_1, \dots, y_n \in \fR$. There exists a unique polynomial $P_n \in \calP_n$ of degree at most $n$ such that $P_n(x_i) = y_i$ for all $i = 0, 1, \dots, n$.
:::

::: proof
If $P_n, Q_n \in \calP_n$ both interpolate the data, then $R = P_n - Q_n \in \calP_n$ has $n+1$ distinct roots $x_0, \dots, x_n$, forcing $R \equiv 0$ and $P_n = Q_n$.

For existence, writing $P_n(x) = \sum_{j=0}^n c_j x^j$ turns $P_n(x_i) = y_i$ into the square system $\bV\bc = \by$, where the *Vandermonde matrix* $\bV \in \fR^{(n+1)\times(n+1)}$ has entries $V_{ij} = x_i^j$ ($0 \leq i, j \leq n$). If $\bV\bc = \bzero$, the polynomial $\sum_{j=0}^n c_j x^j$ vanishes at $n+1$ distinct points, so $\bc = \bzero$. Hence $\mathcal{N}(\bV) = \{\bzero\}$, so $\bV$ is invertible by @cor-square-invertibility, giving a solution $\bc$ for every $\by \in \fR^{n+1}$.
:::

::: {.remark name="Monomial basis conditioning"}
Although the Vandermonde matrix proves existence, solving $\bV\bc = \by$ in the monomial basis is numerically fragile: its condition number grows rapidly with degree because the columns $1, x, x^2, \dots$ become nearly parallel on an interval. Better polynomial bases avoid forming $\bV$.
:::

# The Lagrange Form

::: {#def-lagrange-form name="Lagrange Basis Polynomials"}
Given $n+1$ distinct nodes $x_0, x_1, \dots, x_n$, the $i$-th Lagrange basis polynomial $L_i \in \calP_n$ is
$$
\begin{align*}
    L_i(x) = \prod_{\substack{j=0 \\ j \neq i}}^n \frac{x - x_j}{x_i - x_j}, \qquad i = 0, 1, \dots, n.
\end{align*}
$$
Each basis polynomial satisfies $L_i(x_j) = \delta_{ij}$, and the unique interpolating polynomial is
$$
P_n(x) = \sum_{i=0}^n y_i L_i(x).
$$
:::

::: example
For the data $(-1, 1)$, $(0, 0)$, and $(1, 1)$ at $x_0 = -1, x_1 = 0, x_2 = 1$,
$$
L_0(x) = \frac{x(x - 1)}{2}, \qquad
    L_1(x) = 1 - x^2, \qquad
    L_2(x) = \frac{x(x + 1)}{2},
$$
so $P_2(x) = 1 \cdot L_0(x) + 0 \cdot L_1(x) + 1 \cdot L_2(x) = x^2$.
:::

::: {.exercise .derive name="Lagrange basis identities"}
Verify directly from @def-lagrange-form that $L_i(x_j) = \delta_{ij}$. Use @thm-interpolation-existence-uniqueness to show that $\sum_{i=0}^n L_i(x) = 1$ for all $n \geq 0$ and $\sum_{i=0}^n x_i L_i(x) = x$ for all $n \geq 1$.
:::

::: {.exercise .check name="Vandermonde versus Lagrange on three points"}
For the data $(0, 1)$, $(1, 3)$, and $(3, 2)$, construct the interpolating quadratic first by solving the $3 \times 3$ Vandermonde system and then via the Lagrange basis of @def-lagrange-form. Verify that both forms agree.
:::

# The Interpolation Error Formula and Runge’s Phenomenon

::: {#thm-interpolation-error-cauchy name="Cauchy Remainder Error Theorem"}
Let $a < b$, let $f \in C^{n+1}[a, b]$, and let $P_n \in \calP_n$ interpolate $f$ at $n+1$ distinct nodes $x_0, x_1, \dots, x_n \in [a, b]$. For each $x \in [a, b]$, there exists $\xi_x \in (a, b)$ such that
$$
f(x) - P_n(x) = \frac{f^{(n+1)}(\xi_x)}{(n+1)!} \omega_{n+1}(x), \qquad \omega_{n+1}(x) = \prod_{j=0}^n (x - x_j).
$$
:::

::: proof
If $x = x_i$, both sides vanish. Otherwise fix $x \in [a, b] \setminus \{x_0, \dots, x_n\}$, set $\lambda = (f(x) - P_n(x))/\omega_{n+1}(x)$, and define
$$
g(t) = f(t) - P_n(t) - \lambda \omega_{n+1}(t) \in C^{n+1}[a, b].
$$
Since $g$ vanishes at the $n+2$ distinct points $x_0, \dots, x_n, x$, applying Rolle’s theorem $n+1$ times gives $\xi_x \in (a, b)$ with $g^{(n+1)}(\xi_x) = 0$. Because $P_n^{(n+1)} \equiv 0$ and $\omega_{n+1}^{(n+1)} \equiv (n+1)!$, we get $f^{(n+1)}(\xi_x) - \lambda (n+1)! = 0$, yielding $\lambda = f^{(n+1)}(\xi_x)/(n+1)!$.
:::

Defining $\|g\|_\infty = \max_{x \in [a, b]} |g(x)|$, @thm-interpolation-error-cauchy gives the uniform bound
$$
\|f - P_n\|_\infty \leq \frac{\|f^{(n+1)}\|_\infty}{(n+1)!} \|\omega_{n+1}\|_\infty.
$$
The first factor depends only on the smoothness of $f$; the nodal factor $\|\omega_{n+1}\|_\infty$ depends only on where the nodes are placed.

::: {.remark name="Runge phenomenon"}
On $[-1, 1]$, interpolating $f(x) = 1/(1 + 25x^2)$ at equally spaced nodes produces growing oscillations near $\pm 1$ with $\lim_{n \to \infty} \|f - P_n\|_\infty = \infty$, even though $f$ is smooth everywhere on $\fR$ [@trefethen2013]. Clustering the nodes toward the endpoints eliminates this blowup.
:::

# Chebyshev Polynomials and Nodes {#sec-chebyshev-theory}

To make the nodal factor $\|\omega_n\|_\infty$ as small as possible on $[-1, 1]$, we choose the roots of the Chebyshev polynomials. These same polynomials also control the worst-case convergence bounds for Lanczos and Conjugate Gradient in Chapters 4 and 6.

::: {#def-cheb-polynomial name="Chebyshev Polynomials"}
For each integer $k \geq 0$, the $k$-th *Chebyshev polynomial of the first kind* is defined on $[-1, 1]$ by
$$
T_k(x) = \cos(k \arccos x), \qquad x \in [-1, 1],
$$
so $T_k(\cos\theta) = \cos(k\theta)$ for $\theta \in [0, \pi]$, and $|T_k(x)| \leq 1$ on $[-1, 1]$.
:::

::: {#lem-cheb-recurrence name="Three-Term Recurrence and Hyperbolic Form"}
The Chebyshev polynomials satisfy $T_0(x) = 1$, $T_1(x) = x$, and the three-term recurrence
$$
T_{k+1}(x) = 2x T_k(x) - T_{k-1}(x), \qquad k \geq 1.
$$
In particular, $T_k$ is a polynomial of degree $k$ with leading coefficient $2^{k-1}$ for all $k \geq 1$. Extended to all $x \in \fR$ by the recurrence, $T_k$ satisfies $T_k(x) = \cosh(k \operatorname{arccosh} x)$ for every $x \geq 1$.
:::

::: proof
Setting $x = \cos\theta$, the trigonometric identity $\cos((k+1)\theta) + \cos((k-1)\theta) = 2\cos\theta\cos(k\theta)$ gives $T_{k+1}(x) + T_{k-1}(x) = 2x T_k(x)$. Since $T_0(x) = 1$ and $T_1(x) = x$, strong induction shows $\deg T_k = k$ with leading coefficient $2 \cdot 2^{k-2} = 2^{k-1}$ for $k \geq 1$.

For $x = \cosh\phi \geq 1$, the functions $H_k(x) = \cosh(k\phi)$ satisfy $H_0(x) = 1$, $H_1(x) = x$, and the identical recurrence $H_{k+1}(x) + H_{k-1}(x) = 2\cosh\phi\cosh(k\phi) = 2x H_k(x)$, so $T_k(x) = \cosh(k\operatorname{arccosh} x)$ for all $x \geq 1$.
:::

::: {#thm-cheb-minimax name="Chebyshev Nodes and the Minimax Property"}
Let $n \geq 1$. The $n$ roots of $T_n(x)$ on $(-1, 1)$ are the *Chebyshev nodes*
$$
x_j = \cos\!\left(\frac{2j - 1}{2n}\pi\right), \qquad j = 1, \dots, n,
$$
whose monic nodal polynomial is $\omega_n(x) = \prod_{j=1}^n (x - x_j) = 2^{1-n} T_n(x)$. Among all monic polynomials $q \in \widetilde{\calP}_n$ of degree $n$, $2^{1-n} T_n$ uniquely minimizes the uniform norm on $[-1, 1]$:
$$
\min_{q \in \widetilde{\calP}_n} \|q\|_\infty = \|2^{1-n} T_n\|_\infty = 2^{1-n}.
$$
:::

::: proof
On $(0, \pi)$, $\cos(n\theta) = 0$ precisely at $\theta_j = \frac{2j-1}{2n}\pi$ ($j = 1, \dots, n$), giving $n$ distinct roots $x_j = \cos\theta_j \in (-1, 1)$. Since $T_n$ has degree $n$ and leading coefficient $2^{n-1}$ (@lem-cheb-recurrence), $\omega_n(x) = 2^{1-n} T_n(x)$, and $\|2^{1-n} T_n\|_\infty = 2^{1-n}$ because $|T_n(\cos\theta)| = |\cos(n\theta)| \leq 1$ with $T_n(1) = 1$.

Now let $m(x) = 2^{1-n} T_n(x)$, which alternates in sign at the $n+1$ points $y_j = \cos(j\pi/n)$ ($j = 0, \dots, n$) with $m(y_j) = 2^{1-n}(-1)^j$. If some $q \in \widetilde{\calP}_n$ satisfied $\|q\|_\infty < 2^{1-n}$, then $r = m - q \in \calP_{n-1}$ would satisfy $(-1)^j r(y_j) = 2^{1-n} - (-1)^j q(y_j) > 0$ for all $j = 0, \dots, n$. By the Intermediate Value Theorem, $r$ would have at least $n$ zeros in $(-1, 1)$, forcing $r \equiv 0$, a contradiction. (Uniqueness of the minimizer follows similarly from Lagrange interpolation at $y_0, \dots, y_n$; see [@trefethen2013].)
:::

::: {.remark name="Mapping to an arbitrary interval"}
To place Chebyshev nodes on $[a, b]$, map $t \in [-1, 1]$ affinely via $x = \frac{a+b}{2} + \frac{b-a}{2} t$. Scaling rescales the monic nodal polynomial norm to $\frac{(b-a)^n}{2^{2n-1}}$.
:::

# Piecewise Polynomials: Natural Cubic Splines

Instead of fitting one global polynomial of high degree, piecewise interpolation fits a low-degree polynomial on each subinterval $[x_i, x_{i+1}]$. A *cubic spline* uses a cubic on each interval and matches values, first derivatives, and second derivatives across interior knots.

::: {#def-cubic-spline name="Cubic Spline Interpolant"}
Given $n \geq 1$, knots $a = x_0 < x_1 < \dots < x_n = b$, and values $y_0, \dots, y_n \in \fR$, a *cubic spline* $S$ satisfies:

1.  On each $[x_i, x_{i+1}]$, $S(x) = S_i(x)$ is a polynomial of degree at most $3$.

2.  $S(x_i) = y_i$ for $i = 0, \dots, n$.

3.  $S$, $S'$, and $S''$ are continuous on $[a, b]$.

A *natural cubic spline* imposes the two endpoint conditions $S''(x_0) = S''(x_n) = 0$.
:::

::: {#thm-tridiagonal-spline-system name="The Natural Cubic Spline System"}
Let $n \geq 2$, $h_i = x_{i+1} - x_i > 0$, and $M_i = S''(x_i)$ with $M_0 = M_n = 0$. Continuity of $S'$ at the interior knots $x_1, \dots, x_{n-1}$ is equivalent to the $(n-1) \times (n-1)$ symmetric positive definite tridiagonal linear system
$$
h_{i-1} M_{i-1} + 2(h_{i-1} + h_i) M_i + h_i M_{i+1} = 6 \left( \frac{y_{i+1} - y_i}{h_i} - \frac{y_i - y_{i-1}}{h_{i-1}} \right), \qquad i = 1, \dots, n-1.
$$
It has a unique solution computable in $O(n)$ operations by the Thomas algorithm (@def-thomas) or tridiagonal Cholesky (@thm-cholesky).
:::

::: proof
On $[x_i, x_{i+1}]$, $S_i''$ is linear between $M_i$ and $M_{i+1}$:
$$
S_i''(x) = M_i \frac{x_{i+1} - x}{h_i} + M_{i+1} \frac{x - x_i}{h_i}.
$$
Integrating twice and imposing $S_i(x_i) = y_i$, $S_i(x_{i+1}) = y_{i+1}$ gives
$$
S_i(x) = \frac{M_i (x_{i+1} - x)^3 + M_{i+1} (x - x_i)^3}{6 h_i} + \left(\frac{y_i}{h_i} - \frac{M_i h_i}{6}\right)(x_{i+1} - x) + \left(\frac{y_{i+1}}{h_i} - \frac{M_{i+1} h_i}{6}\right)(x - x_i).
$$
Differentiating yields
$$
S_i'(x_i) = -\frac{M_i h_i}{3} - \frac{M_{i+1} h_i}{6} + \frac{y_{i+1} - y_i}{h_i}, \qquad
    S_{i-1}'(x_i) = \frac{M_{i-1} h_{i-1}}{6} + \frac{M_i h_{i-1}}{3} + \frac{y_i - y_{i-1}}{h_{i-1}}.
$$
Setting $S_{i-1}'(x_i) = S_i'(x_i)$ and multiplying by $6$ produces the stated tridiagonal system $\bA\mathbf{M} = \mathbf{r}$ (with $M_0 = M_n = 0$). The matrix $\bA$ is symmetric, and for any $\bv = (v_1, \dots, v_{n-1})^T$ (setting $v_0 = v_n = 0$),
$$
\bv^T \bA \bv = \sum_{i=0}^{n-1} h_i \left(2v_i^2 + 2v_i v_{i+1} + 2v_{i+1}^2\right) = \sum_{i=0}^{n-1} h_i \left((v_i + v_{i+1})^2 + v_i^2 + v_{i+1}^2\right) > 0
$$
whenever $\bv \neq \bzero$. Hence $\bA$ is symmetric positive definite, ensuring a unique $O(n)$ solution [@deboor2001].
:::

# Further Exercises

::: {.exercise .check name="Cauchy remainder bound for $\sin x$"}
Use @thm-interpolation-error-cauchy to bound $\|f - P_4\|_\infty$ when $f(x) = \sin(x)$ is interpolated by a degree-$4$ polynomial at five equally spaced nodes on $[0, \pi/2]$.
:::

::: {.exercise .compute name="Equispaced versus Chebyshev interpolation on Runge’s function"}
Interpolate $f(x) = 1/(1 + 25x^2)$ on $[-1, 1]$ at $n = 5, 11, 21$ equally spaced nodes and at $n$ Chebyshev nodes (@thm-cheb-minimax). Compare the maximum errors on a fine grid of $1000$ points.
:::

::: {.exercise .compute name="Natural cubic spline on four knots"}
Set up and solve the $2 \times 2$ system from @thm-tridiagonal-spline-system for the natural cubic spline through $(0, 0)$, $(1, 1)$, $(2, 0)$, and $(3, 1)$, and write out the cubic $S_i(x)$ on each subinterval.
:::
