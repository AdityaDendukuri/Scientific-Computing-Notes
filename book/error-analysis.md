---
title: 'Quantifying Approximation Error'
---

# Absolute and Relative Errors

Specializing the norm-based error measures of [Inner Products, Geometry, and Norms](inner-products-and-norms.md) to scalars $x,\hat{x}\in\fR$:

- **Absolute Error:** $|\hat{x} - x|$.

- **Relative Error (for $x\neq 0$):** $\varepsilon = \frac{|\hat{x} - x|}{|x|}$. This is the standard measure for precision in numerical computing.

Absolute error measures the size of the mistake in the original units. Relative error measures the size of the mistake compared to the quantity being computed. In numerical computing, relative error is usually more informative. An error of $10^{-6}$ is excellent for a number of size $10^3$ and terrible for a number of size $10^{-9}$.

::: {.remark name="Comparing floating-point numbers"}
Avoid testing computed real numbers with exact equality. Use a tolerance such as
$$
|\hat{x}-x| \leq \text{atol} + \text{rtol}|x|.
$$
This principle gives a scale-aware comparison that can be implemented directly in code. The absolute tolerance bounds errors near zero, whereas the relative tolerance scales with magnitude.
:::

::: exercise
1.  **Check.** Compute the absolute and relative errors of using $1.414$ for $\sqrt2$.

2.  **Derive.** Let $\hat x=x(1+\delta_x)$ and $\hat y=y(1+\delta_y)$ with $xy\neq0$. Derive the exact relative perturbation of $\hat x\hat y$ before rounding the product. Bound it when $|\delta_x|,|\delta_y|\leq u$, and identify the first-order term.
:::

::: {#def-cancellation name="Catastrophic Cancellation"}
**Catastrophic cancellation** occurs when two nearly equal approximations are subtracted: their leading digits cancel, exposing rounding errors already present in the operands as a large relative error in the small difference.
:::

::: {#prp-subtraction-conditioning name="Conditioning of Subtraction"}
Let $x,y\in\fR$ satisfy $x\neq y$, and let $\hat x,\hat y$ be approximations with $|\hat x-x|\leq u|x|$ and $|\hat y-y|\leq u|y|$. Then exact subtraction of the perturbed operands satisfies
$$
\frac{|(\hat x-\hat y)-(x-y)|}{|x-y|}\leq u\,\frac{|x|+|y|}{|x-y|}.
$$
As $x\to y$, the amplification factor $(|x|+|y|)/|x-y|$ grows without bound; rounding the subtraction contributes a further local error of at most $u|\hat x-\hat y|$.
:::

::: proof
Write $\hat x=x(1+\varepsilon_x)$ and $\hat y=y(1+\varepsilon_y)$ with $|\varepsilon_x|,|\varepsilon_y|\leq u$. Then
$$
|(\hat x-\hat y)-(x-y)|
 =|x\varepsilon_x-y\varepsilon_y|
 \leq |x||\varepsilon_x|+|y||\varepsilon_y|
 \leq u(|x|+|y|).
$$
Dividing by $|x-y|>0$ yields the stated bound. Rounding the subtraction itself adds at most $u|\hat x-\hat y|$ in absolute value by @thm-fp-axiom.
:::

::: {.remark name="Numerical stability principle"}
Rounding error is an inevitable consequence of finite precision. However, catastrophic cancellation is an algorithmic flaw that can often be avoided by mathematically rearranging the problem.
:::

::: {.example name="Stabilizing Cancellation"}
Consider $f(x) = \sqrt{x+1} - \sqrt{x}$ for $x = 10^{12}$ (where $x+1$ is represented exactly in double precision, isolating pure cancellation from absorption).

- **Direct:** Both square roots agree to roughly $12$ significant digits near $10^6$, so subtracting them loses about $11$ of $16$ digits and yields a relative error of roughly $7.6 \times 10^{-6}$.

- **Stable:** Rationalizing gives $\frac{1}{\sqrt{x+1} + \sqrt{x}} \approx 5 \times 10^{-7}$, which adds positive terms and achieves full double-precision accuracy.
:::

::: {.example name="Quadratic formula"}
The roots of $ax^2+bx+c=0$ are
$$
x_{\pm} = \frac{-b \pm \sqrt{b^2-4ac}}{2a}.
$$
If $b^2 \gg |4ac|$, then $\sqrt{b^2-4ac}\approx|b|$ and one numerator subtracts nearly equal numbers. A stable strategy computes the root with no cancellation first (choosing the sign that agrees with $-b$), then uses $x_1x_2=c/a$ to recover the other root.
:::

::: {.remark name="Use stable library functions"}
Functions such as `log1p(x)`, `expm1(x)`, and `hypot(x, y)` implement stable rearrangements for common cancellation and overflow patterns. Prefer them over hand-expanded formulas when the inputs may be small, large, or nearly cancelling.
:::

::: {#exr-cancellation-stabilization}
Stabilize:

1.  **Derive.** Use @def-cancellation and @prp-subtraction-conditioning to explain why $(1-\cos x)/x^2$ is unstable for small $x$, then derive a stable form.

2.  **Compute.** Use @def-cancellation to identify which root of $x^2 - 10^8 x + 1 = 0$ is unstable in the quadratic formula, then compute it using $x_1x_2=c/a$.

3.  **Explore.** Use the Taylor series of $e^x$ to explain why $e^x - 1$ loses relative accuracy for small $x$. Compare with Julia's `expm1(x)`.
:::

# Error Analysis

A computed result can be judged in two ways. Forward error analysis bounds the distance between the computed output and the exact output. Backward error analysis instead seeks the smallest perturbation of the input for which the computed output is exact. An algorithm is **backward stable** if this perturbation is a modest multiple of the unit roundoff $u$ for every input.

Backward error is often easier to bound than forward error, and it is directly comparable with the uncertainty in the data. If the input is known only to a relative accuracy larger than the backward error, the algorithm has introduced no error beyond what the data already contain. The condition number then converts a backward error into a forward error.

::: {#def-cond-num-intro name="Relative Condition Number ($\kappa$)"}
For a map $f$ between normed spaces and a nonzero input $x$ with $f(x)\neq 0$, the **relative condition number** measures the worst-case local amplification of relative input perturbations [@trefethenbau1997; @higham2002]:
$$
\kappa(f;x)
    =\lim_{\varepsilon\to 0^+}
     \sup_{0<\|\delta x\|\leq\varepsilon\|x\|}
     \frac{\|f(x+\delta x)-f(x)\|/\|f(x)\|}{\|\delta x\|/\|x\|}.
$$
For a differentiable scalar function $f:\fR\to\fR$, this reduces to $\kappa(f;x)=|xf'(x)/f(x)|$. When an algorithm produces a result $\hat y=f(x+\delta x)$ with small relative backward error $\|\delta x\|/\|x\|$, the definition gives the first-order bound
$$
\text{relative forward error}
    \lesssim \kappa\,\text{relative backward error}.
$$
For the linear system $\bA\bx=\bb$, [Conditioning and Numerical Stability](stability.md) shows that this role is played by the matrix condition number $\kappa(\bA)=\|\bA\|\,\|\bA^{-1}\|$ of @def-condition-number-geometric.
:::

::: {.remark name="Stability vs. conditioning"}
Conditioning is a property of the mathematical problem. Stability is a property of the algorithm. A stable algorithm can still return a poor answer on an ill-conditioned problem, because the problem itself amplifies small perturbations.
:::

::: {.exercise .check}
A problem has condition number $\kappa=10^8$, and an algorithm computes a solution with relative backward error $10^{-15}$. Use @def-cond-num-intro to estimate the largest relative forward error, and state how many correct significant digits the result can be expected to have.
:::
