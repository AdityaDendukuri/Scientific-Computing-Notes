---
title: 'Floating Point Arithmetic'
---

Digital computers store only finitely many real numbers. Even when a formula is exact on paper, its implementation rounds intermediate results to this finite set. We need to determine the size of one rounding error before studying how an algorithm propagates many of them.

Floating-point arithmetic is usually accurate locally, since one elementary operation is rounded to a nearby representable number. Instability appears when an algorithm repeatedly amplifies these tiny local errors, or when it subtracts nearly equal quantities and exposes digits that were already contaminated by rounding.

# Floating Point Representation

In binary floating-point arithmetic, a normalized number is stored in the form $x=(-1)^s(1.f)_2\,2^e$. The subscript $2$ means that the digits after the point represent powers $2^{-1},2^{-2},\ldots$. IEEE 754 specifies common formats and rounding rules. The fields have the following roles.

- **s:** Sign bit, determining whether the number is positive or negative.

- **f:** Fractional significand (mantissa). The leading 1 is implicit to maximize precision.

- **e:** Unbiased exponent. The stored exponent field $E$ adds a fixed bias to $e$; for a $k$-bit exponent field, the all-zeros ($E=0$) and all-ones ($E=2^k-1$) bit patterns are reserved for zeros, subnormals, infinities, and NaNs, leaving $2^k-2$ normalized exponent values.

The exponent controls scale and the significand controls precision. This means floating-point numbers have roughly fixed **relative** spacing, not fixed absolute spacing. There are many representable numbers near zero and far fewer, in absolute terms, near $10^{100}$. The gap between adjacent numbers near $x$ is proportional to $|x|$.

::: {.remark name="IEEE 754 Standards"}
- **Single (32-bit):** 1 sign, 8 exponent, 23 fraction bits.

- **Double (64-bit):** 1 sign, 11 exponent, 52 fraction bits.
:::

::: example
A binary16 number has one sign bit, five exponent bits, and ten fraction bits. The exponent bias is $15$. To store $-3.25$, we compute the fields as follows.

1.  $s=1$.

2.  $3.25_{10} = 11.01_2 = 1.101_2 \times 2^1$, so $e=1$.

3.  $E = e + 15 = 1 + 15 = 16 = 10000_2$.

4.  $f = 1010000000_2$.

Result: `1 10000 1010000000`.
:::

::: exercise
1.  **Check.** Encode $+5.5$ in 16-bit format.

2.  **Check.** How many distinct normalized numbers exist in a format with 5 exponent bits and 10 fraction bits?
:::

::: {#def-mach-eps name="Machine Epsilon ($\varepsilon_{\text{mach}}$)"}
Let $p = 1 + (\text{number of fraction bits})$ denote the total precision of the significand, counting the implicit leading $1$ ($p=24$ for single precision and $p=53$ for double precision). **Machine epsilon** is the distance from $1$ to the next larger floating-point number:
$$
\varepsilon_{\text{mach}} = 2^{1-p}.
$$
It is a spacing near $1$, rather than the threshold at which an increment first changes a rounded sum. For IEEE 754 double precision ($p=53$), $\varepsilon_{\text{mach}} = 2^{-52} \approx 2.22 \times 10^{-16}$.
:::

::: {.remark name="Spacing rule"}
Near a normalized number $x$, the distance to the next representable number is approximately $\varepsilon_{\text{mach}}|x|$. Near $10^{16}$, the gap is on the order of $1$, whereas near $1$, the gap is on the order of $10^{-16}$. This explains why adding a small number to a sufficiently large number has no effect.
:::

The default IEEE 754 rounding rule is **round-to-nearest, ties-to-even**: a real number is rounded to the closest representable floating-point number, and an exact midpoint between two adjacent representable numbers is rounded to the neighbor whose least significant fraction bit is $0$ (even).

::: {#thm-absorption-criterion name="Absorption Criterion"}
Let $x$ be a representable number with two finite neighbors. In round-to-nearest arithmetic, if $|y|$ is strictly less than half the smaller of the two distances from $x$ to its neighbors, then
$$
\operatorname{fl}(x+y)=x.
$$
Equivalently, small increments disappear when they fall below half the local resolution of the floating-point grid. At an exact midpoint tie, ties-to-even rounds to $x$ if and only if the least significant bit of $x$ is $0$.
:::

::: proof
Let $x_- < x < x_+$ be the adjacent representable neighbors of $x$ and $d = \min(x - x_-, x_+ - x)$. For $|y| < d/2$, we have $|(x+y)-x|=|y|<d/2$, while $x_+-(x+y)\geq d-|y|>d/2$ and $(x+y)-x_-\geq d-|y|>d/2$; hence $x$ is strictly closer to $x+y$ than either neighbor, so $\operatorname{fl}(x+y)=x$.
:::

::: {#exr-spacing-absorption}
1.  **Check.** Use @def-mach-eps and ties-to-even rounding to predict whether `1.0 + 1e-16` and `1.0 + 2e-16` differ from `1.0`. Then test the prediction in Julia.

2.  **Compute.** Find $\varepsilon_{\text{mach}}$ empirically via a loop that halves a perturbation until `1.0 + eps == 1.0`.

3.  **Check.** Use @thm-absorption-criterion to predict the smallest integer $k$ for which `1e16 + 10.0^k` changes `1e16`.

4.  **Explore.** Explain why the answer changes if `1e16` is replaced by `1.0`.
:::

::: {#def-unit-roundoff name="Unit Roundoff ($u$)"}
Unit roundoff bounds the relative error caused by rounding a nonzero real number within the normalized range to the nearest floating-point number:
$$
\frac{|\operatorname{fl}(x) - x|}{|x|} \leq u.
$$
For round-to-nearest arithmetic, $u = \varepsilon_{\text{mach}}/2 = 2^{-p}$.
:::

::: {.remark name="Machine epsilon vs. unit roundoff"}
$\varepsilon_{\text{mach}}$ is a spacing near $1$. The unit roundoff $u$ is an error bound for rounding to nearest. Many texts use “machine epsilon” for both quantities, so always check the convention. In these notes, elementary rounding errors are bounded by $u$.
:::

::: {#thm-fp-axiom name="Fundamental Axiom"}
Assume IEEE 754 correct rounding to nearest, so that $\operatorname{fl}(a\circ b)$ is the floating-point number nearest to the exact real value $a\circ b$ [@higham2002]. If $a\circ b$ is finite and either equals $0$ or lies in the normalized floating-point range, then
$$
\operatorname{fl}(a\circ b)=(a\circ b)(1+\delta),
    \qquad |\delta|\leq u,
$$
for $\circ\in\{+,-,\times,\div\}$. Overflow and gradual underflow (subnormals) require separate absolute-error models.
:::

::: proof
Set $x=a\circ b$; correct rounding gives $\operatorname{fl}(a\circ b)=\operatorname{fl}(x)$ (trivial with $\delta=0$ when $x=0$). For normalized $x\neq 0$, pick the integer $e$ with $2^e\leq|x|<2^{e+1}$. Consecutive representable values in this binade are spaced by $s=2^{e+1-p}$, so rounding to nearest gives
$$
|\operatorname{fl}(x)-x|\leq\frac{s}{2}=2^{e-p}
 \qquad\Longrightarrow\qquad
 \frac{|\operatorname{fl}(x)-x|}{|x|}\leq\frac{2^{e-p}}{2^e}=2^{-p}=u.
$$
Setting $\delta=(\operatorname{fl}(x)-x)/x$ yields $\operatorname{fl}(a\circ b)=x(1+\delta)$ with $|\delta|\leq u$.
:::

::: {.remark name="Accumulation of rounding errors"}
A sequence of $n$ benign operations often produces an error proportional to $nu$ when $nu\ll1$. The rule is a heuristic. Cancellation and ill-conditioning can amplify the perturbations well beyond $nu$. Operation order matters because every intermediate result is rounded.
:::

::: {.exercise .derive}
Let $x=1$ and $y=1-10^{-12}$ be exact real data, and let $\hat x$ and $\hat y$ be their rounded values. Distinguish the error made when subtracting $\hat x-\hat y$ from the error caused by rounding $x$ and $y$ before subtraction. Which error does @thm-fp-axiom bound? Estimate the amplification of the operand errors relative to $x-y$.
:::

# IEEE 754 Special Values

- **Signed Zero:** $+0, -0$. $1/(+0) = \infty$, $1/(-0) = -\infty$.

- **Subnormals:** Fill the gap between 0 and the smallest normalized number. Reduced precision, allows gradual underflow.

- **Infinities:** $\pm\infty$. Result of overflow or $x/0$ for $x\neq 0$.

- **NaN:** Not a Number ($0/0$, $\infty-\infty$). Unequal to everything, including itself.

::: {.remark name="NaN propagation"}
A NaN usually contaminates all later arithmetic. This behavior helps with debugging, because the NaN marks an invalid operation that happened earlier even if the failure is observed much later.
:::

::: exercise
1.  **Compute.** In Julia, compare `1.0 / 0.0` with `1.0 / -0.0`. Check that `0.0 == -0.0`, and inspect the signs of both zeros with `signbit`.

2.  **Check.** Evaluate `Inf - Inf` and `NaN == NaN`.
:::

# Arithmetic Pitfalls

Because floating-point numbers are discrete, the standard laws of algebra do not always hold. In particular, operations are neither associative nor distributive in general.

- **Non-Associativity:** The order of operations can change the result, i.e., $(a+b)+c \neq a+(b+c)$.

- **Non-Distributivity:** $a(b+c) \neq ab + ac$.

- **Absorption:** If $|a|$ is much larger than $|b|$, then $\operatorname{fl}(a+b)$ may equal $a$ exactly because $|b|$ is smaller than half the local spacing between representable numbers near $a$ (or equals an exact midpoint that rounds to $a$ under ties-to-even).

::: {.example name="Absorption and ties-to-even"}
In IEEE 754 double precision ($p=53$), $2^{53}\leq 10^{16}<2^{54}$, so the unit in the last place is $\operatorname{ulp}(10^{16})=2^{53+1-53}=2$. Because $10^{16}$ is a multiple of $4$, its least significant significand bit is $0$ (even). Consequently `1e16 + 1.0` falls at the exact midpoint between `1e16` and `1e16 + 2.0`, and ties-to-even rounds it back to `1e16`, so `(1e16 + 1.0) - 1e16` returns `0.0`. By contrast, $1.5 > \operatorname{ulp}(10^{16})/2$, so `1e16 + 1.5 == 1e16 + 2.0`; moreover, `1e16 + 2.0` has an odd last bit, so the exact midpoint `(1e16 + 2.0) + 1.0` rounds up to `1e16 + 4.0`.
:::

::: {.example name="Non-associativity"}
Let $a=10^{16}$, $b=-10^{16}$, and $c=1$. Then
$$
(a+b)+c = 1, \qquad a+(b+c) = 0
$$
in double precision. The second expression first rounds $b+c$ back to $-10^{16}$ (an exact midpoint tie rounding to even), so the $1$ is lost before the final addition.
:::

::: {.remark name="Summation rule"}
Add numbers of similar magnitude when possible. Two standard algorithms reduce absorption without sorting [@higham2002]: **pairwise summation** recursively splits the input into two halves and adds the two partial sums, while **Kahan compensated summation** maintains a running compensation variable $c$ capturing low-order lost bits via $y = x_i - c$, $t = s + y$, $c = (t - s) - y$, $s = t$ at each step. Consequently, library reductions may give different answers than a hand-written loop and still be more accurate.
:::

::: {#exr-floating-point-prediction}
1.  **Check.** Using $\operatorname{ulp}(2^{53})=2$ and ties-to-even rounding, predict the double-precision values of `9007199254740992.0 + 1.0` and `(9007199254740992.0 + 2.0) + 1.0` before running Julia, then verify.

2.  **Check.** Using @thm-absorption-criterion and $\operatorname{ulp}(10^{16})=2$, predict `(1e16 + 0.5) - 1e16` and `(1e16 + 1.5) - 1e16` before testing in Julia, and explain the difference.

3.  **Explore.** Find floating-point numbers $a, b, c$ where `a*(b+c) != a*b + a*c`.

4.  **Check.** Before running Julia, predict the double-precision sums of $[2^{53}, 1, 1, -2^{53}]$ and $[2^{53}, -2^{53}, 1, 1]$ accumulated left to right.

5.  **Compute.** Implement and compare naive left-to-right summation, pairwise summation, and Kahan compensated summation on $[10^{16}, 1, 1, \dots, 1]$ (with $10^6$ ones). Which method best preserves the small terms?
:::
