---
title: 'Conditioning and Numerical Stability'
---

Conditioning concerns the sensitivity of the mathematical problem. Backward stability concerns the algorithm. Keeping the two questions separate lets us determine whether lost accuracy comes from the data or from the computation.

# Residual, Forward Error, and Backward Error

Let $\bA$ be nonsingular, let $\bx^*$ denote the exact solution, and let $\hat{\bx}$ be an approximation. We can evaluate $\bb-\bA\hat{\bx}$ using the available data. We cannot evaluate $\hat{\bx}-\bx^*$ unless we already know the solution. This distinction is why residuals are used to assess a computation.

::: {#def-residual-forward-error name="Forward Error, Residual, and Backward Error"}
Let $\bA \in \fR^{n \times n}$ be nonsingular with $\bA\bx^* = \bb$, let $\|\cdot\|$ be a vector norm and its induced matrix norm (@def-induced-matrix-norm), and let $\hat{\bx} \in \fR^n$ be a computed approximation.

1.  The **forward error** is the vector difference $\Delta\bx = \hat{\bx} - \bx^*$, with relative measure $\frac{\|\hat{\bx} - \bx^*\|}{\|\bx^*\|}$ when $\bx^* \neq \bzero$.

2.  The **residual** is the vector defect $\br = \bb - \bA\hat{\bx}$, with relative measure $\frac{\|\br\|}{\|\bA\|\|\hat{\bx}\| + \|\bb\|}$ when the denominator is nonzero.

3.  Given a class of admissible data perturbations $(\delta\bA, \delta\bb)$ measured by a scalar size $\eta \geq 0$ (for example, $\|\delta\bA\| \leq \eta\|\bA\|$ and $\|\delta\bb\| \leq \eta\|\bb\|$), the **backward error** of $\hat{\bx}$ is the smallest $\eta \geq 0$ for which admissible perturbations of size at most $\eta$ satisfy $(\bA + \delta\bA)\hat{\bx} = \bb + \delta\bb$.
:::

To compute a backward error, we must specify which data may change and how their changes are measured. @thm-linear-system-backward-error below uses one shared relative bound for both $\delta\bA$ and $\delta\bb$ in the Euclidean norm. If a denominator in a relative forward-error or residual test vanishes, use an absolute error test instead.

::: {#thm-residual-error-bound name="The Fundamental Residual-Error Bound"}
Let $\|\cdot\|$ be a vector norm and its induced matrix norm (@def-induced-matrix-norm). Let $\bA \in \fR^{n \times n}$ be nonsingular, let $\bb \neq \bzero$, and let $\bx^*$ satisfy $\bA\bx^* = \bb$. For any vector $\hat{\bx}$ with residual $\br = \bb - \bA\hat{\bx}$, the relative forward error satisfies
$$
\frac{1}{\kappa(\bA)}\frac{\|\br\|}{\|\bb\|}
    \leq
    \frac{\|\hat{\bx} - \bx^*\|}{\|\bx^*\|}
    \leq
    \kappa(\bA) \frac{\|\br\|}{\|\bb\|},
$$
where $\kappa(\bA) = \|\bA\|\|\bA^{-1}\|$ is the condition number of $\bA$ (@def-condition-number-geometric).
:::

::: proof
Set $\be=\hat{\bx}-\bx^*$, so $\br=\bb-\bA\hat{\bx}=-\bA\be$ and $\be=-\bA^{-1}\br$. Since $\bb\neq\bzero$ and $\bA$ is nonsingular, $\bx^*\neq\bzero$. By @thm-induced-norm-properties, $\|\be\|\leq\|\bA^{-1}\|\|\br\|$ and $\|\bb\|=\|\bA\bx^*\|\leq\|\bA\|\|\bx^*\|$, giving
$$
\frac{\|\be\|}{\|\bx^*\|}
    \leq\|\bA^{-1}\|\|\br\|\frac{\|\bA\|}{\|\bb\|}
    =\kappa(\bA)\frac{\|\br\|}{\|\bb\|}.
$$
Similarly, $\|\br\|=\|\bA\be\|\leq\|\bA\|\|\be\|$ and $\|\bx^*\|=\|\bA^{-1}\bb\|\leq\|\bA^{-1}\|\|\bb\|$ yield
$$
\frac{\|\be\|}{\|\bx^*\|}
    \geq\frac{\|\br\|/\|\bA\|}{\|\bA^{-1}\|\|\bb\|}
    =\frac{1}{\kappa(\bA)}\frac{\|\br\|}{\|\bb\|}.
$$
:::

::: {.example name="A small residual does not guarantee a small error"}
Consider the diagonal system
$$
\bA = \begin{pmatrix} 1 & 0 \\ 0 & 10^{-8} \end{pmatrix}, \qquad \bb = \begin{pmatrix} 1 \\ 10^{-8} \end{pmatrix}.
$$
The exact solution is $\bx^* = (1, 1)^T$. Suppose an algorithm produces the approximation $\hat{\bx} = (1, 0)^T$. The residual evaluates to
$$
\br = \bb - \bA\hat{\bx} = \begin{pmatrix} 1 \\ 10^{-8} \end{pmatrix} - \begin{pmatrix} 1 \\ 0 \end{pmatrix} = \begin{pmatrix} 0 \\ 10^{-8} \end{pmatrix},
$$
which satisfies $\|\br\|_2 / \|\bb\|_2 \approx 10^{-8}$. However, the forward error is $\hat{\bx} - \bx^* = (0, -1)^T$, yielding a relative forward error of $\|\hat{\bx} - \bx^*\|_2 / \|\bx^*\|_2 = 1/\sqrt{2} \approx 0.707$ (a seventy percent error). The matrix has condition number $\kappa_2(\bA) = 10^8$, which amplifies the small residual into an $O(1)$ error in the solution.
:::

# Sensitivity to Perturbations in the Data

@thm-residual-error-bound measures the error of a given approximation through its residual. A related question asks how far the exact solution moves when the data $\bA$ and $\bb$ are perturbed. The answer is again governed by the condition number $\kappa(\bA)=\|\bA\|\|\bA^{-1}\|$ of @def-condition-number-geometric. Perturbing $\bA$ requires one preliminary fact, namely that a sufficiently small perturbation of a nonsingular matrix remains nonsingular.

::: {#lem-neumann name="Perturbation of the Identity"}
Let $\|\cdot\|$ be an induced matrix norm (@def-induced-matrix-norm) and let $\bM \in \fR^{n \times n}$ satisfy $\|\bM\|<1$. Then $\bI+\bM$ is nonsingular and
$$
\|(\bI+\bM)^{-1}\|\leq\frac{1}{1-\|\bM\|}.
$$
:::

::: proof
Set $q=\|\bM\|<1$. If $(\bI+\bM)\bz=\bzero$, then $\|\bz\|=\|-\bM\bz\|\leq q\|\bz\|$, so $(1-q)\|\bz\|\leq 0$ and $\bz=\bzero$; thus $\bI+\bM$ is nonsingular (@cor-square-invertibility). For any $\by\neq\bzero$, letting $\bz=(\bI+\bM)^{-1}\by$ gives $\bz=\by-\bM\bz$, so
$$
\|\bz\|\leq\|\by\|+q\|\bz\|
    \quad\Longrightarrow\quad
    \frac{\|(\bI+\bM)^{-1}\by\|}{\|\by\|}\leq\frac{1}{1-q}.
$$
Taking the supremum over $\by\neq\bzero$ yields $\|(\bI+\bM)^{-1}\|\leq(1-q)^{-1}$.
:::

::: {#thm-linear-system-perturbation name="Perturbation Bound for Linear Systems"}
Let $\|\cdot\|$ be a vector norm and its induced matrix norm (@def-induced-matrix-norm). Let $\bA \in \fR^{n \times n}$ be nonsingular, let $\bb\neq\bzero$, and let $\bA\bx=\bb$. Suppose the perturbations $\delta\bA$ and $\delta\bb$ satisfy $\kappa(\bA)\|\delta\bA\|/\|\bA\|<1$. Then $\bA+\delta\bA$ is nonsingular, and the solution of $(\bA+\delta\bA)(\bx+\delta\bx)=\bb+\delta\bb$ satisfies
$$
\frac{\|\delta\bx\|}{\|\bx\|}
    \leq
    \frac{\kappa(\bA)}{1-\kappa(\bA)\|\delta\bA\|/\|\bA\|}
    \left(\frac{\|\delta\bA\|}{\|\bA\|}+\frac{\|\delta\bb\|}{\|\bb\|}\right).
$$
:::

::: proofmap
Factor $\bA+\delta\bA=\bA(\bI+\bA^{-1}\delta\bA)$ and invoke @lem-neumann, isolate $\delta\bx$, then apply submultiplicativity and normalize by $\|\bx\|$.
:::

::: proof
Set $q=\|\bA^{-1}\|\|\delta\bA\|=\kappa(\bA)\|\delta\bA\|/\|\bA\|<1$. By @thm-induced-norm-properties, $\|\bA^{-1}\delta\bA\|\leq q<1$, so @lem-neumann shows $\bI+\bA^{-1}\delta\bA$ (and hence $\bA+\delta\bA=\bA(\bI+\bA^{-1}\delta\bA)$) is nonsingular with
$$
\|(\bI+\bA^{-1}\delta\bA)^{-1}\|
    \leq \frac{1}{1-\|\bA^{-1}\delta\bA\|}
    \leq \frac{1}{1-q}.
$$
Subtracting $\bA\bx=\bb$ from $(\bA+\delta\bA)(\bx+\delta\bx)=\bb+\delta\bb$ yields $(\bA+\delta\bA)\delta\bx=\delta\bb-\delta\bA\bx$, i.e.,
$$
\delta\bx=(\bI+\bA^{-1}\delta\bA)^{-1}\bA^{-1}(\delta\bb-\delta\bA\bx).
$$
Taking norms via submultiplicativity and the triangle inequality gives
$$
\|\delta\bx\|\leq\frac{\|\bA^{-1}\|}{1-q}(\|\delta\bb\|+\|\delta\bA\|\|\bx\|).
$$
Since $\bb\neq\bzero$, $\bx\neq\bzero$; dividing by $\|\bx\|$ and using $\|\bb\|=\|\bA\bx\|\leq\|\bA\|\|\bx\|$ (so $1/\|\bx\|\leq\|\bA\|/\|\bb\|$) gives
$$
\frac{\|\delta\bx\|}{\|\bx\|}
    \leq\frac{\|\bA^{-1}\|\|\bA\|}{1-q}
    \left(\frac{\|\delta\bb\|}{\|\bb\|}+\frac{\|\delta\bA\|}{\|\bA\|}\right)
    =\frac{\kappa(\bA)}{1-\kappa(\bA)\|\delta\bA\|/\|\bA\|}
    \left(\frac{\|\delta\bA\|}{\|\bA\|}+\frac{\|\delta\bb\|}{\|\bb\|}\right).
$$
:::

To first order, relative perturbations of size $\varepsilon$ in $\bA$ and in $\bb$ change the solution by a relative amount of at most about $2\kappa(\bA)\varepsilon$. The hypothesis $\kappa(\bA)\|\delta\bA\|/\|\bA\|<1$ cannot be dropped, because a larger perturbation may make $\bA+\delta\bA$ singular. As we will prove in Chapter 4 (@thm-eckart-young), the smallest perturbation in the Euclidean norm that makes $\bA+\delta\bA$ singular has $\|\delta\bA\|_2=\sigma_{\min}(\bA)=\|\bA\|_2/\kappa_2(\bA)$. The reciprocal $1/\kappa_2(\bA)$ is therefore the relative distance from $\bA$ to the nearest singular matrix.

# Backward Error and Backward Stability

@thm-linear-system-perturbation describes the problem and makes no reference to an algorithm. To apply it to a computed solution $\hat{\bx}$, we need perturbations $\delta\bA$ and $\delta\bb$ for which $\hat{\bx}$ is the exact solution. The smallest such perturbations can be computed from the residual.

::: {#thm-linear-system-backward-error name="Rigal–Gaches Theorem on Normwise Backward Error"}
In the Euclidean vector norm and its induced matrix norm, let $\bA \in \fR^{n \times n}$ and $\bb \in \fR^n$ not both be zero, and let $\hat{\bx}\neq\bzero$ have residual $\br = \bb - \bA\hat{\bx}$. The smallest relative perturbation size $\eta \geq 0$ for which there exist $\delta\bA, \delta\bb$ satisfying $(\bA + \delta\bA)\hat{\bx} = \bb + \delta\bb$ with $\|\delta\bA\|_2 \leq \eta \|\bA\|_2$ and $\|\delta\bb\|_2 \leq \eta \|\bb\|_2$ is
$$
\eta(\hat{\bx}) = \frac{\|\br\|_2}{\|\bA\|_2\|\hat{\bx}\|_2 + \|\bb\|_2}.
$$
:::

Rigal and Gaches proved this formula for the normwise backward error [@rigalgaches1967]. The proof below constructs the minimizing perturbations explicitly.

::: proofmap
Lower-bound $\eta$ from $\br=\delta\bA\hat\bx-\delta\bb$, then attain it by splitting $\br$ between a rank-one $\delta\bA$ and $\delta\bb$.
:::

::: proof
Set $d=\|\bA\|_2\|\hat{\bx}\|_2+\|\bb\|_2>0$ (since $\hat{\bx}\neq\bzero$ and $\bA,\bb$ are not both zero). Any admissible $(\delta\bA,\delta\bb)$ satisfies $\br=\delta\bA\hat{\bx}-\delta\bb$, so
$$
\|\br\|_2\leq\|\delta\bA\|_2\|\hat{\bx}\|_2+\|\delta\bb\|_2\leq\eta(\|\bA\|_2\|\hat{\bx}\|_2+\|\bb\|_2)=\eta d,
$$
forcing $\eta\geq\|\br\|_2/d$.

For attainment, set $a=\|\bA\|_2\|\hat{\bx}\|_2/d$, $b=\|\bb\|_2/d$ (so $a+b=1$), and define
$$
\delta\bA=a\frac{\br\hat{\bx}^T}{\|\hat{\bx}\|_2^2},
    \qquad \delta\bb=-b\br.
$$
Then $\delta\bA\hat{\bx}-\delta\bb=(a+b)\br=\br$, so $(\bA+\delta\bA)\hat{\bx}=\bb+\delta\bb$. Since @thm-cauchy-schwarz gives $\|(\bu\bv^T)\bz\|_2=|\bv^T\bz|\|\bu\|_2\leq\|\bu\|_2\|\bv\|_2\|\bz\|_2$ (attained at $\bz=\bv/\|\bv\|_2$ for $\bv\neq\bzero$), we have $\|\bu\bv^T\|_2=\|\bu\|_2\|\bv\|_2$, and hence (including $\br=\bzero$)
$$
\|\delta\bA\|_2=a\frac{\|\br\|_2}{\|\hat{\bx}\|_2}=\frac{\|\br\|_2}{d}\|\bA\|_2,
    \qquad
    \|\delta\bb\|_2=b\|\br\|_2=\frac{\|\br\|_2}{d}\|\bb\|_2.
$$
:::

::: {#def-backward-stability name="Backward Stability"}
An algorithm for solving $\bA\bx=\bb$ in floating-point arithmetic with unit roundoff $u$ (@def-unit-roundoff) is **backward stable** if, absent overflow or underflow, for every nonsingular $\bA\in\fR^{n\times n}$ and every $\bb\in\fR^n$, the computed solution $\hat{\bx}$ satisfies
$$
(\bA+\delta\bA)\hat{\bx}=\bb+\delta\bb,
    \qquad
    \|\delta\bA\|_2\leq c_n u\|\bA\|_2,
    \qquad
    \|\delta\bb\|_2\leq c_n u\|\bb\|_2,
$$
where $c_n$ grows at most polynomially with $n$. Whenever $\hat{\bx}\neq\bzero$, @thm-linear-system-backward-error makes this equivalent to $\eta(\hat{\bx})\leq c_n u$; when $\bb=\bzero$, returning $\hat{\bx}=\bzero$ already has zero backward error.
:::

::: {#cor-forward-from-backward name="Forward Error of a Backward Stable Solution"}
In the Euclidean norm, let $\bA \in \fR^{n \times n}$ be nonsingular, let $\bb \neq \bzero$ with $\bA\bx = \bb$, and let $\hat{\bx} \neq \bzero$ have backward error $\eta=\eta(\hat{\bx})$ as in @thm-linear-system-backward-error. Suppose $\kappa_2(\bA)\eta<1$. Then
$$
\frac{\|\hat{\bx}-\bx\|_2}{\|\bx\|_2}\leq\frac{2\kappa_2(\bA)\eta}{1-\kappa_2(\bA)\eta}.
$$
:::

::: proof
By @thm-linear-system-backward-error, $(\bA+\delta\bA)\hat{\bx}=\bb+\delta\bb$ for some $\delta\bA,\delta\bb$ with $\|\delta\bA\|_2/\|\bA\|_2\leq\eta$ and $\|\delta\bb\|_2/\|\bb\|_2\leq\eta$. Setting $\kappa=\kappa_2(\bA)$, we have $\kappa\|\delta\bA\|_2/\|\bA\|_2\leq\kappa\eta<1$, so @thm-linear-system-perturbation with $\delta\bx=\hat{\bx}-\bx$ gives
$$
\frac{\|\hat{\bx}-\bx\|_2}{\|\bx\|_2}
    \leq\frac{\kappa}{1-\kappa\|\delta\bA\|_2/\|\bA\|_2}
    \left(\frac{\|\delta\bA\|_2}{\|\bA\|_2}+\frac{\|\delta\bb\|_2}{\|\bb\|_2}\right)
    \leq\frac{2\kappa\eta}{1-\kappa\eta}.
$$
:::

::: {#exr-stability-exercises .derive}
1.  Let $\bA = \begin{pmatrix} 1 & 1 \\ 1 & 1 + 10^{-10} \end{pmatrix}$. Compute $\bA^{-1}$ explicitly and evaluate $\kappa_\infty(\bA)$.

2.  Suppose $\bA\bx = \bb$ is solved using a backward stable algorithm in arithmetic with unit roundoff $u \approx 10^{-16}$. If $\kappa_2(\bA) = 10^{11}$, estimate the number of correct decimal digits in the computed solution.

3.  Prove that for any two nonsingular matrices $\bA$ and $\bB$, $\kappa(\bA\bB) \leq \kappa(\bA)\kappa(\bB)$.

4.  Show that for an orthogonal matrix $\bQ$ ($\bQ^T\bQ = \bI$), $\kappa_2(\bQ\bA) = \kappa_2(\bA)$ for any nonsingular square matrix $\bA$, using @thm-orthogonal-unit-norm.
:::

For a backward stable algorithm, $\eta$ is a modest multiple of $u$, and @cor-forward-from-backward bounds the relative forward error by about $2\kappa_2(\bA)u$. In double precision, with $u\approx1.1\times10^{-16}$, a system with $\kappa_2(\bA)=10^{10}$ can therefore be solved to about five correct digits by a stable method, and this is a worst-case accuracy estimate, not a limit attained for every right-hand side. A large forward error with a small backward error indicates an ill-conditioned problem, not an unstable algorithm.
