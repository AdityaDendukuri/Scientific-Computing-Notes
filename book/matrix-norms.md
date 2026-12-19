---
title: 'Matrix Norms and Condition Numbers'
---

A matrix changes the size of a vector. To bound the effect of an error in the input, we need the largest possible ratio between output length and input length. This ratio defines the induced matrix norm. We distinguish it from the Frobenius norm, which measures the entries of a matrix as data.

An invertible matrix may stretch one direction and compress another. Solving a system reverses that action. The condition number compares the largest stretch with the smallest and will explain why a small residual can accompany a large solution error.

# Induced Matrix Norms

::: {#def-induced-matrix-norm name="Induced Operator Norm"}
Let $\|\cdot\|_{\mathrm{in}}$ be a norm on $\fR^n$ and let $\|\cdot\|_{\mathrm{out}}$ be a norm on $\fR^m$. For $\bA\in\fR^{m\times n}$, the induced operator norm is
$$
\|\bA\|
  =\sup_{\bx\neq\bzero}
  \frac{\|\bA\bx\|_{\mathrm{out}}}{\|\bx\|_{\mathrm{in}}}
  =\max_{\|\bx\|_{\mathrm{in}}=1}\|\bA\bx\|_{\mathrm{out}}.
$$
When the same $p$-norm is used in the domain and codomain, we write $\|\bA\|_p$.
:::

::: {.exercise .check}
For $\bA=\begin{pmatrix}1&1\\1&1\end{pmatrix}$, compare $\|\bA\bx\|_2/\|\bx\|_2$ for $\bx=(1,1)^T$ and $\bx=(1,-1)^T$. Find the largest ratio by expanding $\|\bA\bx\|_2^2$. Explain why neither one test vector nor the largest matrix entry determines the induced norm.
:::

The quotient is unchanged when $\bx$ is rescaled, so only directions matter. Restricting to the unit sphere $\{\bx\in\fR^n:\|\bx\|_{\mathrm{in}}=1\}$ removes the irrelevant magnitude. By @thm-norm-equivalence-intro, $\|\cdot\|_{\mathrm{in}}$ is equivalent to $\|\cdot\|_2$, so this unit sphere is closed and bounded in $\fR^n$ (hence compact by Heine–Borel), and $\bx\mapsto\|\bA\bx\|_{\mathrm{out}}$ is continuous; by the Extreme Value Theorem, the maximum is attained.

::: {#thm-induced-norm-properties name="Fundamental Properties of Induced Norms"}
Let $\|\cdot\|_X$, $\|\cdot\|_Y$, and $\|\cdot\|_Z$ be norms on $\fR^p$, $\fR^n$, and $\fR^m$, respectively, and equip matrices with the corresponding induced norms (matching norms on every shared intermediate space). Then for all $\bA\in\fR^{m\times n}$, $\bB\in\fR^{n\times p}$, and $\bx\in\fR^n$:

1.  **Consistency:** $\|\bA\bx\|_Z\leq\|\bA\|_{Y\to Z}\,\|\bx\|_Y$.

2.  **Submultiplicativity:** $\|\bA\bB\|_{X\to Z}\leq\|\bA\|_{Y\to Z}\,\|\bB\|_{X\to Y}$.

3.  **Identity:** $\|\bI_n\|=1$ when the same vector norm is used on domain and codomain.

4.  **Norm axioms:** the induced norm on $\fR^{m\times n}$ is a vector norm, i.e., (a) positive definite, (b) absolutely homogeneous, and (c) satisfies the triangle inequality.
:::

::: proof
All four assertions follow directly from @def-induced-matrix-norm (suppressing subscripts when clear):

1.  Trivial for $\bx=\bzero$; for $\bx\neq\bzero$, $\|\bA\bx\|_Z/\|\bx\|_Y\leq\|\bA\|_{Y\to Z}$.

2.  For $\|\bx\|_X=1$, applying (1) twice with the matching intermediate norm $\|\cdot\|_Y$ gives
    $$
    \|\bA\bB\bx\|_Z\leq\|\bA\|_{Y\to Z}\|\bB\bx\|_Y
     \leq\|\bA\|_{Y\to Z}\|\bB\|_{X\to Y}\|\bx\|_X=\|\bA\|_{Y\to Z}\|\bB\|_{X\to Y},
    $$
    and maximizing over $\|\bx\|_X=1$ gives submultiplicativity.

3.  With the same norm on domain and codomain, $\|\bI_n\bx\|/\|\bx\|=1$ for every $\bx\neq\bzero$.

4.  *Positive definiteness:* $\|\bA\|\geq 0$ with $\|\bzero\|=0$; if $\|\bA\|=0$, then (1) gives $\bA\be_j=\bzero$ for all $j$, so $\bA=\bzero$. *Homogeneity:* maximizing $\|\alpha\bA\bx\|_Z=|\alpha|\|\bA\bx\|_Z$ over $\|\bx\|_Y=1$ gives $\|\alpha\bA\|=|\alpha|\|\bA\|$. *Triangle inequality:* for $\|\bx\|_Y=1$, $\|(\bA+\bB)\bx\|_Z\leq\|\bA\bx\|_Z+\|\bB\bx\|_Z\leq\|\bA\|+\|\bB\|$; maximize over $\|\bx\|_Y=1$.
:::

::: {.exercise .derive}
**Submultiplicativity from amplification.** Prove $\|\bA_1\cdots\bA_k\|\leq\prod_{j=1}^k\|\bA_j\|$ using @thm-induced-norm-properties. Explain why this bound may be conservative when the direction of greatest stretch for one factor is not mapped into the direction of greatest stretch for the next.
:::

::: example
For the diagonal matrix
$$
\bD=\begin{pmatrix}4&0\\0&1/2\end{pmatrix},
$$
the Euclidean unit circle is sent to an ellipse with semiaxis lengths $4$ and $1/2$. Hence $\|\bD\|_2=4$. The norm records the greatest stretch, not the average stretch and not the largest entry by convention. In this example those quantities happen to agree because the coordinate axes are the stretching directions.
:::

::: {#thm-matrix-norm-formulas name="The Induced $1$- and Infinity Norms"}
For $\bA=(a_{ij})\in\fR^{m\times n}$,
$$
\begin{align*}
  \|\bA\|_1
  &=\max_{1\leq j\leq n}\sum_{i=1}^m|a_{ij}|,
  &
  \|\bA\|_\infty
  &=\max_{1\leq i\leq m}\sum_{j=1}^n|a_{ij}|.
\end{align*}
$$
Thus the induced $1$-norm is the largest absolute column sum, while the induced infinity norm is the largest absolute row sum.
:::

::: proof
Set $C=\max_j\sum_{i=1}^m|a_{ij}|$. By the triangle inequality,
$$
\|\bA\bx\|_1
 =\sum_{i=1}^m\left|\sum_{j=1}^n a_{ij}x_j\right|
 \leq\sum_{j=1}^n|x_j|\sum_{i=1}^m|a_{ij}|
 \leq C\|\bx\|_1,
$$
so $\|\bA\|_1\leq C$. Picking a column $j_*$ attaining $C$ gives $\|\be_{j_*}\|_1=1$ and $\|\bA\be_{j_*}\|_1=\sum_{i=1}^m|a_{ij_*}|=C$.

Similarly, put $R=\max_i\sum_{j=1}^n|a_{ij}|$. For every row $i$,
$$
|(\bA\bx)_i|
 \leq\sum_{j=1}^n|a_{ij}||x_j|
 \leq\left(\sum_{j=1}^n|a_{ij}|\right)\|\bx\|_\infty
 \leq R\|\bx\|_\infty,
$$
giving $\|\bA\|_\infty\leq R$. Choosing a maximizing row $i_*$ and setting $x_j=1$ if $a_{i_*j}\geq 0$ and $x_j=-1$ if $a_{i_*j}<0$ yields $\|\bx\|_\infty=1$ (even if $\bA=\bzero$) and $(\bA\bx)_{i_*}=R$.
:::

::: {#def-matrix-two-norm name="The Induced Euclidean Norm"}
The induced Euclidean norm is
$$
\|\bA\|_2
  =\max_{\|\bx\|_2=1}\|\bA\bx\|_2.
$$
Equivalently,
$$
\|\bA\|_2^2
  =\max_{\|\bx\|_2=1}\bx^T\bA^T\bA\bx.
$$
:::

The second expression follows by squaring the output norm. It already shows why $\bA^T\bA$ appears in questions about Euclidean amplification. Once the singular value decomposition is available, @thm-svd-norms proves the computable formula
$$
\|\bA\|_2=\sqrt{\lambda_{\max}(\bA^T\bA)}=\sigma_{\max}(\bA).
$$

::: {#thm-orthogonal-unit-norm name="Orthogonal Transformations Have Unit Euclidean Norm"}
Let $\bQ\in\fR^{m\times n}$ ($n\geq 1$) have orthonormal columns, so $\bQ^T\bQ=\bI_n$. Then
$$
\|\bQ\bx\|_2=\|\bx\|_2
  \quad\text{for all }\bx\in\fR^n,
  \qquad\text{and}\qquad
  \|\bQ\|_2=1.
$$
:::

::: proof
For every $\bx\in\fR^n$, $\|\bQ\bx\|_2^2=\bx^T\bQ^T\bQ\bx=\bx^T\bx=\|\bx\|_2^2$, so $\|\bQ\bx\|_2=\|\bx\|_2$. Since $n\geq 1$, the unit sphere is nonempty, giving $\|\bQ\|_2=1$.
:::

::: {.exercise .explore}
Does the proof of @thm-orthogonal-unit-norm require $\bQ$ to be square? Construct a rectangular matrix $\bQ\in\fR^{3\times 2}$ with $\bQ^T\bQ=\bI_2$, verify $\|\bQ\|_2=1$, and compute $\bQ\bQ^T$ to explain why $\bQ\bQ^T\neq\bI_3$ and why $\bQ^T$ does not preserve the $2$-norm of every vector in $\fR^3$.
:::

# Dual Norms

An inner product turns a vector $\by$ into the linear measurement $\bx\mapsto\by^T\bx$. The dual norm measures the largest value of this measurement on the unit ball.

::: {#def-dual-norm name="Dual Norm"}
For a norm $\|\cdot\|$ on $\fR^n$, its dual norm is
$$
\|\by\|_*
  =\max_{\|\bx\|=1}|\by^T\bx|.
$$
Viewing $\by^T$ as a $1\times n$ matrix mapping $(\fR^n,\|\cdot\|)$ to $(\fR,|\cdot|)$, $\|\by\|_*$ is simply the induced operator norm of $\by^T$ (@def-induced-matrix-norm); therefore the norm axioms and the consistency inequality
$$
|\by^T\bx|\leq\|\by\|_*\|\bx\|
$$
follow immediately from @thm-induced-norm-properties.
:::

::: {#thm-standard-dual-norms name="Duals of the Standard Norms"}
The Euclidean norm is self-dual. The $1$- and infinity norms are dual to one another:
$$
\|\by\|_{2,*}=\|\by\|_2,
  \qquad
  \|\by\|_{1,*}=\|\by\|_\infty,
  \qquad
  \|\by\|_{\infty,*}=\|\by\|_1.
$$
:::

::: proof
Trivial for $\by=\bzero$; assume $\by\neq\bzero$.

1.  For $\|\bx\|_2=1$, Cauchy–Schwarz gives $|\by^T\bx|\leq\|\by\|_2$, attained by $\bx=\by/\|\by\|_2$.

2.  For $\|\bx\|_1=1$, $|\by^T\bx|\leq\sum_i|y_i||x_i|\leq\|\by\|_\infty\sum_i|x_i|=\|\by\|_\infty$, attained by $\bx=\operatorname{sign}(y_j)\be_j$ where $|y_j|=\|\by\|_\infty$.

3.  For $\|\bx\|_\infty=1$, $|\by^T\bx|\leq\sum_i|y_i||x_i|\leq\|\by\|_1$, attained by $x_i=1$ for $y_i\geq 0$ and $x_i=-1$ for $y_i<0$.
:::

Dual norms explain why the norm used for a residual determines the norm that appears in the corresponding linear functional (a scalar-valued linear map $\bx\mapsto\by^T\bx$). They also explain the row-sum and column-sum formulas above. The transpose interchanges inputs with linear measurements, giving the useful identity
$$
\|\bA\|_1=\|\bA^T\|_\infty.
$$

# The Frobenius Norm

Matrices themselves form a vector space. When a matrix is being treated as data rather than as an operator, the natural Euclidean measurement is entrywise.

::: {#def-frobenius-norm name="Frobenius Inner Product and Norm"}
For matrices $\bA,\bB\in\fR^{m\times n}$, the Frobenius inner product is
$$
\langle\bA,\bB\rangle_F
  =\sum_{i=1}^m\sum_{j=1}^n a_{ij}b_{ij}
  =\operatorname{tr}(\bA^T\bB),
$$
where $\operatorname{tr}(\bM)=\sum_{i=1}^n m_{ii}$ denotes the trace (sum of diagonal entries) of a square matrix $\bM\in\fR^{n\times n}$. Its induced norm is
$$
\|\bA\|_F
  =\left(\sum_{i=1}^m\sum_{j=1}^n a_{ij}^2\right)^{1/2}.
$$
:::

::: {.exercise .derive}
**Frobenius geometry.** Verify the inner-product axioms for $\langle\bA,\bB\rangle_F$. Prove the matrix Cauchy–Schwarz inequality $|\langle\bA,\bB\rangle_F|\leq\|\bA\|_F\|\bB\|_F$ by treating the entries as vectors.
:::

::: {.remark name="Two different questions"}
The Frobenius norm measures the collective size of the entries. The induced $2$-norm measures the largest amplification of a vector. Both are useful, but they answer different questions. Calling both a “matrix norm” does not make them interchangeable.
:::

::: {#thm-frobenius-spectral-relations name="Bounds Relating Frobenius and Operator Norms"}
For $\bA\in\fR^{m\times n}$,
$$
\|\bA\|_2\leq\|\bA\|_F\leq\sqrt n\,\|\bA\|_2
  \qquad\text{(and more sharply }\|\bA\|_F\leq\sqrt{\min(m,n)}\,\|\bA\|_2\text{)}.
$$
For compatible matrices $\bA$ and $\bB$,
$$
\|\bA\bB\|_F\leq\|\bA\|_2\|\bB\|_F.
$$
:::

::: proofmap
Apply Cauchy–Schwarz rowwise for $\|\bA\|_2\leq\|\bA\|_F$, apply consistency columnwise (and to $\bA^T$) for the reverse bound, and columnwise to $\bA\bB$.
:::

::: proof
Let $\ba_i^T$ be row $i$ of $\bA$. For $\|\bx\|_2=1$, Cauchy–Schwarz in each row gives
$$
\|\bA\bx\|_2^2
 =\sum_{i=1}^m|\ba_i^T\bx|^2
 \leq\sum_{i=1}^m\|\ba_i\|_2^2\|\bx\|_2^2
 =\|\bA\|_F^2,
$$
so $\|\bA\|_2\leq\|\bA\|_F$. Conversely, applying consistency to each column $\bA\be_j$ ($\|\be_j\|_2=1$) gives
$$
\|\bA\|_F^2=\sum_{j=1}^n\|\bA\be_j\|_2^2
 \leq n\|\bA\|_2^2,
$$
hence $\|\bA\|_F\leq\sqrt n\,\|\bA\|_2$. By @thm-standard-dual-norms,
$$
\|\bA\|_2=\max_{\|\bx\|_2=1}\max_{\|\by\|_2=1}|\by^T\bA\bx|
 =\max_{\|\by\|_2=1}\max_{\|\bx\|_2=1}|\bx^T\bA^T\by|=\|\bA^T\|_2,
$$
so applying the column bound to $\bA^T$ gives $\|\bA\|_F=\|\bA^T\|_F\leq\sqrt m\,\|\bA\|_2$, yielding $\sqrt{\min(m,n)}$.

Finally, for $\bB=[\bb_1,\dots,\bb_k]\in\fR^{n\times k}$, applying consistency columnwise gives
$$
\|\bA\bB\|_F^2
 =\sum_{j=1}^k\|\bA\bb_j\|_2^2
 \leq\sum_{j=1}^k\|\bA\|_2^2\|\bb_j\|_2^2
 =\|\bA\|_2^2\|\bB\|_F^2,
$$
and taking square roots completes the bound.
:::

::: {.exercise .compute}
**Three induced norms.** For
$$
\bA=\begin{pmatrix}1&-2\\3&4\end{pmatrix},
$$
compute $\|\bA\|_1$ and $\|\bA\|_\infty$ using @thm-matrix-norm-formulas. Estimate $\|\bA\|_2$ from below by testing at least four unit vectors and from above using $\|\bA\|_F$ via @thm-frobenius-spectral-relations.
:::

# Matrix Condition Numbers

An invertible matrix can stretch some directions and compress others. A solve with that matrix must undo both effects. The condition number measures the total distortion.

::: {#def-condition-number-geometric name="Condition Number"}
Let $\bA\in\fR^{n\times n}$ be nonsingular and let $\|\cdot\|$ be an induced matrix norm (using the same vector norm on domain and codomain). The **condition number** of $\bA$ is
$$
\kappa(\bA)=\|\bA\|\,\|\bA^{-1}\|.
$$
:::

::: {#thm-two-sided-stretch name="Two-Sided Stretching Bound"}
Let $\bA\in\fR^{n\times n}$ be nonsingular and let $\|\cdot\|$ be an induced matrix norm (using the same vector norm on domain and codomain). For every nonzero vector $\bx\in\fR^n$,
$$
\frac{1}{\|\bA^{-1}\|}
  \leq
  \frac{\|\bA\bx\|}{\|\bx\|}
  \leq
  \|\bA\|.
$$
The ratio between the largest possible upper stretch and the guaranteed lower stretch is $\kappa(\bA)$.
:::

::: proof
Fix $\bx\neq\bzero$. By @def-induced-matrix-norm, $\|\bA\bx\|/\|\bx\|\leq\|\bA\|$. Since $\bA$ is nonsingular, $\bx=\bA^{-1}(\bA\bx)$ gives $\|\bx\|\leq\|\bA^{-1}\|\|\bA\bx\|$, and dividing by $\|\bA^{-1}\|\|\bx\|>0$ yields $1/\|\bA^{-1}\|\leq\|\bA\bx\|/\|\bx\|$. The ratio of upper to lower bound is $\|\bA\|\|\bA^{-1}\|=\kappa(\bA)$.
:::

::: {.exercise .compute}
**Conditioning as a thin ellipse.** Let $\bA=\operatorname{diag}(1,\varepsilon)$ denote the $2\times 2$ diagonal matrix with diagonal entries $1$ and $\varepsilon$, where $0<\varepsilon<1$. Describe the image of the Euclidean unit circle, compute $\|\bA\|_2$, $\|\bA^{-1}\|_2$, and the Euclidean condition number $\kappa_2(\bA)=\|\bA\|_2\|\bA^{-1}\|_2$ directly from @def-matrix-two-norm and @def-condition-number-geometric, and explain which component of a solution is sensitive to perturbations.
:::

If $\kappa(\bA)$ is near one, the matrix treats every direction comparably. If it is large, at least one direction is compressed relative to another. Recovering a component in a strongly compressed direction requires amplification by $\bA^{-1}$. Consequently, ill-conditioned linear systems can turn small data errors into large solution errors. @thm-linear-system-perturbation makes this statement quantitative.

# Further Exercises

::: {.exercise .explore}
**Entries do not determine action.** Compare
$$
\bA=\begin{pmatrix}1&1\\1&1\end{pmatrix},
    \qquad
    \bB=\begin{pmatrix}1&1\\-1&-1\end{pmatrix}.
$$
Both matrices have the same entry magnitudes. Find their ranges and null spaces, identify directions they annihilate, and explain why an entrywise description misses this structure.
:::

::: {.exercise .derive}
**Duality and transpose.** Starting from the definition of a dual norm, prove $\|\bA\|_1=\|\bA^T\|_\infty$. Then formulate the corresponding statement for an arbitrary norm and its dual.
:::

::: {#exr-norm-exercises .compute}
**Changing units.** Suppose the two coordinates of $\bx$ are measured in meters and millimeters. Introduce a diagonal scaling matrix that expresses both in meters. Derive the transformed matrix for the same linear map and compare its induced norm before and after scaling. Explain why a condition number is meaningful only after the input and output measurements have been specified.
:::
