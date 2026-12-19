---
title: 'Inner Products, Geometry, and Norms'
---

To compare an approximation with an exact vector, we need to measure their difference. Euclidean length is one possible measurement. The largest coordinate error is another, and the two can rank approximations differently. We begin with the inner product, which defines lengths and perpendicular directions, and use it to find closest points on lines and subspaces. We then study norms that measure length without requiring an inner product.

# Inner Products and Euclidean Geometry

::: {#def-inner-product name="Real Inner Product"}
An **inner product** on $\fR^n$ is a function $\langle\cdot,\cdot\rangle:\fR^n\times\fR^n\to\fR$ satisfying, for all vectors $\bx,\by,\bz$ and scalars $\alpha,\beta$,

1.  **Symmetry:** $\langle\bx,\by\rangle=\langle\by,\bx\rangle$.

2.  **Linearity:** $\langle\alpha\bx+\beta\by,\bz\rangle=\alpha\langle\bx,\bz\rangle+\beta\langle\by,\bz\rangle$.

3.  **Positive definiteness:** $\langle\bx,\bx\rangle\geq0$, with equality if and only if $\bx=\bzero$.

The standard Euclidean inner product is
$$
\langle\bx,\by\rangle_2=\bx^T\by=\sum_{i=1}^n x_i y_i.
$$
:::

::: {.exercise .check}
For $\bx=(1,2)^T$ and $\by=(2,-1)^T$, compute $\langle\bx,\by\rangle_2$. Verify the three axioms of @def-inner-product for the Euclidean inner product. Next replace it by $\langle\bx,\by\rangle_W=4x_1y_1+x_2y_2$; does $\langle\bx,\by\rangle_W$ still vanish?
:::

The Euclidean formula is a familiar example of these axioms. If $\bx=(x_1,x_2)^T$, then $\langle\bx,\bx\rangle=x_1^2+x_2^2$ is the square of its length. An inner product allows us to use the same arguments after changing the way directions are weighted. The inequalities below follow from the axioms, so they apply to every such choice.

::: {#def-inner-product-norm name="Norm Induced by an Inner Product"}
Every inner product defines a length functional by
$$
\|\bx\|=\sqrt{\langle\bx,\bx\rangle}.
$$
For the Euclidean inner product this gives
$$
\|\bx\|_2=\sqrt{\bx^T\bx}.
$$
Positivity and homogeneity follow immediately from @def-inner-product; @cor-inner-product-triangle below establishes the triangle inequality, confirming that $\|\cdot\|$ satisfies all three vector-norm axioms of @def-vector-norm-intro.
:::

The square root is chosen so that scaling a vector by $\alpha$ scales its length by $|\alpha|$. The triangle inequality is less immediate and follows from the Cauchy–Schwarz inequality.

::: {#thm-cauchy-schwarz name="Cauchy–Schwarz Inequality"}
For every real inner product and all vectors $\bx,\by$,
$$
|\langle\bx,\by\rangle|\leq\|\bx\|\,\|\by\|.
$$
Equality holds if and only if $\bx$ and $\by$ are linearly dependent.
:::

::: proof
The case $\by=\bzero$ is trivial (both sides vanish and the pair is dependent). Assume $\by\neq\bzero$, so $\|\by\|^2>0$. For every $t\in\fR$, positive definiteness gives
$$
0\leq\|\bx-t\by\|^2=\|\bx\|^2-2t\langle\bx,\by\rangle+t^2\|\by\|^2.
$$
Setting $t=\langle\bx,\by\rangle/\|\by\|^2$ yields
$$
0\leq\|\bx\|^2-\frac{\langle\bx,\by\rangle^2}{\|\by\|^2},
$$
so $|\langle\bx,\by\rangle|\leq\|\bx\|\,\|\by\|$. Equality holds iff $\|\bx-t\by\|^2=0$, i.e., $\bx=t\by$, which (together with $\by=\bzero$) is linear dependence.
:::

::: {#cor-inner-product-triangle name="Triangle Inequality for an Inner-Product Norm"}
For all vectors $\bx$ and $\by$,
$$
\|\bx+\by\|\leq\|\bx\|+\|\by\|.
$$
:::

::: proof
By @thm-cauchy-schwarz,
$$
\|\bx+\by\|^2
  =\|\bx\|^2+2\langle\bx,\by\rangle+\|\by\|^2
  \leq\|\bx\|^2+2\|\bx\|\,\|\by\|+\|\by\|^2
  =(\|\bx\|+\|\by\|)^2,
$$
and taking nonnegative square roots gives $\|\bx+\by\|\leq\|\bx\|+\|\by\|$.
:::

::: {.exercise .derive}
Using the proof of @cor-inner-product-triangle and the equality characterization in @thm-cauchy-schwarz, determine all pairs $\bx,\by$ for which equality $\|\bx+\by\|=\|\bx\|+\|\by\|$ holds (treat the case in which one vector is zero separately). Also verify directly from @def-inner-product that $\|\alpha\bx\|=|\alpha|\|\bx\|$ and that $\|\bx\|\geq 0$ with equality if and only if $\bx=\bzero$.
:::

::: {#def-angle-orthogonality name="Angle and Orthogonality"}
Two vectors $\bx$ and $\by$ (either of which may be zero) are **orthogonal**, written $\bx\perp\by$, when $\langle\bx,\by\rangle=0$. For nonzero vectors $\bx$ and $\by$, their **angle** $\theta\in[0,\pi]$ is defined by
$$
\cos\theta=\frac{\langle\bx,\by\rangle}{\|\bx\|\,\|\by\|}.
$$
@thm-cauchy-schwarz guarantees that the right-hand side lies in $[-1,1]$.
:::

::: {#thm-pythagorean name="Pythagorean Theorem and Its Converse"}
For vectors $\bx$ and $\by$ in a real inner-product space,
$$
\bx\perp\by
  \quad\Longleftrightarrow\quad
  \|\bx+\by\|^2=\|\bx\|^2+\|\by\|^2.
$$
:::

::: {.exercise .derive}
Expand $\langle\bx+\by,\bx+\by\rangle$ and prove both directions of @thm-pythagorean. Explain where the assumption of a real inner product is used.
:::

# Orthogonal Projection

The coefficient used in the proof of Cauchy–Schwarz has a geometric meaning. It selects the point on the line through $\by$ that is closest to $\bx$.

::: {#def-vector-projection name="Projection onto a Nonzero Vector"}
For $\by\neq\bzero$, the orthogonal projection of $\bx$ onto the line spanned by $\by$ is
$$
\operatorname{proj}_{\by}(\bx)
  =\frac{\langle\bx,\by\rangle}{\langle\by,\by\rangle}\by.
$$
The residual $\bx-\operatorname{proj}_{\by}(\bx)$ is orthogonal to $\by$.
:::

::: {#thm-line-projection name="Closest Point on a Line"}
Let $\by\neq\bzero$ and let
$$
\alpha=\frac{\langle\bx,\by\rangle}{\langle\by,\by\rangle}.
$$
Then $\alpha\by$ is the unique closest point to $\bx$ among all scalar multiples of $\by$:
$$
\|\bx-\alpha\by\|\leq\|\bx-\beta\by\|
  \qquad\text{for every }\beta\in\fR.
$$
:::

::: proof
Set $\br=\bx-\alpha\by$; since $\by\neq\bzero$, $\langle\by,\by\rangle>0$ and $\langle\br,\by\rangle=\langle\bx,\by\rangle-\alpha\langle\by,\by\rangle=0$. For any $\beta\in\fR$, writing $\bx-\beta\by=\br+(\alpha-\beta)\by$ yields
$$
\|\bx-\beta\by\|^2
 =\|\br\|^2+2(\alpha-\beta)\langle\br,\by\rangle+(\alpha-\beta)^2\|\by\|^2
 =\|\br\|^2+(\alpha-\beta)^2\|\by\|^2\geq\|\br\|^2,
$$
with equality iff $\beta=\alpha$ because $\|\by\|^2>0$.
:::

::: {#def-orthogonal-complement name="Orthogonal Complement"}
For a subspace $S\subseteq\fR^n$, its orthogonal complement is
$$
S^\perp=\{\bz\in\fR^n:\langle\bz,\bs\rangle=0\text{ for every }\bs\in S\}.
$$
:::

::: {#def-orthonormal-set name="Orthonormal Set and Basis"}
Vectors $\bq_1,\dots,\bq_k$ in an inner-product space form an **orthonormal set** if $\langle\bq_i,\bq_j\rangle=\delta_{ij}$ for all $1\leq i,j\leq k$, where $\delta_{ij}=1$ if $i=j$ and $0$ otherwise. Every orthonormal set is linearly independent (if $\sum_j c_j\bq_j=\bzero$, taking the inner product with $\bq_i$ yields $c_i=0$). An orthonormal set that spans a subspace $S$ is an **orthonormal basis** of $S$. With respect to the Euclidean inner product, the columns of $\bQ\in\fR^{n\times k}$ form an orthonormal set if and only if $\bQ^T\bQ=\bI_k$.
:::

::: {#thm-subspace-projection name="Projection onto a Subspace with an Orthonormal Basis"}
With respect to the Euclidean inner product, let the columns of $\bQ\in\fR^{n\times k}$ be an orthonormal basis for a subspace $S\subseteq\fR^n$ (@def-orthonormal-set). Then
$$
\bP=\bQ\bQ^T
$$
is the orthogonal projector onto $S$. Every vector $\bx\in\fR^n$ has the unique decomposition
$$
\bx=\bP\bx+(\bI-\bP)\bx,
  \qquad
  \bP\bx\in S,
  \qquad
  (\bI-\bP)\bx\in S^\perp.
$$
Moreover, $\bP\bx$ is the unique point in $S$ closest to $\bx$ in the Euclidean norm.
:::

::: proofmap
Check $\bP\bx\in S$ and $(\bI-\bP)\bx\in S^\perp$ via $\bQ^T\bQ=\bI_k$, deduce uniqueness from $S\cap S^\perp=\{\bzero\}$, and apply @thm-pythagorean.
:::

::: proof
Since $\bQ^T\bQ=\bI_k$, $\bP\bx=\bQ(\bQ^T\bx)$ is a linear combination of the columns of $\bQ$, so $\bP\bx\in S$. For any $\bs=\bQ\bc\in S$,
$$
\bs^T(\bx-\bP\bx)=\bc^T\bQ^T(\bx-\bQ\bQ^T\bx)=\bc^T(\bQ^T\bx-\bQ^T\bx)=0,
$$
so $(\bI-\bP)\bx\in S^\perp$. If also $\bx=\bs+\bz$ with $\bs\in S$ and $\bz\in S^\perp$, then $\bs-\bP\bx=(\bI-\bP)\bx-\bz\in S\cap S^\perp$, giving $\|\bs-\bP\bx\|_2^2=0$, so $\bs=\bP\bx$ and $\bz=(\bI-\bP)\bx$.

Finally, for any $\bs\in S$, $\bx-\bs=(\bx-\bP\bx)+(\bP\bx-\bs)$ sums vectors in $S^\perp$ and $S$, so @thm-pythagorean gives
$$
\|\bx-\bs\|_2^2=\|\bx-\bP\bx\|_2^2+\|\bP\bx-\bs\|_2^2,
$$
uniquely minimized at $\bs=\bP\bx$.
:::

::: {.exercise .check}
**Orthogonal versus oblique projection.** Let
$$
\bP=\begin{pmatrix}1&-2\\0&0\end{pmatrix}.
$$
Verify that $\bP^2=\bP$ but $\bP^T\neq\bP$. Find its range and null space. Give a vector for which $\bP\bx$ is not the closest point in the range of $\bP$.
:::

::: {.exercise .derive}
**Projection and uniqueness.** Let $S\subseteq\fR^n$ have orthonormal basis matrix $\bQ$. Prove directly that $\bP=\bQ\bQ^T$ satisfies $\bP^T=\bP$ and $\bP^2=\bP$. Conversely, defining a matrix $\bP\in\fR^{n\times n}$ to be the orthogonal projector onto $S=\mathcal{R}(\bP)$ (with respect to the Euclidean inner product) if $\bP\bx\in S$ and $(\bI-\bP)\bx\in S^\perp$ for every $\bx\in\fR^n$, prove that $\bP$ is an orthogonal projector onto $\mathcal{R}(\bP)$ if and only if $\bP^T=\bP$ and $\bP^2=\bP$.
:::

::: {.remark name="Normal equations for a general basis"}
For an orthonormal basis, the projection coefficients are simply the inner products $\bQ^T\bx$. If the basis columns are stored in a general matrix $\bV\in\fR^{n\times k}$ with **full column rank** (meaning its columns are linearly independent), the closest vector $\bV\bc$ instead satisfies the normal equations
$$
\bV^T\bV\bc=\bV^T\bx.
$$
The matrix $\bV^T\bV$ records all pairwise inner products between the basis vectors; orthogonality reduces it to $\bI_k$. This is the first reason orthogonal bases simplify computation, a theme developed systematically in [Linear Least Squares](least-squares.md).
:::

# Vector Norms

An inner product supplies both length and angle. A norm keeps only the notion of length. This weaker structure is enough for error bounds and convergence, even when no meaningful angle is available.

::: {#def-vector-norm-intro name="Vector Norm"}
A function $\|\cdot\|:\fR^n\to\fR$ is a **vector norm** if, for all vectors $\bx,\by$ and scalars $\alpha$,

1.  $\|\bx\|\geq0$, with equality if and only if $\bx=\bzero$.

2.  $\|\alpha\bx\|=|\alpha|\|\bx\|$.

3.  $\|\bx+\by\|\leq\|\bx\|+\|\by\|$.
:::

::: {#def-p-norms-intro name="The Standard $1$-, $2$-, and Infinity Norms"}
For $\bx\in\fR^n$,
$$
\begin{align*}
  \|\bx\|_1&=\sum_{i=1}^n|x_i|,
  &
  \|\bx\|_2&=\left(\sum_{i=1}^n x_i^2\right)^{1/2},
  &
  \|\bx\|_\infty&=\max_{1\leq i\leq n}|x_i|.
\end{align*}
$$
More generally, for $1\leq p<\infty$,
$$
\|\bx\|_p=\left(\sum_{i=1}^n|x_i|^p\right)^{1/p}.
$$
For $p=1$ and $p=\infty$, the triangle inequality follows directly from the scalar inequality $|a+b|\leq|a|+|b|$; for $p=2$, it is @cor-inner-product-triangle; for general $1<p<\infty$, it is Minkowski’s inequality [@hornjohnson2012; @meyer2000].
:::

For an exact vector $\bx$ and an approximation $\hat{\bx}$, the absolute error in a chosen norm is $\|\hat{\bx}-\bx\|$. If $\bx\neq\bzero$, its relative error is $\|\hat{\bx}-\bx\|/\|\bx\|$. The norm and scale must be stated together. An error of one unit may be small in one application and unacceptable in another.

Each norm answers a different question. The $1$-norm measures total magnitude across coordinates. The $2$-norm measures Euclidean energy. The infinity norm measures the largest coordinate error. A tolerance stated without a norm is therefore incomplete.

::: example
Let $\bx=(1,1,1,1)^T$ and $\by=(4,0,0,0)^T$. Both vectors satisfy $\|\bx\|_1=\|\by\|_1=4$, but
$$
\|\bx\|_2=2,
  \qquad
  \|\by\|_2=4,
  \qquad
  \|\bx\|_\infty=1,
  \qquad
  \|\by\|_\infty=4.
$$
The vectors have the same total magnitude, but one distributes it evenly and the other concentrates it in one coordinate. No single norm measures every interpretation of size.
:::

::: {#thm-standard-norm-comparison name="Sharp Comparisons of the Standard Norms"}
For every $\bx\in\fR^n$,
$$
\|\bx\|_\infty
  \leq\|\bx\|_2
  \leq\|\bx\|_1
  \leq\sqrt{n}\,\|\bx\|_2
  \leq n\|\bx\|_\infty.
$$
The factors $\sqrt n$ and $n$ cannot be replaced by smaller constants that work for every vector.
:::

::: proof
Picking $k$ with $|x_k|=\|\bx\|_\infty$ and using $|x_i|\leq\|\bx\|_\infty$ for all $i$ gives
$$
\|\bx\|_\infty^2=x_k^2\leq\sum_{i=1}^n x_i^2=\|\bx\|_2^2\leq n\|\bx\|_\infty^2,
$$
so $\|\bx\|_\infty\leq\|\bx\|_2\leq\sqrt n\,\|\bx\|_\infty$ (hence $\sqrt n\,\|\bx\|_2\leq n\|\bx\|_\infty$). Next,
$$
\|\bx\|_1^2=\sum_{i=1}^n|x_i|^2+2\sum_{i<j}|x_i||x_j|\geq\|\bx\|_2^2,
$$
and Cauchy–Schwarz on $(|x_1|,\dots,|x_n|)^T$ and $(1,\dots,1)^T$ gives
$$
\|\bx\|_1=\sum_{i=1}^n|x_i|\leq\sqrt{\sum_{i=1}^n|x_i|^2}\sqrt{\sum_{i=1}^n 1^2}=\sqrt n\,\|\bx\|_2.
$$
Sharpness: $\be_1$ has $\|\be_1\|_\infty=\|\be_1\|_2=\|\be_1\|_1=1$, while $\mathbf{1}=(1,\dots,1)^T$ has $\|\mathbf{1}\|_\infty=1$, $\|\mathbf{1}\|_2=\sqrt n$, and $\|\mathbf{1}\|_1=n$.
:::

::: {.exercise .derive}
Characterize all vectors $\bx\in\fR^n$ for which equality holds in each of the four inequalities of @thm-standard-norm-comparison: $\|\bx\|_\infty\leq\|\bx\|_2$, $\|\bx\|_2\leq\|\bx\|_1$, $\|\bx\|_1\leq\sqrt n\,\|\bx\|_2$, and $\sqrt n\,\|\bx\|_2\leq n\|\bx\|_\infty$.
:::

::: {#thm-norm-equivalence-intro name="Equivalence of Norms in Fixed Finite Dimension"}
For any two norms $\|\cdot\|_\alpha$ and $\|\cdot\|_\beta$ on $\fR^n$, there are constants $c,C>0$ such that
$$
c\|\bx\|_\beta\leq\|\bx\|_\alpha\leq C\|\bx\|_\beta
  \qquad\text{for every }\bx\in\fR^n.
$$
Consequently, the two norms define the same convergent sequences on a fixed $\fR^n$.
:::

::: proofmap
Bound $\|\cdot\|_\alpha$ above by $\|\cdot\|_2$ to get Lipschitz continuity, invoke compactness on the Euclidean unit sphere, then rescale and compare.
:::

::: proof
Compare $\|\cdot\|_\alpha$ with $\|\cdot\|_2$ [@hornjohnson2012]. Setting $C_\alpha=(\sum_{i=1}^n\|\be_i\|_\alpha^2)^{1/2}$, the triangle inequality and Cauchy–Schwarz give
$$
\|\bx\|_\alpha
 \leq\sum_{i=1}^n|x_i|\|\be_i\|_\alpha
 \leq\left(\sum_{i=1}^n|x_i|^2\right)^{1/2}\left(\sum_{i=1}^n\|\be_i\|_\alpha^2\right)^{1/2}
 =C_\alpha\|\bx\|_2.
$$
By the reverse triangle inequality, $|\|\bx\|_\alpha-\|\by\|_\alpha|\leq\|\bx-\by\|_\alpha\leq C_\alpha\|\bx-\by\|_2$, so $\|\cdot\|_\alpha$ is continuous with respect to $\|\cdot\|_2$.

The Euclidean unit sphere $\{\bx\in\fR^n:\|\bx\|_2=1\}$ is closed and bounded, hence compact (Heine–Borel). By the Extreme Value Theorem, $\|\cdot\|_\alpha$ attains its minimum $m_\alpha$ and maximum $M_\alpha$ on this sphere, with $m_\alpha>0$ by positive definiteness (no sphere point is $\bzero$). By homogeneity, for $\bx\neq\bzero$ (and trivially for $\bx=\bzero$),
$$
m_\alpha\|\bx\|_2\leq\|\bx\|_\alpha\leq M_\alpha\|\bx\|_2.
$$
Combining with $m_\beta\|\bx\|_2\leq\|\bx\|_\beta\leq M_\beta\|\bx\|_2$ yields
$$
\frac{m_\alpha}{M_\beta}\|\bx\|_\beta
 \leq\|\bx\|_\alpha
 \leq\frac{M_\alpha}{m_\beta}\|\bx\|_\beta,
$$
with $c=m_\alpha/M_\beta>0$ and $C=M_\alpha/m_\beta>0$. Finally, $c\|\bx^{(k)}-\bx\|_\beta\leq\|\bx^{(k)}-\bx\|_\alpha\leq C\|\bx^{(k)}-\bx\|_\beta$ shows both norms have the same convergent sequences.
:::

::: {.remark name="Equivalent does not mean interchangeable"}
Norm equivalence says that convergence in one norm implies convergence in another when the dimension is fixed. It does not say that the numerical values or bounds are equally useful. The comparison constants may grow with $n$. A bound containing $\sqrt n$ may be harmless for ten unknowns and useless for ten million.
:::

The $2$-norm is induced by an inner product. The $1$- and infinity norms are not. The difference is visible in the geometry of their unit balls and in a simple algebraic identity.

::: {#thm-parallelogram name="Parallelogram Identity"}
Every norm induced by an inner product satisfies
$$
\|\bx+\by\|^2+\|\bx-\by\|^2
  =2\|\bx\|^2+2\|\by\|^2.
$$
:::

::: {.exercise .derive}
Prove @thm-parallelogram by expanding $\|\bx+\by\|^2=\langle\bx+\by,\bx+\by\rangle$ and $\|\bx-\by\|^2=\langle\bx-\by,\bx-\by\rangle$ and adding; which cross terms cancel? Then recover $\langle\bx,\by\rangle$ both from expanding $\|\bx+\by\|^2$ alone (in terms of $\|\bx+\by\|$, $\|\bx\|$, and $\|\by\|$) and by subtracting the two expansions to obtain the polarization identity $\langle\bx,\by\rangle=\tfrac14(\|\bx+\by\|^2-\|\bx-\by\|^2)$.
:::

::: example
Take $\bx=(1,0)^T$ and $\by=(0,1)^T$. For the $1$-norm, the left side of the parallelogram identity equals $2^2+2^2=8$, while the right side equals $2+2=4$. Thus the $1$-norm cannot come from any inner product.
:::

::: {.exercise .explore}
**A norm without angles.** Use @thm-parallelogram to prove that neither $\|\cdot\|_\infty$ nor $\|\cdot\|_p$ for $p\in[1,\infty)\setminus\{2\}$ on $\fR^2$ can be induced by an inner product. Explain which step of the orthogonal projection argument fails when only a general norm is available.
:::

::: {#def-weighted-inner-product name="Weighted Inner Product"}
Let $\bW\in\fR^{n\times n}$ be symmetric and satisfy $\bx^T\bW\bx>0$ for every nonzero $\bx$. Then
$$
\langle\bx,\by\rangle_{\bW}=\bx^T\bW\by,
  \qquad
  \|\bx\|_{\bW}=\sqrt{\bx^T\bW\bx}
$$
define an inner product and its induced norm.
:::

::: {.exercise .compute}
**Weighted geometry.** Let
$$
\bW=\begin{pmatrix}4&0\\0&1\end{pmatrix}.
$$
Verify the inner-product axioms for $\langle\bx,\by\rangle_{\bW}$. Sketch the unit sphere $\|\bx\|_{\bW}=1$, find the $\bW$-orthogonal complement of $(1,1)^T$, and compute the $\bW$-orthogonal projection of $(1,0)^T$ onto the line spanned by $(1,1)^T$.
:::

A weighted inner product changes the geometry in which lengths and angles are measured. Directions with large quadratic weight are expensive, and directions with small weight are cheap. In a finite-element method the weight may represent physical energy. In statistics it may account for unequal uncertainty. In optimization it may encode local curvature. The chapter on positive definite matrices develops this geometry further.

# Further Exercises

::: {.exercise .derive}
**Cauchy–Schwarz as a one-variable minimization.** For fixed $\bx$ and nonzero $\by$, minimize $\|\bx-t\by\|_2^2$ over $t\in\fR$. Derive the minimizing coefficient, the projection formula, and Cauchy–Schwarz from the non-negativity of the minimum.
:::

::: {#exr-inner-product-norm-exercises .compute}
**The norm is part of the question.** Two approximations have error vectors $\boldsymbol{\delta}_1=(10^{-3},\ldots,10^{-3})^T$ and $\boldsymbol{\delta}_2=(10^{-2},0,\ldots,0)^T$ in $\fR^{1000}$. Compare them in the $1$-, $2$-, and infinity norms. State which approximation is preferable under each measurement and explain why no ranking is meaningful until the application chooses a norm.
:::
