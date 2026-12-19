---
title: 'Linear Least Squares'
---

Suppose the columns of $\bA$ describe the responses available to a model. Every prediction has the form $\bA\bx$ and therefore lies in the column space of $\bA$. If an observation $\bb$ lies outside that space, no choice of parameters can fit it exactly. Least squares asks for the point in the column space closest to the observation.

The Euclidean criterion adds the squares of the individual errors. Squaring prevents positive and negative errors from cancelling and gives greater weight to larger errors. Other norms express different choices about how errors should be measured.

# The Geometric Problem

::: {#def-least-squares-prob name="Linear Least-Squares Problem"}
For $\bA\in\fR^{m\times n}$ and $\bb\in\fR^m$, the linear least-squares problem is
$$
\min_{\bx\in\fR^n}\|\bA\bx-\bb\|_2^2
    =
    \min_{\bx\in\fR^n}
    \sum_{i=1}^m
    \left(\sum_{j=1}^n a_{ij}x_j-b_i\right)^2.
$$
The residual associated with $\bx$ is $\br(\bx)=\bb-\bA\bx$.
:::

::: example
Suppose three measurements of one constant are $1$, $2$, and $6$. A fitted constant $c$ predicts $(c,c,c)^T$, so the squared error is
$$
(c-1)^2+(c-2)^2+(c-6)^2=3(c-3)^2+14.
$$
It is smallest at $c=3$. The residual $(-2,-1,3)^T$ is perpendicular to $(1,1,1)^T$, the direction in which the predictions can move. The residual itself is nonzero because the observations disagree.
:::

::: {.exercise .derive}
Replace the three observations by $b_1,\ldots,b_m$. Complete the square to show that their mean gives the best fitted constant. Show that the residual entries sum to zero. Why would minimizing the sum of the errors without squaring them fail to define the same problem?
:::

For a general matrix, changing coefficient $x_j$ moves the fitted vector along column $\ba_j$. At a closest point, movement in either direction along that column cannot decrease the squared distance. This requires the residual to be perpendicular to every column. The word *normal* in the next theorem means perpendicular.

::: {#thm-normal-equations name="Orthogonal Characterization and Normal Equations"}
A vector $\widehat{\bx}$ is a least-squares minimizer if and only if its residual is orthogonal to every column of $\bA$:
$$
\br=\bb-\bA\widehat{\bx}
    \perp\mathcal{R}(\bA).
$$
Equivalently,
$$
\bA^T\br=\bzero,
    \qquad
    \bA^T\bA\widehat{\bx}=\bA^T\bb.
$$
These are the **normal equations**. A minimizer always exists, its fitted vector $\bA\widehat{\bx}$ is unique, and the minimizer $\widehat{\bx}$ itself is unique exactly when the columns of $\bA$ are linearly independent.
:::

::: proofmap
Prove sufficiency by Pythagoras, necessity by differentiating a 1D quadratic slice, existence via @thm-subspace-projection, and uniqueness from Pythagorean equality.
:::

::: proof
Write $\bb-\bA\bx = (\bb-\bA\widehat{\bx}) + \bA(\widehat{\bx}-\bx)$. If $\br = \bb-\bA\widehat{\bx} \perp \mathcal{R}(\bA)$, orthogonality and Pythagoras give
$$
\|\bb-\bA\bx\|_2^2
    = \|\bb-\bA\widehat{\bx}\|_2^2 + \|\bA(\widehat{\bx}-\bx)\|_2^2
    \ge \|\bb-\bA\widehat{\bx}\|_2^2,
$$
with equality iff $\bA(\widehat{\bx}-\bx)=\bzero$; hence $\widehat{\bx}$ is a minimizer.

Conversely, if $\widehat{\bx}$ is a minimizer, then for any $\bv\in\fR^n$,
$$
\phi(t)
    = \|\bb-\bA(\widehat{\bx}+t\bv)\|_2^2
    = \|\br\|_2^2 - 2t\,\bv^T\bA^T\br + t^2\|\bA\bv\|_2^2
$$
is minimized at $t=0$, forcing $\phi'(0) = -2\bv^T\bA^T\br = 0$ for all $\bv\in\fR^n$. Choosing $\bv=\be_j$ gives $\bA^T\br=\bzero$, i.e., $\br\perp\mathcal{R}(\bA)$ and $\bA^T\bA\widehat{\bx}=\bA^T\bb$.

For existence, @thm-subspace-projection yields the orthogonal projection $\widehat{\bb}\in\mathcal{R}(\bA)$ of $\bb$ with $\bb-\widehat{\bb}\perp\mathcal{R}(\bA)$; any $\widehat{\bx}$ satisfying $\bA\widehat{\bx}=\widehat{\bb}$ is a minimizer by sufficiency.

If $\widehat{\bx}_1,\widehat{\bx}_2$ are minimizers, necessity gives $\bb-\bA\widehat{\bx}_1\perp\mathcal{R}(\bA)$, so the Pythagorean identity yields $\|\bA(\widehat{\bx}_1-\widehat{\bx}_2)\|_2^2=0$, hence $\bA\widehat{\bx}_1=\bA\widehat{\bx}_2$ and $\widehat{\bx}_1-\widehat{\bx}_2\in\mathcal{N}(\bA)$. Thus $\widehat{\bx}$ is unique iff $\mathcal{N}(\bA)=\{\bzero\}$ (full column rank), since any $\bz\in\mathcal{N}(\bA)\setminus\{\bzero\}$ gives a distinct minimizer $\widehat{\bx}_1+\bz$.
:::

::: {.remark name="Gradient derivation"}
The same condition follows by differentiating one coordinate at a time. For $f(\bx)=\tfrac12\|\bA\bx-\bb\|_2^2$, hold every coordinate except $x_j$ fixed. Then
$$
\frac{\partial f}{\partial x_j}=\ba_j^T(\bA\bx-\bb).
$$
The vector of these partial derivatives is called the gradient. Its vanishing gives the normal equations. The proof above also establishes sufficiency, which does not follow merely from setting derivatives to zero for an arbitrary function.
:::

::: {.remark name="Positive definiteness of the normal matrix"}
When $\bA$ has full column rank, $\bA^T\bA$ is SPD because
$$
\bx^T\bA^T\bA\bx=\|\bA\bx\|_2^2>0
$$
for every nonzero $\bx$. In particular, the normal equations can be solved by Cholesky factorization (@thm-cholesky) and have a unique solution.
:::

The normal equations replace the rectangular problem by a square one, but forming $\bA^T\bA$ hides the geometry and worsens sensitivity. QR instead chooses orthonormal coordinates adapted to the column space.

::: {#thm-least-squares-qr name="Least-Squares Solution by QR"}
Let $\bA\in\fR^{m\times n}$ ($m\geq n$) have full column rank and thin QR factorization $\bA=\bQ_1\bR_1$. Then $\bR_1$ is nonsingular, and the unique least-squares solution is obtained from the upper triangular system
$$
\bR_1\widehat{\bx}=\bQ_1^T\bb.
$$
The fitted vector and residual are
$$
\widehat{\bb}=\bQ_1\bQ_1^T\bb,
    \qquad
    \br=(\bI-\bQ_1\bQ_1^T)\bb.
$$
:::

::: proof
Extend $\bQ_1$ to a full orthogonal matrix $\bQ = (\bQ_1 \bQ_2)\in\fR^{m\times m}$ with $\bQ_2^T\bQ_1=\bzero$ (@def-qr, @thm-qr-existence). By @thm-orthogonal-invariance,
$$
\|\bA\bx-\bb\|_2^2
    = \|\bQ^T(\bQ_1\bR_1\bx - \bb)\|_2^2
    = \left\|\begin{pmatrix}\bR_1\bx - \bQ_1^T\bb\\ -\bQ_2^T\bb\end{pmatrix}\right\|_2^2
    = \|\bR_1\bx-\bQ_1^T\bb\|_2^2 + \|\bQ_2^T\bb\|_2^2.
$$
Full column rank implies $\bR_1$ is nonsingular ($\bR_1\bz=\bzero \implies \bA\bz=\bQ_1\bR_1\bz=\bzero \implies \bz=\bzero$). Since $\|\bQ_2^T\bb\|_2^2$ is independent of $\bx$, the unique minimizer solves $\bR_1\widehat{\bx}=\bQ_1^T\bb$ [@golubvanloan2013], yielding
$$
\widehat{\bb} = \bA\widehat{\bx} = \bQ_1\bR_1(\bR_1^{-1}\bQ_1^T\bb) = \bQ_1\bQ_1^T\bb,
    \qquad
    \br = \bb - \widehat{\bb} = (\bI - \bQ_1\bQ_1^T)\bb.
$$
:::

::: {.exercise .derive}
Let $\bW$ be SPD, defining the weighted inner product of @def-weighted-inner-product and the $\bW$-norm of @def-a-norm. Weighted least squares minimizes $\|\bA\bx-\bb\|_{\bW}^2$. Prove that the residual is $\bW$-orthogonal to $\mathcal{R}(\bA)$ and derive $\bA^T\bW\bA\bx=\bA^T\bW\bb$. Explain what statistical or physical information the weight matrix expresses.
:::

::: {.remark name="Conditioning of least squares and Householder QR"}
For a rectangular matrix $\bA\in\fR^{m\times n}$ with full column rank, @thm-svd-norms defines the rectangular condition number $\kappa_2(\bA)=\sigma_1/\sigma_n$ and proves $\kappa_2(\bA^T\bA)=\kappa_2(\bA)^2$. Perturbation theory shows that the sensitivity of the least-squares solution itself scales as $O\bigl(\kappa_2(\bA) + \kappa_2(\bA)^2\tan\theta\bigr)$, where $\sin\theta = \|\br\|_2/\|\bb\|_2$ measures the relative residual [@bjorck1996; @higham2002]. Because forming the normal equations squares the condition number regardless of residual size, its forward error can reach $O(\kappa_2(\bA)^2 u)$. Householder QR avoids forming $\bA^T\bA$ and achieves $O(\kappa_2(\bA)u)$ accuracy in the small-residual regime ($\tan\theta \ll 1$), making it the safer dense default. The normal equations remain useful when $m\gg n$, special structure, or repeated updates make the cost trade-off worthwhile and $\kappa_2(\bA)$ is modest.
:::

::: example
Fitting $y=c_0+c_1t$ to $(0,1)$, $(1,2)$, and $(2,4)$ gives
$$
\bA=\begin{pmatrix}1&0\\1&1\\1&2\end{pmatrix},
    \qquad
    \bb=\begin{pmatrix}1\\2\\4\end{pmatrix}.
$$
The solution is $c_0=5/6$ and $c_1=3/2$. The residual is orthogonal to both the constant column and the time column. Hence its entries sum to zero and have zero first moment with respect to the sample times.
:::

# Rank-Deficient Problems

::: {#thm-min-norm-svd name="All Minimizers and the Minimum-Norm Choice"}
Let $\widehat{\bx}$ be any least-squares minimizer. Then every minimizer has the form
$$
\widehat{\bx}+\bz,
    \qquad \bz\in\mathcal{N}(\bA).
$$
Among them there is exactly one vector of smallest Euclidean norm. It is characterized by
$$
\widehat{\bx}_{\min}\perp\mathcal{N}(\bA),
    \qquad\text{equivalently}\qquad
    \widehat{\bx}_{\min}\in\mathcal{R}(\bA^T).
$$
:::

::: proof
By uniqueness of the fitted vector (@thm-normal-equations), $\bx'$ is a minimizer iff $\bA\bx'=\bA\widehat{\bx}$, i.e., $\bx'-\widehat{\bx}\in\mathcal{N}(\bA)$, so the minimizer set is $\widehat{\bx}+\mathcal{N}(\bA)$. Decompose $\widehat{\bx} = \widehat{\bx}_{\perp} + \widehat{\bx}_0$ with $\widehat{\bx}_0\in\mathcal{N}(\bA)$ and $\widehat{\bx}_{\perp}\in\mathcal{N}(\bA)^\perp$ (@thm-subspace-projection). For any $\bz\in\mathcal{N}(\bA)$, $\widehat{\bx}_0+\bz\in\mathcal{N}(\bA)$ is orthogonal to $\widehat{\bx}_{\perp}$, whence
$$
\|\widehat{\bx}+\bz\|_2^2
    = \|\widehat{\bx}_{\perp}\|_2^2 + \|\widehat{\bx}_0 + \bz\|_2^2
    \ge \|\widehat{\bx}_{\perp}\|_2^2,
$$
uniquely minimized at $\bz = -\widehat{\bx}_0$, giving $\widehat{\bx}_{\min} = \widehat{\bx}_{\perp}\in\mathcal{N}(\bA)^\perp = \mathcal{R}(\bA^T)$ (@thm-fundamental-subspaces-orthogonality).
:::

::: {.exercise .derive name="Minimum-norm solution of a full-row-rank underdetermined system"}
Suppose $\bA\in\fR^{m\times n}$ ($m<n$) has full row rank $m$, so $\bA\bx=\bb$ is consistent for every $\bb\in\fR^m$. Using @thm-min-norm-svd, write $\widehat{\bx}_{\min}=\bA^T\by$ for some $\by\in\fR^m$, prove that $\bA\bA^T$ is SPD, and deduce the explicit formula
$$
\widehat{\bx}_{\min} = \bA^T(\bA\bA^T)^{-1}\bb.
$$
How can this formula be computed using the thin QR factorization of $\bA^T$ without forming $\bA\bA^T$?
:::

If a column combination is nearly zero, a large change in its coefficients produces little change in the predictions. Noisy observations can then determine those coefficients poorly. One way to control this sensitivity is to penalize large coefficient vectors, while allowing a larger residual. The parameter in the following definition specifies the strength of that preference.

::: {#def-ridge-regression name="Tikhonov Regularization"}
For $\bA\in\fR^{m\times n}$, $\bb\in\fR^m$, and $\lambda>0$, Tikhonov or ridge regularization solves
$$
\min_{\bx\in\fR^n}
    \left(\|\bA\bx-\bb\|_2^2+\lambda\|\bx\|_2^2\right).
$$
It trades residual fit against parameter size. The problem is equivalently the augmented least-squares problem
$$
\min_{\bx\in\fR^n}
    \left\|
    \begin{pmatrix}\bA\\\sqrt{\lambda}\bI_n\end{pmatrix}\bx
    -
    \begin{pmatrix}\bb\\\bzero\end{pmatrix}
    \right\|_2^2
    \qquad (\bzero\in\fR^n),
$$
and its normal equations are
$$
(\bA^T\bA+\lambda\bI_n)\bx=\bA^T\bb.
$$
:::

::: {.exercise .derive}
For the scalar problem $\min_x\{(ax-b)^2+\lambda x^2\}$, derive $x=ab/(a^2+\lambda)$. Compare its sensitivity to $b$ with that of $x=b/a$ when $a$ is small. For a general matrix, prove $\bA^T\bA+\lambda\bI_n$ is SPD whenever $\lambda>0$, even if $\bA$ has dependent columns.
:::

::: {.remark name="Interpretation of regularization"}
Regularization also adds a modeling assumption. Among models with similar fit, it prefers smaller parameter vectors. Whether that assumption is scientifically appropriate depends on the meaning and scaling of the parameters. @thm-filter-factors identifies the directions that regularization damps and the amount by which each is damped.
:::

# Further Exercises

::: {.exercise .derive}
Starting only from @thm-subspace-projection, rederive the normal equations and prove both directions of @thm-normal-equations without using derivatives.
:::

::: {.exercise .check}
Fit a parabola $y=c_0+c_1t+c_2t^2$ to $(-1,1)$, $(0,0)$, $(1,1)$, and $(2,5)$ using thin QR. Verify orthogonality of the residual against each column to working precision.
:::

::: {.exercise .compute}
Construct two almost parallel columns in $\fR^3$. Compare the condition and numerical orthogonality of solutions obtained from normal equations, modified Gram–Schmidt QR, and Householder QR as the angle between the columns decreases.
:::

::: {#exr-least-squares-exercises .explore}
Rescale one column of a data matrix by $10^6$. The set of fitted vectors does not change if its coefficient is rescaled inversely, but the ridge penalty does. Explain why regularization cannot be interpreted independently of units.
:::

::: reading
Meyer develops the geometry and algebra with unusual clarity [@meyer2000]. Golub and Van Loan give the algorithmic treatment, while Higham explains what finite precision changes [@golubvanloan2013; @higham2002]. Trefethen and Bau provide a concise bridge between the geometry and the computation [@trefethenbau1997].
:::
