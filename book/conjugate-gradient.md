---
title: 'The Conjugate Gradient Method'
---

Suppose $\bA$ is symmetric positive definite and we want to solve $\bA\bx=\bb$. A factorization is one way to find $\bx$. For a large sparse matrix, we would like to use the cheaper operation $\bv\mapsto\bA\bv$ instead. Starting with a guess, how should we choose a correction that brings us closer to the solution?

Conjugate gradients answers this question by associating a scalar function with the system. The solution is the point where this function is smallest. We first establish that correspondence, then learn how to minimize the function along one direction. The final ingredient is to choose successive directions so that a new correction preserves the progress made along earlier ones. The resulting method uses one matrix–vector product per step and stores only a few vectors.

# Quadratic Energy

Consider first the scalar equation $ax=b$, with $a>0$. The function
$$
q(x)=\frac{a}{2}x^2-bx
$$
has derivative $q'(x)=ax-b$. Thus the equation we want to solve appears when we set this derivative to zero. More is true: completing the square gives
$$
q(x)=\frac{a}{2}\left(x-\frac ba\right)^2-\frac{b^2}{2a}.
$$
Because $a>0$, the squared term is nonnegative and vanishes only at $x=b/a$. Solving the equation and minimizing $q$ therefore give the same answer.

::: {.exercise .explore}
What changes when $a<0$? When $a=0$, consider $b=0$ and $b\neq0$ separately. Explain why setting a derivative to zero, by itself, does not establish that a point is a minimum.
:::

For a symmetric matrix, the analogous function is
$$
\phi(\bx)=\frac12\bx^T\bA\bx-\bb^T\bx.
$$
It takes a vector as input and returns one real number. The word *quadratic* refers to the products $x_ix_j$ in the first term. We call $\phi$ an *energy*. In some applications it is a physical potential energy. Here its role is to help us solve the equations. Its value need not be positive.

::: example
For the system
$$
2x_1+x_2=4,\qquad x_1+2x_2=5,
$$
we have
$$
\bA=\begin{pmatrix}2&1\\1&2\end{pmatrix},
    \qquad \bb=\begin{pmatrix}4\\5\end{pmatrix},
$$
and
$$
\phi(x_1,x_2)=x_1^2+x_1x_2+x_2^2-4x_1-5x_2.
$$
The solution is $(1,2)^T$. With $e_1=x_1-1$ and $e_2=x_2-2$, completing the square in two variables gives
$$
\begin{align*}
    \phi(x_1,x_2)+7
    &=e_1^2+e_1e_2+e_2^2\\
    &=\frac12\bigl((e_1+e_2)^2+e_1^2+e_2^2\bigr).
\end{align*}
$$
Every square vanishes at the solution, and their sum is positive everywhere else. Thus the smallest energy is $-7$, attained only at $(1,2)^T$.
:::

::: {.exercise .check}
Expand the two translated expressions to verify the identity above. Next differentiate $\phi(x_1,x_2)$ with respect to each variable, holding the other fixed. Show that setting the two partial derivatives to zero recovers the two original equations. Where does symmetry of $\bA$ enter the coefficient of $x_1x_2$?
:::

The same completion-of-the-square argument works in any dimension. Recall that for an SPD matrix, $\|\be\|_{\bA}^2=\be^T\bA\be$ is positive for every nonzero $\be$.

::: {#thm-cg-variational name="Energy and Solution Error"}
Let $\bA$ be SPD and let $\bx^*$ solve $\bA\bx^*=\bb$. For every $\bx$,
$$
\phi(\bx)-\phi(\bx^*)
    =\frac12(\bx-\bx^*)^T\bA(\bx-\bx^*)
    =\frac12\|\bx-\bx^*\|_{\bA}^2.
$$
Consequently, $\bx^*$ is the unique minimizer of $\phi$.
:::

::: proof
Set $\be = \bx - \bx^*$. Symmetry of $\bA$ gives $\bx^{*T}\bA\be = (\bx^{*T}\bA\be)^T = \be^T\bA\bx^*$, and $\bA\bx^* = \bb$ cancels the linear term:
$$
\begin{align*}
    \phi(\bx^* + \be) - \phi(\bx^*)
    &= \tfrac12\bigl(\bx^{*T}\bA\be + \be^T\bA\bx^* + \be^T\bA\be\bigr) - \bb^T\be \\
    &= \be^T(\bA\bx^* - \bb) + \tfrac12\be^T\bA\be
     = \tfrac12\|\be\|_{\bA}^2.
\end{align*}
$$
Since $\bA$ is SPD, $\|\be\|_{\bA}^2 > 0$ for all $\be \neq \bzero$, so $\bx^*$ is the unique minimizer of $\phi$.
:::

This identity explains the choice of energy. Lowering $\phi$ lowers the squared solution error measured in the $\bA$-norm by exactly the same amount, apart from the factor $1/2$. We do not know $\bx^*$, so we cannot evaluate that error directly. We can evaluate $\phi(\bx)$ and, more usefully, its change under a proposed correction using only $\bA$, $\bb$, and the current guess.

# Line Search and Steepest Descent

Let $\bx$ be the current guess, and choose a nonzero direction $\bp$. Points on the line through $\bx$ in this direction have the form $\bx+\alpha\bp$, where the scalar $\alpha$ is the step length. Choosing the best point on this line is a one-variable problem, even when $\bx$ has millions of entries.

Write $\br=\bb-\bA\bx$ for the current residual. Expanding as in the preceding proof gives
$$
\phi(\bx+\alpha\bp)
    =\phi(\bx)-\alpha\bp^T\br
      +\frac{\alpha^2}{2}\bp^T\bA\bp.
$$
The coefficient $\bp^T\bA\bp$ is positive. This is an upward-opening quadratic in $\alpha$, just like the scalar function with which we began. Differentiating with respect to $\alpha$ gives
$$
\frac{d}{d\alpha}\phi(\bx+\alpha\bp)
    =-\bp^T\br+\alpha\bp^T\bA\bp.
$$
Hence the unique minimizing step is
$$
\alpha=\frac{\bp^T\br}{\bp^T\bA\bp}.
$$
This is called an *exact line search*: exact refers to minimizing along the chosen line, not to solving the whole linear system in one step.

::: {.exercise .derive}
Substitute this step length into the quadratic to show that the energy decrease is
$$
\phi(\bx)-\phi(\bx+\alpha\bp)
    =\frac{(\bp^T\br)^2}{2\bp^T\bA\bp}.
$$
When is there no improvement? Relate your answer to the slope at $\alpha=0$. Explain why replacing $\bp$ by a nonzero scalar multiple changes the step length but leaves the new point unchanged.
:::

How should we choose $\bp$? The term linear in $\alpha$ is $-\alpha\bp^T\br$. Among directions of Euclidean length one, Cauchy–Schwarz shows that the largest initial decrease occurs at $\bp=\br/\|\br\|_2$, provided $\br\neq\bzero$. Thus the residual points in the locally steepest downhill direction. In the language of multivariable calculus, $\nabla\phi(\bx)=\bA\bx-\bb=-\br$ is the gradient, and the residual is its negative.

Since scaling the direction does not change the line, we can simply take $\bp=\br$. Repeating the line minimization in the current residual direction gives *steepest descent*:
$$
\begin{align*}
    \alpha_k&=\frac{\br^{(k)T}\br^{(k)}}
                    {\br^{(k)T}\bA\br^{(k)}},\\
    \bx^{(k+1)}&=\bx^{(k)}+\alpha_k\br^{(k)}.
\end{align*}
$$
If the residual is zero, the system is already solved. Otherwise $\alpha_k>0$ and the energy strictly decreases.

::: {.exercise .derive}
Derive $\br^{(k+1)}=\br^{(k)}-\alpha_k\bA\br^{(k)}$. Use the step-length formula to prove $\br^{(k+1)T}\br^{(k)}=0$. Interpret this as saying that the energy has zero slope along the line just minimized. Does it imply orthogonality to every earlier residual?
:::

Steepest descent makes the best local choice of direction, but a good local slope need not give rapid progress over many steps. If the energy level sets are elongated ellipses, the residual can point across the narrow part of the ellipse instead of along its long direction toward the minimum. Successive line searches can then alternate across this narrow valley. The following calculation shows this behavior without relying on a picture.

::: {.exercise .check}
Let $\bA=\operatorname{diag}(1,9)$, $\bb=\bzero$, and $\bx^{(0)}=(9,1)^T$, so the solution is the origin.

1.  Compute $\br^{(0)}$ and show that $\alpha_0=1/5$. Find $\bx^{(1)}$ and $\br^{(1)}$.

2.  Take a second steepest-descent step. Show that $\alpha_1=1/5$ and $\bx^{(2)}=(16/25)\bx^{(0)}$.

3.  Compare the directions of the two steps. Why did two exact line searches fail to reach the solution of this two-variable system?
:::

# Conjugate Directions

Suppose we have minimized along a direction $\bp$, arriving at $\by$ with residual $\br_{\by}$. The zero-slope condition is $\bp^T\br_{\by}=0$. Now take a step of length $\beta$ along another direction $\bq$. The new residual is $\br_{\by}-\beta\bA\bq$, so
$$
\bp^T(\br_{\by}-\beta\bA\bq)
    =-\beta\bp^T\bA\bq.
$$
If $\bp^T\bA\bq=0$, the slope along $\bp$ remains zero after the new step. We have found the condition that lets us retain an earlier line minimization. It is orthogonality in the energy inner product.

::: {#def-conjugate-directions name="A-Conjugate Vectors"}
Nonzero vectors $\bp^{(0)},\ldots,\bp^{(k-1)}$ are **$\bA$-conjugate** if
$$
\bp^{(i)T}\bA\bp^{(j)}=0\qquad(i\neq j).
$$
Equivalently, they are orthogonal in the inner product $\langle\bu,\bv\rangle_{\bA}=\bu^T\bA\bv$.
:::

::: {.exercise .check}
Return to $\bA=\begin{pmatrix}2&1\\1&2\end{pmatrix}$ and $\bb=(4,5)^T$.

1.  Take $\bp^{(0)}=(1,0)^T$. Find $c$ so that $\bp^{(1)}=(c,1)^T$ is $\bA$-conjugate to $\bp^{(0)}$. Are the two directions Euclidean-orthogonal?

2.  Starting at the origin, minimize first along $\bp^{(0)}$ and then along $\bp^{(1)}$. Verify that you arrive at $(1,2)^T$ and that the second step preserves the zero slope along $\bp^{(0)}$.

3.  Prove that any collection of nonzero $\bA$-conjugate vectors is linearly independent. Take the $\bA$-inner product of a vanishing linear combination with each direction.
:::

::: {#thm-conjugate-direction-decoupling name="Minimization along Conjugate Directions"}
Let $\bp^{(0)},\ldots,\bp^{(n-1)}$ be an $\bA$-conjugate basis. Starting from $\bx^{(0)}$, minimize successively along these directions. With $\br^{(k)}=\bb-\bA\bx^{(k)}$, the steps are
$$
\begin{align*}
    \alpha_k&=\frac{\bp^{(k)T}\br^{(k)}}{\bp^{(k)T}\bA\bp^{(k)}}
             =\frac{\bp^{(k)T}\br^{(0)}}{\bp^{(k)T}\bA\bp^{(k)}},\\
    \bx^{(k+1)}&=\bx^{(k)}+\alpha_k\bp^{(k)}.
\end{align*}
$$
After $k$ steps, the iterate minimizes $\phi$, and hence the $\bA$-norm of the solution error, among all points
$$
\bx^{(0)}+c_0\bp^{(0)}+\cdots+c_{k-1}\bp^{(k-1)}.
$$
After $n$ steps it is the exact solution.
:::

::: proof
Let $\bd = \sum_{i=0}^{k-1} c_i \bp^{(i)}$, $d_i = \bp^{(i)T}\bA\bp^{(i)} > 0$, and $g_i = \bp^{(i)T}\br^{(0)}$. By $\bA$-conjugacy, cross terms in $\bd^T\bA\bd$ vanish, decoupling the energy into independent quadratics:
$$
\begin{align*}
    \phi(\bx^{(0)} + \bd) - \phi(\bx^{(0)})
    &= -\bd^T\br^{(0)} + \tfrac12\bd^T\bA\bd
     = \sum_{i=0}^{k-1} \left(\tfrac12 d_i (c_i - g_i/d_i)^2 - \frac{g_i^2}{2d_i}\right).
\end{align*}
$$
The unique minimizer is $c_i = g_i/d_i$ for each $i$, independently of the other coordinates. Since $\br^{(k)} = \br^{(0)} - \sum_{i=0}^{k-1} \alpha_i \bA\bp^{(i)}$, multiplying by $\bp^{(k)T}$ eliminates the sum by conjugacy, giving $\bp^{(k)T}\br^{(k)} = \bp^{(k)T}\br^{(0)} = g_k$, so $\alpha_k = g_k/d_k$. After $k$ steps each coefficient takes its unique optimal value, minimizing $\phi$ (and $\|\bx - \bx^*\|_{\bA}$); after $n$ steps the basis spans $\fR^n$ and hits $\bx^*$.
:::

# The Conjugate Gradient Algorithm

The theorem assumes that a conjugate basis is already available. Constructing and storing an entire basis before solving would be too expensive. CG instead builds one new direction per step from the current residual and the preceding direction. The proof below explains why this short recurrence makes the new direction conjugate to *all* earlier ones.

The first $k$ directions span $\mathcal K_k(\bA,\br^{(0)})$. Thus the points available after $k$ steps form $\bx^{(0)}+\mathcal K_k$, the initial guess plus a Krylov subspace. The preceding theorem explains what CG optimizes within that set: it minimizes the energy, or equivalently the error in the $\bA$-norm.

::: {#def-cg-algorithm name="The Conjugate Gradient Algorithm"}
Let $\bA \in \fR^{n \times n}$ be symmetric positive definite and let $\bb \in \fR^n$. Given an initial estimate $\bx^{(0)}$, compute $\br^{(0)} = \bb - \bA\bx^{(0)}$ and set $\bp^{(0)} = \br^{(0)}$. If the initial residual is zero, return immediately. Otherwise, for $k = 0, 1, 2, \dots$:

1.  Compute the matrix–vector product $\bw^{(k)} = \bA \bp^{(k)}$.

2.  Compute the step length:
    $$
    \alpha_k = \frac{\br^{(k)T}\br^{(k)}}{\bp^{(k)T}\bw^{(k)}}.
    $$

3.  Update the solution iterate:
    $$
    \bx^{(k+1)} = \bx^{(k)} + \alpha_k \bp^{(k)}.
    $$

4.  Update the residual vector:
    $$
    \br^{(k+1)} = \br^{(k)} - \alpha_k \bw^{(k)}.
    $$

5.  Check termination: if $\|\br^{(k+1)}\|_2\leq\max(\texttt{atol},\texttt{tol}\|\bb\|_2)$, terminate. Here $\texttt{tol}$ is a relative tolerance and $\texttt{atol}$ is an absolute tolerance, used also when $\bb=\bzero$.

6.  Compute the orthogonalization coefficient:
    $$
    \beta_k = \frac{\br^{(k+1)T}\br^{(k+1)}}{\br^{(k)T}\br^{(k)}}.
    $$

7.  Compute the next search direction:
    $$
    \bp^{(k+1)} = \br^{(k+1)} + \beta_k \bp^{(k)}.
    $$
:::

::: {#thm-cg-orthogonality name="Orthogonality Properties of CG"}
In exact arithmetic, for every $k$ before termination (so that $\br^{(0)}, \dots, \br^{(k)} \neq \bzero$), the sequences generated by the Conjugate Gradient algorithm (@def-cg-algorithm) satisfy the orthogonality relations
$$
\br^{(i)T}\br^{(j)} = 0 \qquad \text{and} \qquad \bp^{(i)T}\bA\bp^{(j)} = 0 \qquad \text{for all } 0 \leq i, j \leq k,\; i \neq j.
$$
Moreover, the residual vectors and search directions span the Krylov subspace:
$$
\operatorname{span}\{\br^{(0)}, \br^{(1)}, \dots, \br^{(k)}\} = \operatorname{span}\{\bp^{(0)}, \bp^{(1)}, \dots, \bp^{(k)}\} = \mathcal{K}_{k+1}(\bA, \br^{(0)}).
$$
Consequently, the method is guaranteed to reach the exact solution in at most $n$ iterations in exact arithmetic.
:::

::: proofmap
Induct on $k$: $\br^{(k)} \perp \mathcal{K}_k$ collapses $\bA$-conjugation to a two-term recurrence ($\beta_{k-1}$), while dimension counting and line search $\alpha_k$ preserve orthogonality.
:::

::: proof
Write $\mathcal{K}_k=\mathcal{K}_k(\bA,\br^{(0)})$ ($\mathcal{K}_0=\{\bzero\}$). We induct on $k$ (with $\br^{(0)},\dots,\br^{(k)}\neq\bzero$): assume for $0\leq i<k$ that $\alpha_i>0$, $\bp^{(0)},\dots,\bp^{(k-1)}$ are nonzero, $\bA$-conjugate, and span $\mathcal{K}_k$, while $\br^{(i)}\in\mathcal{K}_{i+1}$ ($0\leq i\leq k$) and $\br^{(k)}\perp\mathcal{K}_k$. The base $k=0$ holds trivially with $\bp^{(0)}=\br^{(0)}\neq\bzero$.

*Conjugacy ($k\geq 1$).* Since $\alpha_i>0$, $\bA\bp^{(i)}=(\br^{(i)}-\br^{(i+1)})/\alpha_i$ for $i\leq k-1$. For $i<k-1$, $\br^{(i)},\br^{(i+1)}\in\mathcal{K}_k$ and $\br^{(k)}\perp\mathcal{K}_k$ give $\br^{(k)T}\bA\bp^{(i)}=0$, so
$$
\bp^{(k)T}\bA\bp^{(i)} = \br^{(k)T}\bA\bp^{(i)} + \beta_{k-1}\bp^{(k-1)T}\bA\bp^{(i)} = 0.
$$
For $i=k-1$, $\br^{(k)T}\br^{(k-1)}=0$ gives $\br^{(k)T}\bA\bp^{(k-1)}=-\|\br^{(k)}\|_2^2/\alpha_{k-1}$; using $\alpha_{k-1}\bp^{(k-1)T}\bA\bp^{(k-1)}=\|\br^{(k-1)}\|_2^2$ and $\beta_{k-1}=\|\br^{(k)}\|_2^2/\|\br^{(k-1)}\|_2^2$,
$$
\bp^{(k)T}\bA\bp^{(k-1)}
    = -\frac{\|\br^{(k)}\|_2^2}{\alpha_{k-1}} + \frac{\|\br^{(k)}\|_2^2}{\|\br^{(k-1)}\|_2^2}\cdot\frac{\|\br^{(k-1)}\|_2^2}{\alpha_{k-1}}
    = 0.
$$

*Span and step length ($k\geq 0$).* Since $\br^{(k)}\neq\bzero$ and $\br^{(k)}\perp\mathcal{K}_k$, $\br^{(k)}\notin\mathcal{K}_k$; with $\bp^{(k-1)}\in\mathcal{K}_k$ ($k\geq 1$), $\bp^{(k)}=\br^{(k)}+\beta_{k-1}\bp^{(k-1)}\notin\mathcal{K}_k$, so $\bp^{(k)}\neq\bzero$. Because $\br^{(k)}\in\mathcal{K}_{k+1}$ and $\dim\mathcal{K}_{k+1}\leq\dim\mathcal{K}_k+1$, $\operatorname{span}\{\bp^{(0)},\dots,\bp^{(k)}\}=\mathcal{K}_{k+1}$. Using $\bp^{(k-1)T}\br^{(k)}=0$ ($k\geq 1$), $\bp^{(k)T}\br^{(k)}=\|\br^{(k)}\|_2^2>0$, and SPD $\bA$ gives $\bp^{(k)T}\bA\bp^{(k)}>0$, so $\alpha_k>0$ matches @thm-conjugate-direction-decoupling.

*Residual orthogonality.* From $\br^{(k+1)}=\br^{(k)}-\alpha_k\bA\bp^{(k)}$, $\bp^{(i)T}\br^{(k+1)}=0$ for $i<k$ (by $\br^{(k)}\perp\mathcal{K}_k$ and conjugacy) and $i=k$ (by $\alpha_k$). Thus $\br^{(k+1)}\perp\mathcal{K}_{k+1}$ and $\br^{(k+1)}\in\mathcal{K}_{k+2}$.

Hence $\br^{(j)}\in\mathcal{K}_{j+1}$ and $\br^{(i)}\perp\mathcal{K}_i$ ($i>j$) make all nonzero residuals mutually orthogonal, while $\bp^{(j)}=\br^{(j)}+\beta_{j-1}\bp^{(j-1)}$ gives $\operatorname{span}\{\br^{(0)},\dots,\br^{(k)}\}=\operatorname{span}\{\bp^{(0)},\dots,\bp^{(k)}\}=\mathcal{K}_{k+1}$. At most $n$ nonzero orthogonal vectors exist in $\fR^n$, so CG terminates in at most $n$ steps (see @saad2003).
:::

::: {.remark name="Connection with Lanczos"}
By @thm-cg-orthogonality, the residuals $\br^{(0)},\dots,\br^{(k-1)}$ are mutually orthogonal and the first $j$ of them span $\mathcal{K}_j(\bA,\br^{(0)})$. The Lanczos iteration of @def-lanczos-iteration, started from $\bv_1=\br^{(0)}/\|\br^{(0)}\|_2$, produces an orthonormal basis with the same nested spans. Such a basis is unique up to signs, which work out to
$$
\bv_{j+1}=(-1)^j\frac{\br^{(j)}}{\|\br^{(j)}\|_2},\qquad j=0,\dots,k-1.
$$
The CG coefficients directly give the entries of the symmetric tridiagonal Lanczos matrix $\bT_k$ of @cor-lanczos-relation: $(\bT_k)_{11}=1/\alpha_0$, and for $j=1,\dots,k-1$,
$$
(\bT_k)_{j+1,j+1}=\frac{1}{\alpha_j}+\frac{\beta_{j-1}}{\alpha_{j-1}},\qquad
    (\bT_k)_{j+1,j}=(\bT_k)_{j,j+1}=\frac{\sqrt{\beta_{j-1}}}{\alpha_{j-1}}.
$$
Writing $\bx^{(k)}=\bx^{(0)}+\bV_k\by_k$, the orthogonality $\bV_k^T\br^{(k)}=\bzero$ together with $\bV_k^T\br^{(0)}=\|\br^{(0)}\|_2\be_1$ and $\bV_k^T\bA\bV_k=\bT_k$ yields the projected system $\bT_k\by_k=\|\br^{(0)}\|_2\be_1$. Moreover, by @thm-rayleigh-ritz-optimality, the extreme eigenvalues of $\bT_k$ approximate $\lambda_{\min}(\bA)$ and $\lambda_{\max}(\bA)$, providing a running estimate of $\kappa_2(\bA)$ at no extra matrix–vector cost.
:::

::: example
For $\bA=\begin{pmatrix}2&1\\1&2\end{pmatrix}$, $\bb=(4,5)^T$, and $\bx^{(0)}=\bzero$, the initial direction is $\bp^{(0)}=\br^{(0)}=(4,5)^T$. Thus
$$
\begin{align*}
 \bA\bp^{(0)}&=(13,14)^T,&
 \alpha_0&=\frac{41}{122},\\
 \bx^{(1)}&=\frac1{122}(164,205)^T,&
 \br^{(1)}&=\frac1{122}(-45,36)^T.
\end{align*}
$$
The new residual is perpendicular to the old residual because $-45\cdot4+36\cdot5=0$. Continuing along $\br^{(1)}$ alone would be steepest descent. CG instead adds a multiple of the old search direction to preserve the preceding minimization.
:::

::: {.exercise .check}
Continue this calculation with exact fractions. Show that $\beta_0=81/14884$ and $\bp^{(1)}=(-5166,4797)^T/14884$. Verify conjugacy with $\bp^{(0)}$, then compute $\alpha_1$ and recover $\bx^{(2)}=(1,2)^T$. Compare the second CG direction with the second steepest-descent direction. Which earlier line-minimization condition does each preserve?
:::

# Convergence Rate and Preconditioning

Although CG terminates in $n$ steps in exact arithmetic, its primary utility in scientific computing is as a rapid iterative solver for which $k \ll n$.

::: {#thm-cg-convergence-bound name="Chebyshev Error Bound for Conjugate Gradient"}
Let $\bA \in \fR^{n \times n}$ be symmetric positive definite with 2-norm condition number $\kappa = \lambda_{\max}/\lambda_{\min}$. For every $k \geq 1$, the CG error satisfies
$$
\frac{\|\bx^{(k)} - \bx^*\|_\bA}{\|\bx^{(0)} - \bx^*\|_\bA} \leq 2 \left( \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1} \right)^k
$$
whenever $\bx^{(0)} \neq \bx^*$ (and the bound holds trivially if CG terminates early with $\bx^{(k)} = \bx^*$).
:::

::: proofmap
Combine CG optimality (@thm-conjugate-direction-decoupling, @thm-cg-orthogonality), Krylov polynomials (@thm-krylov-polynomial), diagonalization, and shifted Chebyshev polynomials (@thm-cheb-minimax).
:::

::: proof
Assume $\be^{(0)}=\bx^{(0)}-\bx^*\neq\bzero$ (early termination $\be^{(k)}=\bzero$ is trivial). By @thm-cg-orthogonality, @thm-conjugate-direction-decoupling, and @thm-krylov-polynomial, $\bx^{(k)}$ minimizes $\|\bx-\bx^*\|_{\bA}$ over $\bx=\bx^{(0)}+s(\bA)\br^{(0)}$ ($s\in\mathcal{P}_{k-1}$). With $\br^{(0)}=-\bA\be^{(0)}$, $\bx-\bx^*=p(\bA)\be^{(0)}$ where $p\in\mathcal{P}_k$ ranges over all polynomials with $p(0)=1$.

In an orthonormal eigenbasis $\be^{(0)}=\sum_{i=1}^n c_i\bq_i$ of $\bA$,
$$
\|p(\bA)\be^{(0)}\|_{\bA}^2
    = \sum_{i=1}^n \lambda_i p(\lambda_i)^2 c_i^2
    \leq \Bigl(\max_{\lambda\in\sigma(\bA)} |p(\lambda)|^2\Bigr)\|\be^{(0)}\|_{\bA}^2,
$$
so CG optimality gives
$$
\frac{\|\be^{(k)}\|_{\bA}}{\|\be^{(0)}\|_{\bA}}
    \leq \min_{p\in\mathcal{P}_k,\, p(0)=1} \max_{\lambda\in\sigma(\bA)} |p(\lambda)|.
$$

Set $a=\lambda_{\min}$, $b=\lambda_{\max}$ (if $a=b$, $\bA=a\bI$ gives $\be^{(1)}=\bzero$). For $a<b$, guided by @thm-cheb-minimax, test
$$
p(t) = \frac{T_k\bigl((b+a-2t)/(b-a)\bigr)}{T_k(c)}, \qquad c = \frac{b+a}{b-a} > 1.
$$
Then $p(0)=1$ and $|T_k|\leq 1$ on $[-1,1]$ give $|p(\lambda)|\leq 1/T_k(c)$ for $\lambda\in[a,b]$. With $\zeta=c+\sqrt{c^2-1}>1$, @lem-cheb-recurrence (checked at $k=0,1$) gives $T_k(c)=\tfrac12(\zeta^k+\zeta^{-k})\geq\tfrac12\zeta^k$, where
$$
\zeta
    = \frac{b+a+2\sqrt{ab}}{b-a}
    = \frac{\sqrt{b}+\sqrt{a}}{\sqrt{b}-\sqrt{a}}
    = \frac{\sqrt{\kappa}+1}{\sqrt{\kappa}-1},
$$
whence $1/T_k(c)\leq 2\zeta^{-k}=2\bigl((\sqrt{\kappa}-1)/(\sqrt{\kappa}+1)\bigr)^k$ [@saad2003; @greenbaum1997].
:::

::: {.exercise .derive}
Derive the expression for $T_k(c)$ by checking its first two values and three-term recurrence (@lem-cheb-recurrence). Then simplify $c+\sqrt{c^2-1}$ in terms of $b/a$. Explain why a polynomial that is small only at the eigenvalues can give a better CG estimate than one bounded on the whole interval.
:::

::: {#cor-cg-distinct-eigenvalues name="Termination with Distinct Eigenvalues"}
If $\bA$ has only $m$ distinct eigenvalues, CG reaches the exact solution in at most $m$ iterations in exact arithmetic.
:::

::: proof
Let $\lambda_1,\dots,\lambda_m > 0$ be the distinct eigenvalues of $\bA = \bQ\boldsymbol\Lambda\bQ^T$ (positive since $\bA$ is SPD), and define
$$
p_m(t) = \prod_{j=1}^m (1 - t/\lambda_j) \in \mathcal{P}_m.
$$
Then $p_m(0) = 1$ and $p_m(\bA) = \bQ p_m(\boldsymbol\Lambda)\bQ^T = \bzero$. Unless CG terminates earlier, the polynomial bound in the proof of @thm-cg-convergence-bound yields $\|\be^{(m)}\|_{\bA} \leq \|p_m(\bA)\be^{(0)}\|_{\bA} = 0$, so $\bx^{(m)} = \bx^*$.
:::

::: {.exercise .check}
For a diagonal SPD matrix with three distinct eigenvalues, construct the polynomial in @cor-cg-distinct-eigenvalues and verify that it annihilates the matrix.
:::

::: {.remark name="The square root condition number advantage"}
The CG bound depends on $\sqrt{\kappa}$. For comparison, the worst-case energy contraction factor for steepest descent with exact line searches is $(\kappa-1)/(\kappa+1)$ [@saad2003; @greenbaum1997]. General stationary iterations depend on their iteration matrices, not solely on $\kappa(\bA)$. For an ill-conditioned system with $\kappa = 10^4$, the reduction factor per iteration for steepest descent is approximately $(\kappa-1)/(\kappa+1) \approx 0.9998$, whereas for CG it is $(\sqrt{\kappa}-1)/(\sqrt{\kappa}+1) = 99/101 \approx 0.9802$, giving roughly one hundred times as large an asymptotic logarithmic reduction per step in these bounds. Actual rates also depend on the spectrum and initial error.
:::

::: {.remark name="Superlinear convergence"}
The Chebyshev bound is a worst-case guarantee for an arbitrary spectrum. When the eigenvalues of $\bA$ are grouped into tight clusters with only a few isolated outliers, CG eliminates the outlying eigenmodes in the first few iterations and then converges at a rate governed by the clustered eigenvalues. This behavior is termed superlinear convergence.
:::

The convergence bound suggests changing coordinates so that different directions have more comparable scales. An SPD matrix $\bM$ supplies such a change through its factorization $\bM=\bC\bC^T$. We analyze CG in the transformed coordinates, but implement it using solves with $\bM$. The construction below explains why those solves preserve the required symmetry.

::: {#def-pcg name="Preconditioned Conjugate Gradient (PCG)"}
Let $\bM$ be a symmetric positive definite preconditioner. Given $\bx^{(0)}$, set $\br^{(0)}=\bb-\bA\bx^{(0)}$, solve $\bM\bz^{(0)}=\br^{(0)}$, and set $\bp^{(0)}=\bz^{(0)}$. For $k=0,1,2,\dots$, update $\bx^{(k+1)}=\bx^{(k)}+\alpha_k\bp^{(k)}$, $\br^{(k+1)}=\br^{(k)}-\alpha_k\bA\bp^{(k)}$, solve $\bM\bz^{(k+1)}=\br^{(k+1)}$, and set $\bp^{(k+1)}=\bz^{(k+1)}+\beta_k\bp^{(k)}$, where
$$
\alpha_k = \frac{\br^{(k)T}\bz^{(k)}}{\bp^{(k)T}\bA\bp^{(k)}}, \qquad \beta_k = \frac{\br^{(k+1)T}\bz^{(k+1)}}{\br^{(k)T}\bz^{(k)}}.
$$
A useful preconditioner improves the eigenvalue distribution of $\bM^{-1}\bA$ while remaining inexpensive to solve with. The cost of constructing and applying $\bM$ must be included in the overall comparison.
:::

::: {#prp-pcg-equivalence name="Equivalence of PCG to Transformed CG"}
Let $\bM=\bC\bC^T$ be any Cholesky (or symmetric square-root) factorization of the SPD preconditioner $\bM$. Running ordinary CG (@def-cg-algorithm) on the SPD system $\tilde{\bA}\by=\tilde{\bb}$ with $\tilde{\bA}=\bC^{-1}\bA\bC^{-T}$, $\tilde{\bb}=\bC^{-1}\bb$, and $\by^{(0)}=\bC^T\bx^{(0)}$ produces iterates satisfying $\bx^{(k)}=\bC^{-T}\by^{(k)}$, where $\bx^{(k)}$ is the PCG iterate of @def-pcg. In particular, the convergence bound of @thm-cg-convergence-bound holds for PCG with $\kappa=\kappa_2(\bC^{-1}\bA\bC^{-T})$.
:::

::: proof
First, $\tilde{\bA} = \bC^{-1}\bA\bC^{-T}$ is SPD. Denote the ordinary CG iterates on $\tilde{\bA}\by = \tilde{\bb}$ by $\by^{(k)}, \tilde{\br}^{(k)}, \tilde{\bp}^{(k)}$, and set
$$
\bx^{(k)} = \bC^{-T}\by^{(k)}, \qquad
    \br^{(k)} = \bC\tilde{\br}^{(k)}, \qquad
    \bp^{(k)} = \bC^{-T}\tilde{\bp}^{(k)}, \qquad
    \bz^{(k)} = \bM^{-1}\br^{(k)} = \bC^{-T}\tilde{\br}^{(k)}.
$$
At $k = 0$, $\tilde{\br}^{(0)} = \bC^{-1}(\bb - \bA\bx^{(0)}) = \bC^{-1}\br^{(0)}$ and $\bp^{(0)} = \bC^{-T}\tilde{\br}^{(0)} = \bz^{(0)}$. For all $k \geq 0$,
$$
\begin{align*}
    \tilde{\br}^{(k)T}\tilde{\br}^{(k)} &= \br^{(k)T}\bM^{-1}\br^{(k)} = \br^{(k)T}\bz^{(k)}, \\
    \tilde{\bp}^{(k)T}\tilde{\bA}\tilde{\bp}^{(k)} &= \bp^{(k)T}\bA\bp^{(k)},
\end{align*}
$$
so $\alpha_k$ and $\beta_k$ match @def-pcg. Left-multiplying the $\by^{(k+1)}$, $\tilde{\br}^{(k+1)}$, and $\tilde{\bp}^{(k+1)}$ updates by $\bC^{-T}$, $\bC$, and $\bC^{-T}$ respectively yields all three PCG recurrences without forming $\bC$.
:::

::: {.remark name="Incomplete Cholesky preconditioning"}
A widely used sparse SPD preconditioner is zero-fill incomplete Cholesky, denoted $\mathrm{IC}(0)$: one executes the Cholesky factorization of $\bA$ while discarding any fill-in entry $(i,j)$ that is zero in the original sparsity pattern of $\bA$, yielding a sparse lower triangular factor $\tilde{\bL}$ and preconditioner $\bM=\tilde{\bL}\tilde{\bL}^T$ [@saad2003]. Because $\tilde{\bL}$ has at most as many nonzeros as the lower triangle of $\bA$, applying $\bM^{-1}$ via two triangular solves costs $O(\operatorname{nnz}(\bA))$ operations per PCG step.
:::

# Julia: One Solver, Different Operators

The CG recurrence needs the action $\bx\mapsto\bA\bx$, not the entries of $\bA$. This function applies the one-dimensional Poisson matrix without storing it.

```julia
# code/cg.jl
# The matrix tridiag(-1, 2, -1), applied to x without storing it.
function poisson(x)
    n = length(x)
    return [2x[i] - (i > 1 ? x[i-1] : 0) - (i < n ? x[i+1] : 0) for i in 1:n]
end
```

The solver takes such a function as its first argument. It stops when $\|\bb-\bA\bx\|_2\leq\max(\mathrm{atol},\mathrm{rtol}\,\|\bb\|_2)$ and reports why it stopped. For clarity it recomputes the true residual $\bb-\bA\bx$ at every step, which costs one extra operator application. A faster version would recompute it less often and rely on the recursive residual $\br$ in between.

```julia
# code/cg.jl
# apply(x) returns A*x for a symmetric positive definite A.
function cg(apply, b; x = zero(b), rtol = 1e-10, atol = 1e-14, maxiter = length(b))
    length(x) == length(b) || throw(DimensionMismatch("x and b differ in size"))
    target = max(atol, rtol * norm(b))
    r = b - apply(x)
    p = r
    history = [norm(r)]
    for k in 1:maxiter
        history[end] <= target && break
        Ap = apply(p)
        curvature = dot(p, Ap)
        curvature > 0 || return (; x, history, status = :breakdown)
        alpha = dot(r, r) / curvature
        x = x + alpha * p
        r_new = r - alpha * Ap
        p = r_new + dot(r_new, r_new) / dot(r, r) * p
        r = r_new
        push!(history, norm(b - apply(x)))       # the true residual
    end
    status = history[end] <= target ? :converged : :iteration_limit
    return (; x, history, status)
end
```

Calling `cg(poisson, ones(80))` solves the problem with $b_i=1$, whose exact solution is $x_i=i(n+1-i)/2$. For a stored matrix, call `cg(x -> A * x, b)`. The solver itself does not change.

![Recomputed residuals for the matrix-free Poisson example. The residual after step 40 is exactly zero, so the logarithmic plot cannot show it. Euclidean residuals need not decrease monotonically in CG.](figures/cg.png)

# Further Exercises

::: {#exr-cg-exercises .compute}
Implement the Preconditioned Conjugate Gradient algorithm (@def-pcg) in Julia using the $\mathrm{IC}(0)$ preconditioner described in the preceding remark (or an incomplete Cholesky routine), and test it against unpreconditioned CG on the 2D five-point discrete Laplacian $\bT_{\mathrm{2D}}$ of @def-poisson-2d on a $100 \times 100$ interior grid ($N = 10^4$ unknowns).
:::
