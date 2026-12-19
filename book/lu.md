---
title: 'LU Factorization'
---

The algebraic construction of triangular factors also exposes the central numerical difficulty: a small pivot can produce large multipliers and amplify rounding error, so practical elimination interchanges rows. We study the factorization first, then examine what pivoting controls and what rounding errors remain.

# Gaussian Elimination

A triangular system can be solved one unknown at a time. In an upper triangular system $\bU\bx = \by$, the final equation contains only $x_n$. Once $x_n$ is known, the preceding equation contains only $x_{n-1}$, and backward substitution continues until all components are resolved. Gaussian elimination systematically transforms a general system into this upper triangular form by subtracting multiples of each row from the rows beneath it, and recording those multipliers separates the expensive matrix factorization from the cheaper solve for each right-hand side.

::: example
Consider the coefficient matrix
$$
\bA=\begin{pmatrix}2&1&1\\4&3&3\\2&2&3\end{pmatrix}.
$$
Subtracting twice the first row from the second and once the first row from the third produces
$$
\begin{pmatrix}2&1&1\\0&1&1\\0&1&2\end{pmatrix}.
$$
The first column now has the zeros needed for an upper triangular matrix. One more row subtraction completes elimination. To solve a system, we apply each subtraction to the right-hand side as well. To reuse the calculation, we store the multipliers instead.
:::

::: {.exercise .check}
Complete this elimination. Collect the multipliers in the positions below the diagonal of a matrix $\bL$ with diagonal entries one, and call the final upper triangular matrix $\bU$. Multiply the two factors to verify $\bA=\bL\bU$. Why must $\bL$ record the multipliers with their original signs rather than the minus signs used in the row subtractions?
:::

::: {#def-lu name="LU Factorization"}
Let $\bA \in \fR^{n \times n}$. An LU factorization of $\bA$ is a decomposition
$$
\bA = \bL\bU,
$$
where $\bL \in \fR^{n \times n}$ is unit lower triangular ($\ell_{ii} = 1$ and $\ell_{ij} = 0$ for $j > i$) and $\bU \in \fR^{n \times n}$ is upper triangular ($u_{ij} = 0$ for $i > j$).
:::

::: {#lem-unit-lower-triangular-group name="Unit Lower Triangular Matrices"}
Let $\bL, \bL_1, \bL_2 \in \fR^{n \times n}$ be unit lower triangular matrices. Then:

1.  The product $\bL_1\bL_2$ is unit lower triangular.

2.  $\bL$ is nonsingular, and its inverse $\bL^{-1}$ is unit lower triangular.

3.  $\det(\bL) = 1$.
:::

::: proof
1.  For $i < j$, every term in $(\bL_1\bL_2)_{ij} = \sum_{k=1}^n (\bL_1)_{ik}(\bL_2)_{kj}$ vanishes since either $k > i$ or $k \leq i < j$. For $i = j$, only $k = i$ survives, giving $(\bL_1\bL_2)_{ii} = 1$.

2.  By @def-determinant-recap, $\det(\bL) = \prod_{i=1}^n 1 = 1 \neq 0$, proving (3) and nonsingularity.

3.  Column $j$ of $\bL^{-1}$ solves $\bL\bx_j = \be_j$. Inducting on $i$ from $1$ to $j$, $x_{ij} = -\sum_{k=1}^{i-1}\ell_{ik}x_{kj} = 0$ for $i < j$, and $x_{jj} = 1 - \sum_{k=1}^{j-1}\ell_{jk}x_{kj} = 1$.
:::

::: {.exercise .check}
Let
$$
\bL_1 = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ -1 & 3 & 1 \end{pmatrix},
    \qquad
    \bL_2 = \begin{pmatrix} 1 & 0 & 0 \\ -2 & 1 & 0 \\ 4 & -1 & 1 \end{pmatrix}.
$$
Compute $\bL_1\bL_2$ and $\bL_1^{-1}$ directly, verifying each property in @lem-unit-lower-triangular-group.
:::

::: {#thm-elimination-matrices name="Elimination Matrices and the Structure of L"}
Let $\bA^{(0)} = \bA$. At step $k$ of Gaussian elimination, assuming the pivot entry $a_{kk}^{(k-1)} \neq 0$, the subdiagonal entries in column $k$ are annihilated by applying the elementary elimination matrix
$$
\bM_k = \bI - \boldsymbol{\ell}_k \be_k^T,
$$
where $\boldsymbol{\ell}_k = (0, \dots, 0, \ell_{k+1,k}, \dots, \ell_{n,k})^T$ contains the multipliers $\ell_{ik} = a_{ik}^{(k-1)} / a_{kk}^{(k-1)}$.
After $n-1$ elimination steps, the upper triangular factor is $\bU = \bM_{n-1} \dots \bM_1 \bA$. The lower triangular factor is the inverse of the accumulated elimination operations:
$$
\bL = \bM_1^{-1} \bM_2^{-1} \dots \bM_{n-1}^{-1} = \bI + \sum_{k=1}^{n-1} \boldsymbol{\ell}_k \be_k^T.
$$
Consequently, the entries of $\bL$ strictly below the main diagonal are precisely the multipliers computed during Gaussian elimination.
:::

::: proof
Left multiplication by $\bM_k = \bI - \boldsymbol{\ell}_k \be_k^T$ fixes rows $1,\dots,k$ and subtracts $\ell_{ik}$ times row $k$ from each row $i>k$. Inducting on $k$: if $\bA^{(k-1)}$ vanishes below the diagonal in columns $1,\dots,k-1$, then row $k$ vanishes there too, so $\bA^{(k)} = \bM_k\bA^{(k-1)}$ preserves those zeros and annihilates column $k$ below the diagonal ($a_{ik}^{(k-1)} - \ell_{ik}a_{kk}^{(k-1)} = 0$). Hence $\bU = \bA^{(n-1)} = \bM_{n-1}\cdots\bM_1\bA$ is upper triangular.

Since the first $k$ entries of $\boldsymbol{\ell}_k$ vanish, $\be_k^T\boldsymbol{\ell}_k = 0$ and (in either order)
$$
(\bI - \boldsymbol{\ell}_k \be_k^T)(\bI + \boldsymbol{\ell}_k \be_k^T) = \bI - \boldsymbol{\ell}_k (\be_k^T \boldsymbol{\ell}_k) \be_k^T = \bI,
$$
so $\bM_k^{-1} = \bI + \boldsymbol{\ell}_k \be_k^T$. Likewise, for $j < k$, $\be_j^T \boldsymbol{\ell}_k = 0$, so multiplying $\bI + \sum_{j=1}^{k-1} \boldsymbol{\ell}_j \be_j^T$ on the right by $\bI + \boldsymbol{\ell}_k \be_k^T$ kills every cross term $\boldsymbol{\ell}_j(\be_j^T\boldsymbol{\ell}_k)\be_k^T$. By induction on $k$,
$$
\bL = \bM_1^{-1}\cdots\bM_{n-1}^{-1} = \bI + \sum_{k=1}^{n-1} \boldsymbol{\ell}_k \be_k^T,
$$
and left-multiplying $\bU = \bM_{n-1}\cdots\bM_1\bA$ by $\bL$ gives $\bA = \bL\bU$.
:::

::: {#thm-lu-existence name="Existence and Uniqueness of the LU Factorization"}
A matrix $\bA \in \fR^{n \times n}$ has a unique LU factorization with unit lower triangular $\bL$ and nonsingular upper triangular $\bU$ if and only if every leading $k \times k$ principal submatrix $\bA_k$ (formed by the first $k$ rows and first $k$ columns of $\bA$) is nonsingular for each $k = 1, \dots, n$.
:::

::: proofmap
Induct on $n$ via block partitioning of $\bA=\bL\bU$ and $\det(\bA)=\det(\bA_{n-1})u_{nn}$ for sufficiency and uniqueness; partition after row/column $k$ for necessity.
:::

::: proof
*Sufficiency and uniqueness.* Induct on $n$ (for $n=1$, $a_{11}\neq 0$ uniquely gives $\bL=(1)$, $\bU=(a_{11})$). For $n>1$, partition
$$
\bA = \begin{pmatrix} \bA_{n-1} & \bc \\ \bd^T & a_{nn} \end{pmatrix}, \qquad
    \bL = \begin{pmatrix} \bL_{n-1} & \bzero \\ \boldsymbol{\ell}^T & 1 \end{pmatrix}, \qquad
    \bU = \begin{pmatrix} \bU_{n-1} & \bu \\ \bzero^T & u_{nn} \end{pmatrix},
$$
where $\bA_{n-1}$ inherits nonsingularity of all its leading principal submatrices and $\det(\bU)=\det(\bU_{n-1})u_{nn}\neq 0$ requires $\bU_{n-1}$ nonsingular. Equating blocks in $\bA=\bL\bU$ yields
$$
\bA_{n-1} = \bL_{n-1}\bU_{n-1}, \qquad
    \bL_{n-1}\bu = \bc, \qquad
    \boldsymbol{\ell}^T \bU_{n-1} = \bd^T, \qquad
    \boldsymbol{\ell}^T\bu + u_{nn} = a_{nn}.
$$
By the induction hypothesis, $(\bL_{n-1},\bU_{n-1})$ is uniquely determined with $\bL_{n-1}$ invertible (@lem-unit-lower-triangular-group) and $\bU_{n-1}$ nonsingular; the remaining equations then uniquely determine $\bu=\bL_{n-1}^{-1}\bc$, $\boldsymbol{\ell}^T=\bd^T\bU_{n-1}^{-1}$, and $u_{nn}=a_{nn}-\boldsymbol{\ell}^T\bu$. By @def-determinant-recap,
$$
\det(\bA) = \det(\bL)\det(\bU) = \det(\bL_{n-1})\det(\bU_{n-1})u_{nn} = \det(\bA_{n-1})u_{nn},
$$
so $\det(\bA)\neq 0$ and $\det(\bA_{n-1})\neq 0$ give $u_{nn}\neq 0$, making $\bU$ nonsingular.

*Necessity.* Given $\bA=\bL\bU$, partitioning after index $k$ yields $\bA_k=\bL_k\bU_k$ because the upper-right block of $\bL$ and lower-left block of $\bU$ vanish. By @def-determinant-recap, $\det(\bU)=\prod_{i=1}^n u_{ii}\neq 0$ implies $\det(\bU_k)=\prod_{i=1}^k u_{ii}\neq 0$, and $\det(\bL_k)=1$ (@lem-unit-lower-triangular-group), so $\det(\bA_k)=\det(\bL_k)\det(\bU_k)\neq 0$.
:::

# Triangular Solves and Computational Complexity

::: {#def-triangular-solves name="Forward and Backward Substitution"}
Let $\bL \in \fR^{n \times n}$ be unit lower triangular and let $\bU \in \fR^{n \times n}$ be nonsingular upper triangular.
Solving $\bA\bx = \bb$ decouples into two triangular steps:

1.  **Forward substitution ($\bL\by = \bb$):**
    $$
    y_1 = b_1, \qquad y_i = b_i - \sum_{j=1}^{i-1} \ell_{ij} y_j \quad (i = 2, \dots, n).
    $$

2.  **Backward substitution ($\bU\bx = \by$):**
    $$
    x_n = \frac{y_n}{u_{nn}}, \qquad x_i = \frac{1}{u_{ii}} \left( y_i - \sum_{j=i+1}^n u_{ij} x_j \right) \quad (i = n-1, \dots, 1).
    $$
:::

::: {#thm-lu-complexity name="Computational Operation Count of LU Factorization"}
For a general dense matrix $\bA \in \fR^{n \times n}$, computing the LU factorization requires asymptotically $\frac{2}{3}n^3$ floating-point operations. Evaluating the forward and backward triangular substitution steps requires $2n^2-n$ flops for each right-hand side vector $\bb$.
:::

::: proof
Step $k$ computes $n-k$ multipliers ($n-k$ divisions) and updates the trailing $(n-k)\times(n-k)$ block via $a_{ij}\leftarrow a_{ij}-\ell_{ik}a_{kj}$ ($2(n-k)^2$ flops). Setting $m=n-k$ gives
$$
\sum_{k=1}^{n-1} \left[ (n-k) + 2(n-k)^2 \right]
    =2\sum_{m=1}^{n-1}m^2+\sum_{m=1}^{n-1}m
    =\frac{(n-1)n(2n-1)}{3}+\frac{(n-1)n}{2}
    =\frac{2}{3}n^3-\frac{1}{2}n^2-\frac{1}{6}n.
$$
Unit-diagonal forward substitution costs $\sum_{i=1}^n 2(i-1) = n^2 - n$ flops, and backward substitution costs $\sum_{i=1}^n [2(n-i) + 1] = n^2$ flops, totaling $2n^2 - n$ flops per right-hand side.
:::

# Partial Pivoting and the Growth Factor

In floating-point arithmetic, unpivoted Gaussian elimination fails if a pivot is zero, and it can be unstable when a pivot is small relative to the subdiagonal entries. Dividing by a small pivot creates large multipliers and can amplify rounding errors. Partial pivoting interchanges rows so that the pivot has maximal absolute value in its column. It keeps every multiplier at most one in magnitude and is usually stable, but it does not guarantee a small growth factor. The Wilkinson example below shows the exceptional worst case.

::: {#def-lup name="PA = LU Factorization with Partial Pivoting"}
Gaussian elimination with partial pivoting produces the decomposition
$$
\bP\bA = \bL\bU,
$$
where $\bP \in \fR^{n \times n}$ is a **permutation matrix** (obtained by permuting the rows of $\bI$, so $\bP^T\bP = \bI$) recording row swaps, $\bL \in \fR^{n \times n}$ is unit lower triangular with all subdiagonal entries bounded by $|\ell_{ij}| \leq 1$, and $\bU \in \fR^{n \times n}$ is upper triangular.
:::

::: {#thm-palu-existence name="Existence and Structure of PA = LU"}
Every matrix $\bA \in \fR^{n \times n}$ admits a factorization $\bP\bA = \bL\bU$, where $\bP$ is a permutation matrix, $\bL$ is unit lower triangular with $|\ell_{ij}| \leq 1$ for all $i > j$, and $\bU$ is upper triangular. If $\bA$ is nonsingular, then every diagonal entry of $\bU$ is nonzero.
:::

::: proofmap
Apply partial-pivot swaps $\bP_k$ and eliminators $\bM_k$, conjugate later swaps rightward past earlier $\bM_j$, and invert the permuted factors via @thm-elimination-matrices.
:::

::: proof
Set $\bA^{(0)} = \bA$. At step $k = 1,\dots,n-1$, pick $p_k \in \{k,\dots,n\}$ maximizing $|a_{ik}^{(k-1)}|$ and let $\bP_k$ swap rows $k$ and $p_k$ ($\bP_k = \bP_k^{-1} = \bP_k^T$, fixing rows $1,\dots,k-1$). If $(\bP_k\bA^{(k-1)})_{kk} = 0$, the entire subcolumn $i \geq k$ vanishes; set $\boldsymbol{\ell}_k = \bzero$ and $\bM_k = \bI$. Otherwise set $\ell_{ik} = (\bP_k\bA^{(k-1)})_{ik}/(\bP_k\bA^{(k-1)})_{kk}$ for $i>k$ (zero for $i\leq k$), so $|\ell_{ik}|\leq 1$, and $\bM_k = \bI - \boldsymbol{\ell}_k\be_k^T$. Updating $\bA^{(k)} = \bM_k\bP_k\bA^{(k-1)}$ preserves prior subdiagonal zeros (since $\bP_k$ swaps only rows $k,\dots,n$), so by @thm-elimination-matrices,
$$
\bU = \bA^{(n-1)} = \bM_{n-1}\bP_{n-1}\cdots\bM_1\bP_1\bA
$$
is upper triangular.

For $k > j$, $\bP_k$ fixes index $j$, so $\be_j^T\bP_k^{-1} = (\bP_k\be_j)^T = \be_j^T$ and
$$
\bP_k \bM_j \bP_k^{-1} = \bI - (\bP_k\boldsymbol{\ell}_j)\be_j^T,
$$
where $\bP_k\boldsymbol{\ell}_j$ still vanishes in entries $1,\dots,j$ and has $\|\bP_k\boldsymbol{\ell}_j\|_\infty \leq 1$. Pushing $\bP_{n-1},\dots,\bP_2$ rightward gives
$$
\bU = \widetilde{\bM}_{n-1}\cdots\widetilde{\bM}_1 \bP\bA,
    \qquad \bP = \bP_{n-1}\cdots\bP_1,
$$
with $\widetilde{\bM}_j = \bI - \widetilde{\boldsymbol{\ell}}_j\be_j^T$ and $\widetilde{\boldsymbol{\ell}}_j = \bP_{n-1}\cdots\bP_{j+1}\boldsymbol{\ell}_j$ ($\widetilde{\boldsymbol{\ell}}_{n-1}=\boldsymbol{\ell}_{n-1}$). Each $\widetilde{\boldsymbol{\ell}}_j$ vanishes in entries $1,\dots,j$ with $\|\widetilde{\boldsymbol{\ell}}_j\|_\infty\leq 1$. By the inverse-product identity of @thm-elimination-matrices,
$$
\bL = \widetilde{\bM}_1^{-1}\cdots\widetilde{\bM}_{n-1}^{-1} = \bI + \sum_{j=1}^{n-1}\widetilde{\boldsymbol{\ell}}_j\be_j^T
$$
is unit lower triangular with $|\ell_{ij}|\leq 1$, and $\bP\bA=\bL\bU$. If $\bA$ is nonsingular, then $\det(\bP)=\pm 1$, @lem-unit-lower-triangular-group, and @def-determinant-recap give $0\neq\det(\bP\bA)=\prod_{i=1}^n u_{ii}$, so every $u_{ii}\neq 0$.
:::

::: {.exercise .compute}
**Hand execution of unpivoted versus pivoted LU.** Consider the matrix
$$
\bA = \begin{pmatrix} 10^{-4} & 1 \\ 1 & 1 \end{pmatrix}, \qquad \bb = \begin{pmatrix} 1 \\ 2 \end{pmatrix}.
$$

1.  Compute the unpivoted LU factorization $\bA = \bL\bU$ in exact arithmetic, and evaluate the multiplier $\ell_{21}$.

2.  Simulate standard 3-digit floating-point arithmetic with rounding. Show that unpivoted elimination computes the erroneous solution $\hat{\bx} = (0, 1)^T$.

3.  Compute the pivoted factorization $\bP\bA = \bL\bU$ using partial pivoting. Verify that in 3-digit arithmetic, the computed solution recovers $(1, 1)^T$ with negligible error.
:::

::: {#thm-growth-factor-bound name="Wilkinson Growth Factor Bound for Partial Pivoting"}
Let $\bA \in \fR^{n \times n}$ be nonzero, and let $\bA^{(k)}$ ($k = 0, 1, \dots, n-1$) denote the matrix after $k$ steps of Gaussian elimination with $\bA^{(0)} = \bA$. The growth factor $\rho$ is defined by
$$
\rho = \frac{\max_{0 \leq k \leq n-1}\,\max_{1 \leq i,j \leq n} |a_{ij}^{(k)}|}{\max_{1 \leq i,j \leq n} |a_{ij}|}.
$$
For Gaussian elimination with partial pivoting, the growth factor satisfies
$$
\rho \leq 2^{n-1}.
$$
:::

::: proof
Set $M_k = \max_{i,j} |a_{ij}^{(k)}|$, with $M_0 > 0$ since $\bA \neq \bzero$. At step $k$, $\widetilde{\bA}^{(k-1)} = \bP_k\bA^{(k-1)}$ satisfies $\max_{i,j}|\widetilde{a}_{ij}^{(k-1)}| = M_{k-1}$ and $|\widetilde{a}_{kk}^{(k-1)}| = \max_{i \geq k} |\widetilde{a}_{ik}^{(k-1)}|$. If $\widetilde{a}_{kk}^{(k-1)} = 0$, no update occurs and $M_k = M_{k-1} \leq 2M_{k-1}$. Otherwise $|\ell_{ik}| = |\widetilde{a}_{ik}^{(k-1)}/\widetilde{a}_{kk}^{(k-1)}| \leq 1$ for $i > k$; rows $1,\dots,k$ stay bounded by $M_{k-1}$, and every updated entry ($i,j > k$) satisfies
$$
|a_{ij}^{(k)}| = |\widetilde{a}_{ij}^{(k-1)} - \ell_{ik} \widetilde{a}_{kj}^{(k-1)}| \leq M_{k-1} + M_{k-1} = 2 M_{k-1}.
$$
Thus $M_k \leq 2 M_{k-1}$, so induction yields $M_k \leq 2^k M_0 \leq 2^{n-1} M_0$ for all $k \leq n-1$, giving $\rho \leq 2^{n-1}$.
:::

::: {#exr-wilkinson-growth .derive}
**The Wilkinson counterexample and exponential growth.** Consider the $n \times n$ matrix
$$
\bW_n = \begin{pmatrix}
        1 & 0 & 0 & \dots & 0 & 1 \\
        -1 & 1 & 0 & \dots & 0 & 1 \\
        -1 & -1 & 1 & \dots & 0 & 1 \\
        \vdots & \vdots & \vdots & \ddots & \vdots & \vdots \\
        -1 & -1 & -1 & \dots & 1 & 1 \\
        -1 & -1 & -1 & \dots & -1 & 1
    \end{pmatrix}.
$$

1.  Assume that ties in pivot selection keep the current row. Show that partial pivoting performs no row swaps on $\bW_n$ because every diagonal entry already has absolute value 1, matching the maximum in its column.

2.  Compute the entries of the final column after each elimination step $k = 1, 2, \dots, n-1$.

3.  Prove that the final bottom-right entry grows as $u_{nn} = 2^{n-1}$, confirming that the bound in @thm-growth-factor-bound is tight.
:::

The growth factor matters because it controls the rounding errors committed during elimination. The next theorem expresses these errors as a perturbation of $\bA$. It uses the unit roundoff $u$ of @def-unit-roundoff and the constant $\gamma_k=ku/(1-ku)$, defined whenever $ku<1$. Absolute values and inequalities between matrices are taken entrywise.

::: {#thm-gepp-backward-error name="Backward Error of Gaussian Elimination"}
Let $\bA\in\fR^{n\times n}$ be nonsingular, and suppose Gaussian elimination with partial pivoting runs to completion in floating-point arithmetic with nonzero computed pivots $\hat{u}_{ii} \neq 0$ ($i = 1, \dots, n$). Assume $3nu<1$, where $u$ is the unit roundoff, and exclude overflow and underflow from the rounding model. Let $\bP$ be the computed permutation, let $\hat{\bL}$ and $\hat{\bU}$ be the computed factors, and let $\hat{\bx}$ be the solution of $\bA\bx=\bb$ computed by forward and backward substitution. Then
$$
(\bA+\Delta\bA)\hat{\bx}=\bb,
    \qquad
    |\bP\,\Delta\bA|\leq\gamma_{3n}|\hat{\bL}||\hat{\bU}|.
$$
:::

::: proofmap
Bound products of $s$ rounding factors by $\gamma_s$, apply to a generic multiply-subtract-divide recurrence for $\hat{\bL}\hat{\bU}$ and triangular solves, and combine perturbations.
:::

::: proof
Following @higham2002, take absolute values and inequalities entrywise under the standard floating-point model without overflow or underflow.

First, if $|\delta_l|\leq u$ and $\rho_l=\pm 1$, each $(1+\delta_l)^{\rho_l}\in[1-u,(1-u)^{-1}]$. By Bernoulli’s inequality, $(1-u)^s\geq 1-su$, so for $su<1$ its reciprocal is at most $(1-su)^{-1}=1+\gamma_s$; hence any product of at most $s$ such factors equals $1+\theta$ with $|\theta|\leq\gamma_s$.

Next, consider evaluating $x=(a-\sum_{k=1}^{m}b_kc_k)/d$ ($d\neq 0$) by sequentially subtracting $b_kc_k$ (multiplication error $\mu_k$, subtraction error $\delta_k$) from $a$ and dividing by $d$ (error $\delta_d$). Moving the rounding factors to the other side gives
$$
a=d\hat x(1+\theta_0)+\sum_{k=1}^{m}b_kc_k(1+\theta_k),
    \qquad |\theta_k|\leq\gamma_{m+1}\quad (k=0,\dots,m),
$$
since $d\hat x$ carries $[(1+\delta_d)\prod_{l=1}^{m}(1+\delta_l)]^{-1}$ ($m+1$ factors) and $b_kc_k$ carries $(1+\mu_k)/\prod_{l=1}^{k-1}(1+\delta_l)$ ($k\leq m$ factors); without division ($d=1,\delta_d=0$), $|\theta_k|\leq\gamma_m$.

After collecting exact row permutations into $\bP$, entry $(i,j)$ of $\bP\bA$ undergoes $m=i-1\leq n-1$ subtractions of $\hat\ell_{ik}\hat u_{kj}$ with no division when $i\leq j$ (producing $\hat u_{ij}$), and $m=j-1\leq n-2$ subtractions plus division by $\hat u_{jj}\neq 0$ when $i>j$ (producing $\hat\ell_{ij}$). Since $m+1\leq n$ in both cases, subtracting $\sum_{k=1}^{\min(i,j)}\hat\ell_{ik}\hat u_{kj}$ from the exact identity and applying the triangle inequality gives
$$
\hat{\bL}\hat{\bU}=\bP\bA+\bE,
    \qquad |\bE|\leq\gamma_n|\hat{\bL}||\hat{\bU}|.
$$
The same scalar bound on forward and backward substitution gives
$$
(\hat{\bL}+\Delta\bL)\hat{\by}=\bP\bb,\quad |\Delta\bL|\leq\gamma_n|\hat{\bL}|,
    \qquad
    (\hat{\bU}+\Delta\bU)\hat{\bx}=\hat{\by},\quad |\Delta\bU|\leq\gamma_n|\hat{\bU}|.
$$
Eliminating $\hat{\by}$ yields $(\bA+\Delta\bA)\hat{\bx}=\bb$ with $\bP\Delta\bA = \bE + \hat{\bL}\Delta\bU + \Delta\bL\hat{\bU} + \Delta\bL\Delta\bU$, so
$$
|\bP\Delta\bA|
    \leq(3\gamma_n+\gamma_n^2)|\hat{\bL}||\hat{\bU}|.
$$
For $3nu<1$, $1+3\gamma_n+\gamma_n^2\leq(1+\gamma_n)^3=(1-nu)^{-3}\leq(1-3nu)^{-1}=1+\gamma_{3n}$ (as $(1-nu)^3\geq 1-3nu$), giving $|\bP\,\Delta\bA|\leq\gamma_{3n}|\hat{\bL}||\hat{\bU}|$.
:::

::: {#cor-gepp-normwise name="Normwise Backward Error and the Growth Factor"}
Under the hypotheses of @thm-gepp-backward-error, let $\rho$ be the growth factor of the computed elimination. Then
$$
\frac{\|\Delta\bA\|_\infty}{\|\bA\|_\infty}\leq n^2\gamma_{3n}\,\rho.
$$
:::

::: proof
Set $a_{\max}=\max_{i,j}|a_{ij}|$. Partial pivoting gives $|\hat\ell_{ik}|\leq 1$ (under round-to-nearest), and $|\hat u_{kj}|\leq \rho a_{\max}$ by definition of $\rho$, so
$$
(|\hat{\bL}||\hat{\bU}|)_{ij}
    =\sum_{k=1}^n|\hat\ell_{ik}||\hat u_{kj}|
    \leq n\rho a_{\max}.
$$
By @thm-gepp-backward-error, every entry of $|\bP\Delta\bA|$ is at most $\gamma_{3n}n\rho a_{\max}$. Summing $n$ entries per row and using $\|\bP\Delta\bA\|_\infty=\|\Delta\bA\|_\infty$ and $a_{\max}\leq\|\bA\|_\infty$ yields
$$
\|\Delta\bA\|_\infty = \|\bP\Delta\bA\|_\infty \leq n^2\gamma_{3n}\rho a_{\max} \leq n^2\gamma_{3n}\rho\|\bA\|_\infty.
$$
:::

@cor-gepp-normwise shows that partial pivoting has a small $\infty$-norm backward error whenever the growth factor is modest; substituting this bound (with $\delta\bb=\bzero$) into @thm-linear-system-perturbation in the $\infty$-norm then bounds the relative forward error by roughly $\kappa_\infty(\bA)n^2\gamma_{3n}\rho$ whenever $\kappa_\infty(\bA)n^2\gamma_{3n}\rho < 1$. The worst-case bound $\rho\leq 2^{n-1}$ of @thm-growth-factor-bound is attained by special matrices such as the Wilkinson matrix in @exr-wilkinson-growth above, but such growth is rarely observed. For random matrices, Trefethen and Schreiber measured average growth factors of about $n^{2/3}$ for partial pivoting [@trefethenschreiber1990]. The factor $n^2$ in @cor-gepp-normwise is also pessimistic, since the bound assumes that every rounding error takes its worst possible value and sign.

# Iterative Refinement

@thm-gepp-backward-error bounds the backward error of the computed solution, but the forward error can still be as large as $\kappa(\bA)$ times that backward error. Iterative refinement reuses the computed factors to reduce the forward error. Each step costs one residual evaluation and one pair of triangular solves, which is small compared with the factorization.

::: {#def-iterative-refinement name="Iterative Refinement"}
Let $\hat{\bx}^{(0)}$ be computed from the factorization $\bP\bA\approx\hat{\bL}\hat{\bU}$. For $k=0,1,2,\dots$:

1.  Compute the residual $\br^{(k)}=\bb-\bA\hat{\bx}^{(k)}$, if possible in higher precision.

2.  Compute an approximate correction $\hat{\bd}^{(k)}$ by solving $\hat{\bL}\hat{\bU}\hat{\bd}^{(k)}=\bP\br^{(k)}$ with the existing factors.

3.  Update $\hat{\bx}^{(k+1)}=\hat{\bx}^{(k)}+\hat{\bd}^{(k)}$.
:::

Refinement improves the forward error when the factors are accurate enough to give a useful correction and the residual is computed more accurately than the factorization. The precise convergence conditions depend on $\kappa(\bA)$ and on the precisions used for the factorization, the residual, and the update [@higham2002].

# Julia: Reusing the Factors

The code below computes the factorization of @def-lup and keeps it, so that later solves can reuse it. $\bL$ and $\bU$ share one matrix, since the unit diagonal of $\bL$ need not be stored.

```julia
# code/lu.jl
# PA = LU, packed in one matrix: L strictly below the diagonal, U on and above it.
struct LUFactors
    packed::Matrix{Float64}
    swaps::Vector{Int}       # step k swapped rows k and swaps[k]
    singular::Bool           # a pivot was exactly zero
end
```

Swapping an entire row also swaps the multipliers already stored in it, as the proof of @thm-palu-existence requires. An exactly zero pivot sets a flag. This test does not detect ill-conditioning or guarantee a small forward error.

```julia
# code/lu.jl
function factor_lu(A)
    n = LinearAlgebra.checksquare(A)
    F, swaps, singular = Matrix{Float64}(A), zeros(Int, n), false   # F is a copy
    for k in 1:n
        p = k - 1 + argmax(abs.(F[k:n, k]))      # the first largest entry
        swaps[k] = p
        F[[k, p], :] = F[[p, k], :]
        if F[k, k] == 0
            singular = true
            continue
        end
        F[k+1:n, k] ./= F[k, k]                                # multipliers
        F[k+1:n, k+1:n] .-= F[k+1:n, k] .* F[k, k+1:n]'        # eliminate
    end
    return LUFactors(F, swaps, singular)
end
```

Forward and backward substitution (@def-triangular-solves) overwrite the right-hand side.

```julia
# code/lu.jl
function forward_unit!(LU, x)        # the diagonal of L is one and not stored
    for i in 1:length(x)
        x[i] -= dot(LU[i, 1:i-1], x[1:i-1])
    end
    return x
end

function backward!(LU, x)
    for i in length(x):-1:1
        x[i] = (x[i] - dot(LU[i, i+1:end], x[i+1:end])) / LU[i, i]
    end
    return x
end
```

A solve applies the row swaps and then both substitutions. It copies $\bb$ and leaves the factors unchanged.

```julia
# code/lu.jl
function solve(F::LUFactors, b)
    F.singular && error("the factor is singular")
    length(b) == length(F.swaps) || throw(DimensionMismatch("A and b differ in size"))
    x = Vector{Float64}(b)           # a copy, so b is unchanged
    for (k, p) in enumerate(F.swaps)
        x[k], x[p] = x[p], x[k]
    end
    return backward!(F.packed, forward_unit!(F.packed, x))
end
```

For $q$ right-hand sides, call `F = factor_lu(A)` once and then `solve(F, b)` for each $\bb$. The dominant work drops from $O(qn^3)$ to $O(n^3+qn^2)$. Julia's own `lu(A)` follows the same pattern with a faster blocked algorithm: `F = lu(A)`, then `F \ b`.

# Further Exercises

::: {.exercise .derive}
**Banded matrices and fill-in.** Let $\bA \in \fR^{n \times n}$ be a tridiagonal matrix ($a_{ij} = 0$ for $|i - j| > 1$) whose leading principal submatrices are all nonsingular (@thm-lu-existence).

1.  Prove that without pivoting, the factors $\bL$ and $\bU$ retain the tridiagonal sparsity structure, meaning $\bL$ is unit lower bidiagonal ($\ell_{ij} = 0$ for $i - j > 1$) and $\bU$ is upper bidiagonal ($u_{ij} = 0$ for $j - i > 1$).

2.  Calculate the flop count for unpivoted tridiagonal LU factorization and forward/backward substitution. Show that the total work is $O(n)$ instead of $O(n^3)$.

3.  Explain what happens to the upper bandwidth of $\bU$ when partial pivoting performs row interchanges.
:::

::: {.exercise .derive}
**Block LU decomposition and the Schur complement.** Partition a nonsingular matrix $\bA$ into blocks
$$
\bA = \begin{pmatrix} \bA_{11} & \bA_{12} \\ \bA_{21} & \bA_{22} \end{pmatrix},
$$
where $\bA_{11} \in \fR^{k \times k}$ is nonsingular.

1.  Show that block Gaussian elimination factors $\bA$ as
    $$
    \bA = \begin{pmatrix} \bI & \bzero \\ \bA_{21}\bA_{11}^{-1} & \bI \end{pmatrix}
            \begin{pmatrix} \bA_{11} & \bA_{12} \\ \bzero & \mathbf{S} \end{pmatrix},
    $$
    where $\mathbf{S} = \bA_{22} - \bA_{21}\bA_{11}^{-1}\bA_{12}$ is the Schur complement of $\bA_{11}$ in $\bA$.

2.  Prove that $\det(\bA) = \det(\bA_{11})\det(\mathbf{S})$.

3.  Relate the Schur complement $\mathbf{S}$ to the active submatrix remaining after $k$ steps of standard Gaussian elimination.
:::

::: {#exr-lu-exercises .derive}
**Determinants and multiple right-hand sides.** Let $\bP\bA = \bL\bU$ be an LU factorization with partial pivoting.

1.  Prove that $\det(\bA) = (-1)^s \prod_{i=1}^n u_{ii}$, where $s$ is the number of row interchanges recorded by $\bP$.

2.  Using @def-determinant-recap, explain why computing the determinant via $\bP\bA = \bL\bU$ requires $O(n^3)$ flops, whereas recursive cofactor expansion requires $O(n!)$ flops.

3.  For $m$ distinct right-hand side vectors $\bb_1, \dots, \bb_m$, analyze the computational cost of solving $\bA\bx_j = \bb_j$ by reusing the single factorization $\bP\bA = \bL\bU$ versus computing $m$ independent solves from scratch.
:::
