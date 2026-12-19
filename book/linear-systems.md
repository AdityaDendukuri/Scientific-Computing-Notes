---
title: 'Linearity and Fundamental Subspaces'
---

# Linear Systems and Geometric Interpretations

::: example
Consider the pair of equations $x_1 + 2x_2 = 5$ and $3x_1 - x_2 = 1$, written in matrix form as
$$
\begin{pmatrix} 1 & 2 \\ 3 & -1 \end{pmatrix}
    \begin{pmatrix} x_1 \\ x_2 \end{pmatrix}
    = \begin{pmatrix} 5 \\ 1 \end{pmatrix}.
$$
Viewing the product by columns asks for weights $x_1, x_2$ such that $x_1\binom{1}{3} + x_2\binom{2}{-1} = \binom{5}{1}$, which has the unique solution $\bx = (1, 2)^T$. If we replace the second row by $2x_1 + 4x_2 = b_2$, however, both columns become multiples of $\binom{1}{2}$: then $\bb = (5, 10)^T$ admits infinitely many solutions, whereas $\bb = (5, 1)^T$ admits none. Understanding existence and uniqueness for any matrix requires describing which vectors the columns can produce and which inputs are sent to zero.
:::

::: {#def-linear-system name="Linear System"}
A linear system of $m$ equations in $n$ unknowns is written in matrix-vector form as
$$
\bA\bx = \bb,
$$
where $\bA \in \fR^{m \times n}$ is the coefficient matrix, $\bx \in \fR^n$ is the unknown solution vector, and $\bb \in \fR^m$ is the right-hand side vector.
:::

::: {.exercise .check}
Consider
$$
\bA=\begin{pmatrix}1&2\\2&4\end{pmatrix}.
$$
Find every solution for $\bb=(1,2)^T$, then show that no solution exists for $\bb=(1,3)^T$. Interpret the two systems as pairs of lines. Which multiples of the columns can the matrix produce, and which nonzero vectors does it send to zero?
:::

::: {.remark name="Row versus column perspectives"}
There are two complementary geometric interpretations of $\bA\bx = \bb$:

1.  **Row view:** Write the rows of $\bA$ as $\br_1^T, \dots, \br_m^T$. Each nonzero row $\br_i^T\bx=b_i$ defines an affine hyperplane in $\fR^n$. A zero row gives either no restriction or an inconsistent equation, depending on $b_i$. Solving the system means locating the mutual intersection of these $m$ hyperplanes.

2.  **Column view:** Partitioning $\bA = [\ba_1, \dots, \ba_n]$ into its columns, the product evaluates to $\bA\bx = \sum_{j=1}^n x_j \ba_j$. Solving the system means expressing the vector $\bb$ as a linear combination of the column vectors of $\bA$.
:::

::: {#thm-superposition name="Superposition Principle"}
Let $\bA \in \fR^{m \times n}$ define a linear map. If $\bA\bx_1 = \bb_1$ and $\bA\bx_2 = \bb_2$, then for any scalars $\alpha, \beta \in \fR$,
$$
\bA(\alpha\bx_1 + \beta\bx_2) = \alpha\bb_1 + \beta\bb_2.
$$
Consequently, the linear combination $\alpha\bx_1 + \beta\bx_2$ is a solution (and the unique solution when $\mathcal{N}(\bA)=\{\bzero\}$) to the linear system with composite right-hand side $\alpha\bb_1 + \beta\bb_2$.
:::

::: {.exercise .derive}
Prove @thm-superposition by distributing $\bA$ over the linear combination. If $\bA$ is singular and the two systems are consistent, explain why the conclusion still holds even though their solutions may not be unique.
:::

# Invertibility and the Four Fundamental Subspaces

The solvability and uniqueness of solutions are governed by four fundamental subspaces associated with $\bA$.

::: {#def-four-fundamental-subspaces name="The Four Fundamental Subspaces"}
Let $\bA \in \fR^{m \times n}$.

1.  The **Column Space (Range)** $\mathcal{R}(\bA) = \{ \bA\bx : \bx \in \fR^n \} \subseteq \fR^m$.

2.  The **Null Space (Kernel)** $\mathcal{N}(\bA) = \{ \bx \in \fR^n : \bA\bx = \bzero \} \subseteq \fR^n$.

3.  The **Row Space** $\mathcal{R}(\bA^T) = \{ \bA^T\by : \by \in \fR^m \} \subseteq \fR^n$.

4.  The **Left Null Space** $\mathcal{N}(\bA^T) = \{ \by \in \fR^m : \bA^T\by = \bzero \} \subseteq \fR^m$.

The rank $r = \operatorname{rank}(\bA)$ is the dimension of the column space $\mathcal{R}(\bA)$.
:::

::: {#thm-rank-nullity name="The Rank–Nullity Theorem"}
Let $\bA \in \fR^{m \times n}$ with rank $r = \dim \mathcal{R}(\bA)$. Then
$$
\operatorname{rank}(\bA) + \dim \mathcal{N}(\bA) = n.
$$
:::

::: proof
Let $k = \dim \mathcal{N}(\bA)$. If $k = n$, then $\bA = \bzero$ and $r = 0$, so $r + k = n$. Otherwise $0 \leq k \leq n-1$; extend a basis $\{\bv_1, \dots, \bv_k\}$ of $\mathcal{N}(\bA)$ (empty if $k = 0$) to a basis $\{\bv_1, \dots, \bv_n\}$ of $\fR^n$ via @thm-basis-exchange. For any $\bx = \sum_{i=1}^n c_i \bv_i \in \fR^n$, since $\bA\bv_i = \bzero$ for $i \leq k$,
$$
\bA\bx = \sum_{i=k+1}^n c_i \bA\bv_i,
$$
so $\{\bA\bv_{k+1}, \dots, \bA\bv_n\}$ spans $\mathcal{R}(\bA)$. For independence, if $\sum_{i=k+1}^n d_i \bA\bv_i = \bzero$, then $\bw = \sum_{i=k+1}^n d_i \bv_i \in \mathcal{N}(\bA)$, so $\bw = \sum_{j=1}^k a_j \bv_j$ for some scalars $a_j$ (empty sum if $k=0$). Thus
$$
\sum_{j=1}^k a_j \bv_j - \sum_{i=k+1}^n d_i \bv_i = \bzero,
$$
forcing all $a_j = d_i = 0$ by independence of $\{\bv_1, \dots, \bv_n\}$. Hence $\{\bA\bv_{k+1}, \dots, \bA\bv_n\}$ is a basis of $\mathcal{R}(\bA)$, giving $r = n - k$.
:::

::: {#cor-square-invertibility name="Invertibility of Square Matrices"}
Let $\bA \in \fR^{n \times n}$ be a square matrix. The following statements are equivalent:

1.  $\bA$ is invertible (there exists $\bA^{-1} \in \fR^{n \times n}$ with $\bA\bA^{-1} = \bA^{-1}\bA = \bI$).

2.  $\mathcal{N}(\bA) = \{\bzero\}$.

3.  $\mathcal{R}(\bA) = \fR^n$.

4.  $\operatorname{rank}(\bA) = n$.

5.  $\bA$ has a left inverse ($\bL\bA = \bI$) or a right inverse ($\bA\bR = \bI$).
:::

::: proof
By @thm-rank-nullity, $\dim\mathcal{N}(\bA)=0 \iff \operatorname{rank}(\bA)=n$; by @thm-basis-exchange, $\dim\mathcal{R}(\bA)=n \iff \mathcal{R}(\bA)=\fR^n$, so (2)$\iff$(3)$\iff$(4).

Clearly (1)$\implies$(5). If $\bL\bA=\bI$, then $\bA\bx=\bzero \implies \bx=\bL\bA\bx=\bzero$, giving (2); if $\bA\bR=\bI$, then every $\bb=\bA(\bR\bb)\in\mathcal{R}(\bA)$, giving (3). Thus (5)$\implies$(2)–(4).

Finally, assume (2) and (3). By (3), pick $\bc_j$ with $\bA\bc_j=\be_j$ ($j=1,\dots,n$) and form $\bC=[\bc_1,\dots,\bc_n]$, so $\bA\bC=\bI$. Then $\bA(\bC\bA-\bI)=\bzero$, so every column of $\bC\bA-\bI$ lies in $\mathcal{N}(\bA)=\{\bzero\}$ by (2), giving $\bC\bA=\bI$ and (1).
:::

::: {#def-direct-sum name="Direct Sum"}
A vector space $W$ is the **direct sum** of two subspaces $U, V \subseteq W$, written $W = U \oplus V$, if every $\bx \in W$ has a unique representation $\bx = \bu + \bv$ with $\bu \in U$ and $\bv \in V$. Equivalently, $W = \{\bu + \bv : \bu \in U,\, \bv \in V\}$ and $U \cap V = \{\bzero\}$.
:::

::: {#thm-fundamental-subspaces-orthogonality name="Fundamental Theorem of Linear Algebra and Orthogonal Decompositions"}
For any matrix $\bA \in \fR^{m \times n}$:

1.  The row space and null space are orthogonal complements in $\fR^n$:
    $$
    \mathcal{R}(\bA^T) \perp \mathcal{N}(\bA) \qquad \text{and} \qquad \fR^n = \mathcal{R}(\bA^T) \oplus \mathcal{N}(\bA).
    $$

2.  The column space and left null space are orthogonal complements in $\fR^m$:
    $$
    \mathcal{R}(\bA) \perp \mathcal{N}(\bA^T) \qquad \text{and} \qquad \fR^m = \mathcal{R}(\bA) \oplus \mathcal{N}(\bA^T).
    $$

Consequently, $\dim \mathcal{R}(\bA^T) = \dim \mathcal{R}(\bA) = \operatorname{rank}(\bA)$.
:::

::: proofmap
Identify $\mathcal{N}(\bA)=\mathcal{R}(\bA^T)^\perp$, prove $\dim S^\perp=n-\dim S$, $\fR^n=S\oplus S^\perp$, and $S^{\perp\perp}=S$ via $\bB\bB^T$ and @thm-rank-nullity, then apply to $\bA$ and $\bA^T$.
:::

::: proof
Writing the rows of $\bA$ as $\br_1^T,\dots,\br_m^T$, we have $\bA\bx=\bzero \iff \br_i^T\bx=0$ for all $i \iff (\sum_{i=1}^m c_i\br_i)^T\bx=0$ for all $c_i$. By @def-orthogonal-complement, $\mathcal{N}(\bA)=\mathcal{R}(\bA^T)^\perp$.

Next, let $S\subseteq\fR^n$ have dimension $k$ (the case $k=0$, $S=\{\bzero\}$, $S^\perp=\fR^n$ is immediate). For $k\geq 1$, place a basis $\{\bs_1,\dots,\bs_k\}$ of $S$ as the rows of $\bB\in\fR^{k\times n}$, so $S^\perp=\mathcal{N}(\bB)$ by @def-orthogonal-complement. If $\bB\bB^T\by=\bzero$, then
$$
\|\bB^T\by\|_2^2 = \by^T\bB\bB^T\by = 0 \quad \Longrightarrow \quad \sum_{i=1}^k y_i \bs_i = \bB^T\by = \bzero,
$$
forcing $\by=\bzero$ by independence. Hence $\bB\bB^T$ is invertible (@cor-square-invertibility), so every $\bc\in\fR^k$ satisfies $\bc=\bB(\bB^T(\bB\bB^T)^{-1}\bc)\in\mathcal{R}(\bB)$, giving $\operatorname{rank}(\bB)=k$. By @thm-rank-nullity,
$$
\dim S^\perp = \dim \mathcal{N}(\bB) = n - \operatorname{rank}(\bB) = n - \dim S.
$$
Since $\bv\in S\cap S^\perp \implies \|\bv\|_2^2=\bv^T\bv=0$, we have $S\cap S^\perp=\{\bzero\}$. Thus the union of bases of $S$ and $S^\perp$ is an independent list of $k+(n-k)=n$ vectors, hence a basis of $\fR^n$ (@thm-basis-exchange), giving $\fR^n=S\oplus S^\perp$ (@def-direct-sum). Applying the dimension formula to $S^\perp$ gives $\dim S^{\perp\perp}=n-\dim S^\perp=\dim S$; since $S\subseteq S^{\perp\perp}$, @thm-basis-exchange yields $S^{\perp\perp}=S$.

Taking $S=\mathcal{R}(\bA^T)$ gives $\mathcal{N}(\bA)^\perp=\mathcal{R}(\bA^T)$, $\fR^n=\mathcal{R}(\bA^T)\oplus\mathcal{N}(\bA)$ (item 1), and via @thm-rank-nullity,
$$
\dim\mathcal{R}(\bA^T) = n - \dim\mathcal{N}(\bA) = \operatorname{rank}(\bA).
$$
Applying item 1 to $\bA^T\in\fR^{n\times m}$ yields item 2.
:::

::: {#thm-fredholm-alternative name="Solvability and the Left Null Space"}
The linear system $\bA\bx = \bb$ has a solution if and only if $\bb \in \mathcal{R}(\bA)$.
Equivalently, $\bA\bx = \bb$ is solvable if and only if $\bb$ is orthogonal to every vector in the left null space of $\bA$:
$$
\bA\bx = \bb \text{ has a solution} \iff \by^T\bb = 0 \quad \text{for all } \by \text{ such that } \bA^T\by = \bzero.
$$
If a solution exists and $\bx_p$ is one particular solution, the complete set of solutions is the affine space
$$
\bx = \bx_p + \bz, \qquad \bz \in \mathcal{N}(\bA).
$$
:::

::: proof
By @def-four-fundamental-subspaces and @thm-fundamental-subspaces-orthogonality, $\bA\bx=\bb$ is solvable iff $\bb\in\mathcal{R}(\bA)=\mathcal{N}(\bA^T)^\perp$, i.e., iff $\by^T\bb=0$ for every $\by$ with $\bA^T\by=\bzero$.

Given a particular solution $\bx_p$, any $\bz\in\mathcal{N}(\bA)$ satisfies $\bA(\bx_p+\bz)=\bA\bx_p+\bA\bz=\bb$. Conversely, if $\bA\bx=\bb$, then $\bA(\bx-\bx_p)=\bb-\bb=\bzero$, so $\bx-\bx_p\in\mathcal{N}(\bA)$ and $\bx\in\bx_p+\mathcal{N}(\bA)$.
:::

::: {.exercise .check}
**The Fredholm alternative and inconsistent systems.** Consider the $3 \times 2$ system
$$
\bA = \begin{pmatrix} 1 & 1 \\ 1 & 2 \\ 2 & 3 \end{pmatrix}, \qquad \bb = \begin{pmatrix} 1 \\ 2 \\ b_3 \end{pmatrix}.
$$

1.  Compute a basis for the left null space $\mathcal{N}(\bA^T)$.

2.  Apply @thm-fredholm-alternative to find the exact value of $b_3$ that makes the system consistent.

3.  For $b_3 = 5$, find the orthogonal projection of $\bb$ onto $\mathcal{R}(\bA)$ and compute the minimum residual norm $\min_{\bx} \|\bA\bx - \bb\|_2$. *Hint:* Since $\mathcal{N}(\bA^T)$ is one-dimensional and $\fR^3 = \mathcal{R}(\bA) \oplus \mathcal{N}(\bA^T)$ by @thm-fundamental-subspaces-orthogonality, project $\bb$ onto $\mathcal{N}(\bA^T)$ using @thm-line-projection and subtract that component from $\bb$.
:::

::: {.remark name="Fredholm alternative"}
This compatibility condition is often called the finite-dimensional Fredholm alternative. Each left-null vector describes one obstruction that a solvable right-hand side must avoid.
:::

# Further Exercises

::: {.exercise .compute}
**Dimensions and bases for the four fundamental subspaces.** Let
$$
\bA = \begin{pmatrix} 1 & 2 & 1 & 3 \\ 2 & 4 & 1 & 4 \\ 3 & 6 & 2 & 7 \end{pmatrix}.
$$

1.  Use elementary row operations to reduce $\bA$ to upper triangular (row echelon) form, identify its pivot columns, and determine the rank $r = \operatorname{rank}(\bA)$.

2.  Find bases for $\mathcal{R}(\bA)$, $\mathcal{N}(\bA)$, $\mathcal{R}(\bA^T)$, and $\mathcal{N}(\bA^T)$. After studying QR factorization, return and replace them by orthonormal bases.

3.  Confirm that $\dim \mathcal{R}(\bA) + \dim \mathcal{N}(\bA^T) = 3$ and $\dim \mathcal{R}(\bA^T) + \dim \mathcal{N}(\bA) = 4$.

4.  Verify numerically that every vector in your basis of $\mathcal{R}(\bA^T)$ is orthogonal to every vector in your basis of $\mathcal{N}(\bA)$.
:::

::: {#exr-linear-systems-exercises .derive}
**Decomposition into row space and null space components.** Let $\bA \in \fR^{m \times n}$.

1.  Using @thm-fundamental-subspaces-orthogonality, prove that every vector $\bx \in \fR^n$ has a unique orthogonal decomposition $\bx = \bx_{\text{row}} + \bx_{\text{null}}$ with $\bx_{\text{row}} \in \mathcal{R}(\bA^T)$ and $\bx_{\text{null}} \in \mathcal{N}(\bA)$.

2.  Show that $\bA\bx = \bA\bx_{\text{row}}$, demonstrating that the null-space component contributes nothing to the output.

3.  Prove that among all solutions to a consistent underdetermined system $\bA\bx = \bb$, the unique solution of minimal Euclidean norm $\|\bx\|_2$ lies strictly in the row space: $\bx_{\text{min}} \in \mathcal{R}(\bA^T)$.
:::
