---
title: 'Vectors, Coordinates, and Linear Maps'
---

Scientific computing begins with representation. A physical state, a polynomial, a sampled signal, and an image are different objects, yet each can be represented by a finite list of numbers. The list is useful only after we say what its entries mean. That distinction between an object and its coordinates will matter throughout these notes.

Throughout, $\fR$, $\fZ$, and $\fC$ denote the real numbers, integers, and complex numbers. Most examples use real arithmetic. Complex numbers appear naturally when we study oscillations and eigenvalues.

::: {#def-scalar name="Scalar"}
An element of the number system under discussion is a **scalar**. In these notes that number system is usually $\fR$ and occasionally $\fC$.
:::

::: {#def-vector name="Vector"}
A **vector space** $V$ over $\fR$ is a nonempty set equipped with vector addition $+:V\times V\to V$ and scalar multiplication $\cdot:\fR\times V\to V$ (so $V$ is closed under both operations) satisfying the following laws for all $\bx,\by\in V$ and all $\alpha,\beta\in\fR$. Addition is associative and commutative, has a zero element $\bzero\in V$, and gives each vector $\bx\in V$ an additive inverse $-\bx\in V$. Scalar multiplication satisfies
$$
\begin{align*}
 \alpha(\beta\bx)&=(\alpha\beta)\bx,&1\bx&=\bx,\\
 \alpha(\bx+\by)&=\alpha\bx+\alpha\by,
 &(\alpha+\beta)\bx&=\alpha\bx+\beta\bx.
\end{align*}
$$
Elements of $V$ are called **vectors**. The same definition over $\fC$ permits complex scalars. A column of real numbers is one example of a vector. A polynomial is another: polynomial addition and scalar multiplication obey these laws.
:::

::: {.remark name="Vectors versus coordinates"}
A column of numbers therefore represents a vector only after we know what its coordinates refer to. The coordinates $(3,2)^T$ might describe a point, a velocity, the coefficients of $3+2t$, or two temperature readings. Computation manipulates the coordinates, while interpretation tells us what vector they represent.
:::

::: {#def-Rn name="$\fR^n$"}
The vector space $\fR^n$ consists of all ordered $n$-tuples of real numbers. We write vectors as columns unless stated otherwise:
$$
\bx=\begin{pmatrix}x_1\\ \vdots\\ x_n\end{pmatrix}\in\fR^n.
$$
In inline text we write this column compactly as $(x_1,\dots,x_n)^T$, previewing the transpose notation of @def-transpose. Vectors are added entry by entry and multiplied by scalars entry by entry. The zero vector is denoted by $\bzero$, and the **standard basis vectors** $\be_1,\dots,\be_n\in\fR^n$ have $1$ in entry $j$ and $0$ in all other entries, so that $\bx=\sum_{j=1}^n x_j\be_j$.
:::

::: {.remark name="Vector and matrix shapes in Julia"}
The code in these notes is written in Julia, where `[1.0, 2.0]` is a vector and `[4.0 1.0; 1.0 3.0]` is a $2\times 2$ matrix. `length(x)` gives the number of entries of a vector, and `size(A)` gives the row and column counts of a matrix. The product `A * x` checks that these agree and raises an error otherwise.
:::

# Span, Independence, and Basis

::: {#def-span-subspace name="Linear Combination, Span, and Subspace"}
Given vectors $\bv_1,\dots,\bv_k$ in a vector space $V$, a **linear combination** is any vector of the form
$$
c_1\bv_1+\cdots+c_k\bv_k
$$
with scalars $c_1,\dots,c_k$. Their **span** is the set of all such combinations. A nonempty subset $S\subseteq V$ is a **subspace** if every linear combination of vectors in $S$ remains in $S$. Equivalently, $S\subseteq V$ is a subspace if and only if $\bzero\in S$, $\bx+\by\in S$ for all $\bx,\by\in S$, and $\alpha\bx\in S$ for all $\bx\in S$ and all scalars $\alpha$.
:::

::: {.exercise .check}
Decide which of the following subsets of $\fR^3$ are subspaces: the plane $x_1+x_2=0$, the plane $x_1+x_2=1$, the set of vectors with at least one zero entry, and the span of $(1,1,0)^T$ and $(0,1,1)^T$. For every negative answer, identify a subspace axiom that fails.
:::

::: example
The vectors $(1,0,0)^T$ and $(0,1,0)^T$ span the coordinate plane in $\fR^3$ on which the third coordinate is zero. A plane not passing through the origin is not a subspace: it does not contain $\bzero$ and is not closed under scalar multiplication.
:::

A spanning list may contain redundant vectors. For example, $(1,1)^T$ adds no new vectors to the span of $(1,0)^T$ and $(0,1)^T$. We need a criterion for detecting this redundancy before using the list as a coordinate system.

::: {#def-basis name="Linear Independence and Basis"}
Vectors $\bv_1,\dots,\bv_k$ are **linearly independent** if
$$
c_1\bv_1+\cdots+c_k\bv_k=\bzero
$$
forces every coefficient $c_i$ to be zero. A **basis** of a vector space is a linearly independent spanning set.
:::

::: {#thm-basis-exchange name="Exchange, Extension, and Dimension"}
Let $V$ be spanned by $m$ vectors $\bw_1,\dots,\bw_m$.

1.  Every linearly independent list in $V$ contains at most $m$ vectors.

2.  Any linearly independent list in $V$ can be extended to a basis of $V$ by adding vectors from $\bw_1,\dots,\bw_m$.

3.  Any two bases of $V$ contain the same number of vectors. This common number is the **dimension** of $V$, written $\dim V$.
:::

::: proofmap
Steinitz replacement into the spanning list yields (1); appending vectors outside the span yields (2); applying (1) both ways yields (3).
:::

::: proof
1.  Let $\bv_1,\dots,\bv_k$ be linearly independent (so each $\bv_j\neq\bzero$). Starting from $S_0=(\bw_1,\dots,\bw_m)$, we build spanning lists $S_r$ of length $m$ containing $\bv_1,\dots,\bv_r$ and $m-r$ vectors from $\{\bw_j\}$. Given $S_{r-1}=(\bv_1,\dots,\bv_{r-1},\bw_r,\dots,\bw_m)$ (after relabeling) for $1\leq r\leq k$, spanning gives
    $$
    \bv_r=\sum_{i=1}^{r-1}\alpha_i\bv_i+\sum_{j=r}^{m}\beta_j\bw_j.
    $$
    Some $\beta_j\neq 0$ (hence $r\leq m$): otherwise $\bv_r=\sum_{i=1}^{r-1}\alpha_i\bv_i$, contradicting independence (or $\bv_1\neq\bzero$ when $r=1$). Relabeling so $\beta_r\neq 0$ and solving for $\bw_r$ expresses $\bw_r$ in terms of $S_r=(\bv_1,\dots,\bv_r,\bw_{r+1},\dots,\bw_m)$, which therefore still spans $V$. Running $k$ steps consumes $k$ vectors from $\{\bw_j\}$, so $k\leq m$.

2.  Starting from $L_0=(\bv_1,\dots,\bv_k)$, while $L_{r-1}$ does not span $V$, some $\bw_j\notin\operatorname{span}(L_{r-1})$ (otherwise $V=\operatorname{span}(\bw_1,\dots,\bw_m)\subseteq\operatorname{span}(L_{r-1})$). Appending $\bw_j$ gives $L_r$, which stays independent: $\sum c_i\bu_i+c\bw_j=\bzero$ ($\bu_i\in L_{r-1}$) forces $c=0$ (else $\bw_j\in\operatorname{span}(L_{r-1})$) and then all $c_i=0$. By (1), $|L_r|\leq m$, so this terminates in at most $m-k$ steps with a basis.

3.  For two bases $B_1,B_2$ of lengths $n_1,n_2$, applying (1) in both directions gives $n_1\leq n_2\leq n_1$.
:::

::: {#prp-grassmann-dimension name="Dimension Formula (Grassmann)"}
Let $U$ and $W$ be subspaces of a finite-dimensional vector space $V$, and let $U+W=\{\bu+\bw:\bu\in U,\;\bw\in W\}$. Then
$$
\dim(U+W)+\dim(U\cap W)=\dim U+\dim W.
$$
:::

::: proof
Extend a basis $\bz_1,\dots,\bz_k$ of $U\cap W$ (empty if $k=0$) via @thm-basis-exchange(2) to bases $\bz_1,\dots,\bz_k,\bu_1,\dots,\bu_p$ of $U$ and $\bz_1,\dots,\bz_k,\bw_1,\dots,\bw_q$ of $W$. Clearly $\{\bz_i,\bu_r,\bw_s\}$ spans $U+W$. If
$$
\sum_{i=1}^k\alpha_i\bz_i+\sum_{r=1}^p\beta_r\bu_r+\sum_{s=1}^q\gamma_s\bw_s=\bzero,
$$
then $\bv=\sum_{s=1}^q\gamma_s\bw_s=-\sum_{i=1}^k\alpha_i\bz_i-\sum_{r=1}^p\beta_r\bu_r\in U\cap W$, so $\bv=\sum_{i=1}^k\delta_i\bz_i$ for some $\delta_i$. Thus $\sum_{s=1}^q\gamma_s\bw_s-\sum_{i=1}^k\delta_i\bz_i=\bzero$, forcing every $\gamma_s=0$ by independence of the $W$-basis; substituting back forces every $\alpha_i=\beta_r=0$ by independence of the $U$-basis. Hence $\{\bz_i,\bu_r,\bw_s\}$ is a basis of $U+W$, giving $\dim(U+W)=k+p+q=\dim U+\dim W-\dim(U\cap W)$.
:::

::: {.exercise .check}
Carry out the Steinitz replacement steps of @thm-basis-exchange explicitly in $\fR^3$ starting from the spanning list $\be_1,\be_2,\be_3$ and the independent list $\bv_1=(1,1,0)^T$, $\bv_2=(0,1,1)^T$. At each step, identify a replaceable standard basis vector and verify that the updated list still spans $\fR^3$. Then apply @prp-grassmann-dimension to two distinct planes through the origin in $\fR^3$ to find the dimension of their intersection.
:::

::: {.remark name="Extending subspace bases"}
@thm-basis-exchange justifies phrases used later such as “extend a basis of the null space to a basis of the domain,” while @prp-grassmann-dimension supplies the subspace-intersection dimension counts used in eigenvalue and singular-value arguments.
:::

::: {#thm-unique-coordinates name="A Basis Gives Unique Coordinates"}
Let $\bv_1,\dots,\bv_n$ be a basis of a vector space $V$. Every $\bx\in V$ has exactly one representation
$$
\bx=x_1\bv_1+\cdots+x_n\bv_n.
$$
The scalars $x_1,\dots,x_n$ are the coordinates of $\bx$ in this basis.
:::

::: proof
Existence follows because $\bv_1,\dots,\bv_n$ spans $V$. For uniqueness, if $\bx=\sum_{i=1}^n x_i\bv_i=\sum_{i=1}^n y_i\bv_i$, subtracting gives
$$
\sum_{i=1}^n(x_i-y_i)\bv_i=\bzero,
$$
so $x_i=y_i$ for all $i$ by linear independence.
:::

::: {.remark name="Coordinate invariance of vectors"}
Coordinates change when the basis changes, but the vector does not. For example, the polynomial $p(t)=3+2t$ has coordinates $(3,2)^T$ in the basis $1,t$ and coordinates $(5,2)^T$ in the basis $1,t-1$. Confusing a vector with one coordinate list is a common source of conceptual errors in change-of-basis and eigenvalue arguments.
:::

# Matrices and Linear Maps

::: {#def-linear-map name="Linear Map"}
A map $T:V\to W$ is **linear** if, for all vectors $\bx,\by\in V$ and scalars $\alpha,\beta$,
$$
T(\alpha\bx+\beta\by)=\alpha T(\bx)+\beta T(\by).
$$
Linearity says that the response to a combination of inputs is the same combination of the individual responses.
:::

::: {#def-matrix name="Matrix"}
A real **matrix** $\bA=(a_{ij})\in\fR^{m\times n}$ is a rectangular array of real scalars with $m$ rows and $n$ columns (complex matrices form $\fC^{m\times n}$). Writing $\ba_1,\dots,\ba_n\in\fR^m$ for its columns, the **matrix–vector product** $\bA\bx\in\fR^m$ for $\bx=(x_1,\dots,x_n)^T\in\fR^n$ is defined entrywise and columnwise by
$$
(\bA\bx)_i=\sum_{j=1}^n a_{ij}x_j=\left(\sum_{j=1}^n x_j\ba_j\right)_i,
    \qquad i=1,\dots,m.
$$
Once bases have been selected in the domain and codomain, a matrix represents a linear map from $\fR^n$ to $\fR^m$. Its **column space** (or **range**) is $\mathcal{R}(\bA)=\{\bA\bx:\bx\in\fR^n\}=\operatorname{span}(\ba_1,\dots,\ba_n)\subseteq\fR^m$, and its **null space** is $\mathcal{N}(\bA)=\{\bx\in\fR^n:\bA\bx=\bzero\}\subseteq\fR^n$ (studied further in [Linearity and Fundamental Subspaces](linear-systems.md)).
:::

::: {#thm-matrix-from-basis name="The Columns Determine the Map"}
Let $\be_1,\dots,\be_n$ be the standard basis of $\fR^n$, and let $T:\fR^n\to\fR^m$ be linear. If the $j$th column of $\bA$ is $\ba_j=T(\be_j)$, then
$$
T(\bx)=\bA\bx=\sum_{j=1}^n x_j\ba_j.
$$
Thus a linear map is completely determined by what it does to a basis.
:::

::: proof
Expanding $\bx=\sum_{j=1}^n x_j\be_j$, linearity and $\ba_j=T(\be_j)$ give
$$
T(\bx)=T\!\left(\sum_{j=1}^n x_j\be_j\right)
 =\sum_{j=1}^n x_jT(\be_j)
 =\sum_{j=1}^n x_j\ba_j.
$$
By @def-matrix, $\sum_{j=1}^n x_j\ba_j=\bA\bx$ entrywise, so $T(\bx)=\bA\bx$.
:::

::: {.exercise .compute}
Let $p(t)=a+bt+ct^2$. Find its coordinates in the bases $1,t,t^2$ and $1,t-1,(t-1)^2$. Using @thm-matrix-from-basis, construct the matrix that converts the second coordinate vector into the first, and interpret each column.
:::

::: {.remark name="Column view of multiplication"}
This column view is more informative than memorizing the row-by-column rule. The set of all possible outputs $\bA\bx$ is the column space $\mathcal{R}(\bA)$, the span of the columns. A zero output means that one linear combination of the columns vanishes, placing $\bx\in\mathcal{N}(\bA)$. Existence and uniqueness for linear systems will grow directly from these two observations.
:::

::: example
For
$$
\bA=\begin{pmatrix}1&2\\3&-1\end{pmatrix},
    \qquad
    \bx=\begin{pmatrix}4\\5\end{pmatrix},
$$
the product is best read as
$$
\bA\bx
    =4\begin{pmatrix}1\\3\end{pmatrix}
     +5\begin{pmatrix}2\\-1\end{pmatrix}
    =\begin{pmatrix}14\\7\end{pmatrix}.
$$
The same calculation can be read row by row: each output coordinate is a weighted sum of the input coordinates.
:::

# Matrix Products

Composition of linear maps defines the matrix product. If $\bB\in\fR^{n\times p}$ represents a map from $\fR^p$ to $\fR^n$ and $\bA\in\fR^{m\times n}$ represents a map from $\fR^n$ to $\fR^m$, then the composition sends $\be_j$ first to the $j$th column $\bb_j$ of $\bB$ and then to $\bA\bb_j$. By @thm-matrix-from-basis, the matrix of the composition therefore has columns $\bA\bb_1,\dots,\bA\bb_p$.

::: {#def-matrix-product name="Matrix Product"}
For $\bA\in\fR^{m\times n}$ and $\bB\in\fR^{n\times p}$, the product $\bA\bB\in\fR^{m\times p}$ is the matrix with entries
$$
(\bA\bB)_{ij}=\sum_{k=1}^n a_{ik}b_{kj}.
$$
Equivalently, the $j$th column of $\bA\bB$ is $\bA\bb_j$. The product is defined only when the number of columns of $\bA$ equals the number of rows of $\bB$.
:::

::: {#def-identity-matrix name="Identity Matrix"}
The **identity matrix** $\bI_n\in\fR^{n\times n}$ has ones on the diagonal and zeros elsewhere. It represents the map that leaves every vector unchanged: $\bI_n\bx=\bx$. We omit the subscript when the dimension is clear. The zero matrix has every entry zero and sends every vector to the zero vector.
:::

::: {.exercise .check}
For $\bA=\begin{pmatrix}2&1\\0&3\end{pmatrix}$ and $\bB=\begin{pmatrix}1&-1\\2&4\end{pmatrix}$, compute $\bA\bB$ and $\bB\bA$ by entries and by columns. Find a matrix other than a multiple of $\bI$ that commutes with $\bA$.
:::

::: {.exercise .derive}
Use the column interpretation of multiplication in @def-matrix-product and @def-identity-matrix to prove $\bI_m\bA=\bA=\bA\bI_n$ for $\bA\in\fR^{m\times n}$. Why do the two identity matrices have different dimensions when $m\neq n$?
:::

Because the product represents composition, it is associative and distributes over addition. It is not commutative. For
$$
\bA=\begin{pmatrix}1&0\\0&2\end{pmatrix},
    \qquad
    \bB=\begin{pmatrix}0&1\\1&0\end{pmatrix},
    \qquad
    \bA\bB=\begin{pmatrix}0&1\\2&0\end{pmatrix}
    \neq
    \begin{pmatrix}0&2\\1&0\end{pmatrix}=\bB\bA.
$$
Scaling the coordinates and then exchanging them is a different map from exchanging them and then scaling.

# Transpose and Symmetry

::: {#def-transpose name="Matrix Transpose"}
The **transpose** of $\bA\in\fR^{m\times n}$ is the matrix $\bA^T\in\fR^{n\times m}$ defined by
$$
(\bA^T)_{ij}=a_{ji}.
$$
It turns columns into rows and rows into columns.
:::

::: {#def-symmetric name="Symmetric and Skew-Symmetric Matrices"}
A square matrix $\bA$ is **symmetric** if $\bA^T=\bA$ and **skew-symmetric** if $\bA^T=-\bA$.
:::

::: {.remark name="Symmetric and skew-symmetric splitting"}
Every square matrix splits uniquely into symmetric and skew-symmetric parts:
$$
\bA=\frac{\bA+\bA^T}{2}+\frac{\bA-\bA^T}{2}.
$$
Symmetric matrices will be especially important because they possess real eigenvalues and orthogonal eigenvectors.
:::

::: {#thm-transpose-props name="Properties of the Transpose"}
For conformable matrices and any scalar $\alpha$,
$$
\begin{align*}
    (\bA^T)^T&=\bA,&
    (\bA+\bB)^T&=\bA^T+\bB^T,\\
    (\alpha\bA)^T&=\alpha\bA^T,&
    (\bA\bB)^T&=\bB^T\bA^T.
\end{align*}
$$
:::

::: proof
The first three identities follow directly from $(\bA^T)_{ij}=a_{ji}$. For $\bA\in\fR^{m\times n}$ and $\bB\in\fR^{n\times p}$, @def-matrix-product and @def-transpose give, for $1\leq i\leq p$ and $1\leq j\leq m$,
$$
((\bA\bB)^T)_{ij}
    =(\bA\bB)_{ji}
    =\sum_{k=1}^n a_{jk}b_{ki}
    =\sum_{k=1}^n (\bB^T)_{ik}(\bA^T)_{kj}
    =(\bB^T\bA^T)_{ij}.
$$
:::

::: {.exercise .check}
Verify the first three identities of @thm-transpose-props entry by entry, check $(\bA\bB)^T=\bB^T\bA^T$ on a concrete $2\times 3$ matrix $\bA$ and $3\times 2$ matrix $\bB$, and prove @cor-reversal-law below by induction on $k$.
:::

::: {#cor-reversal-law name="Reversal Law for Multiple Factors"}
Repeated use of the product rule gives
$$
(\bA_1\bA_2\cdots\bA_k)^T=\bA_k^T\cdots\bA_2^T\bA_1^T.
$$
:::

::: {#prp-outer-product name="Outer Product is Symmetric of Rank One"}
For every nonzero $\bx\in\fR^n$, the outer product $\bx\bx^T$ is symmetric and has rank one, meaning its column space has dimension one. Moreover,
$$
\bx^T\bx=\sum_{i=1}^n x_i^2>0.
$$
:::

::: proof
By @thm-transpose-props, $(\bx\bx^T)^T=(\bx^T)^T\bx^T=\bx\bx^T$. Since column $j$ is $x_j\bx$ and $\bx\neq\bzero$ has some $x_j\neq 0$, $\mathcal{R}(\bx\bx^T)=\operatorname{span}(\bx)$ has dimension one. Moreover, $\bx^T\bx=\sum_{i=1}^n x_i^2>0$ because some $x_i\neq 0$.
:::

# Inverses and Determinants

A linear map from $\fR^n$ to itself can be undone exactly when its matrix has an inverse. The inverse is a useful theoretical object, but, as the remark below explains, it is rarely computed.

::: {#def-matrix-inverse name="Matrix Inverse"}
A square matrix $\bA\in\fR^{n\times n}$ is **invertible**, or nonsingular, if there is a matrix $\bA^{-1}$ with
$$
\bA\bA^{-1}=\bA^{-1}\bA=\bI.
$$
The inverse is unique. If $\bB$ and $\bC$ both satisfy the definition, then $\bB=\bB(\bA\bC)=(\bB\bA)\bC=\bC$.
:::

::: {#thm-inverse-props name="Properties of the Inverse"}
Let $\bA,\bB\in\fR^{n\times n}$ be invertible and let $\alpha\neq0$. Then $\bA^{-1}$, $\bA\bB$, $\alpha\bA$, and $\bA^T$ are invertible, with
$$
(\bA^{-1})^{-1}=\bA,
    \qquad
    (\bA\bB)^{-1}=\bB^{-1}\bA^{-1},
    \qquad
    (\alpha\bA)^{-1}=\alpha^{-1}\bA^{-1},
    \qquad
    (\bA^T)^{-1}=(\bA^{-1})^T.
$$
:::

::: {.exercise .derive}
Prove the inverse identities in @thm-inverse-props by multiplying each proposed inverse on both sides. For the transpose identity, transpose $\bA\bA^{-1}=\bI$ and use @thm-transpose-props. Which assumption is needed for the scalar identity?
:::

::: {.remark name="Factor instead of inverting"}
Scientific codes almost never form $\bA^{-1}$. To solve $\bA\bx=\bb$, they factor $\bA$ into triangular or orthogonal factors and solve with each factor in turn, which costs less and is more accurate than forming the inverse and multiplying. The reversal law $(\bA\bB)^{-1}=\bB^{-1}\bA^{-1}$ describes this procedure. To solve $\bA\bB\bx=\bb$, we first solve $\bA\by=\bb$ and then $\bB\bx=\by$.
:::

::: {#def-determinant-recap name="Determinant Properties (Recap)"}
For a square matrix $\bA\in\fR^{n\times n}$, the **determinant** $\det(\bA)\in\fR$ is the unique alternating multilinear function of the rows (equivalently, columns) normalized by $\det(\bI_n)=1$ [@meyer2000]. Later chapters use five standard properties:

1.  **Multiplicativity:** $\det(\bA\bB)=\det(\bA)\det(\bB)$ for all $\bA,\bB\in\fR^{n\times n}$.

2.  **Transpose invariance:** $\det(\bA^T)=\det(\bA)$.

3.  **Triangular matrices:** if $\bA$ is upper or lower triangular, then $\det(\bA)=\prod_{i=1}^n a_{ii}$.

4.  **Row operations:** swapping two rows flips the sign of $\det(\bA)$, scaling one row by $\alpha$ multiplies $\det(\bA)$ by $\alpha$, and adding a multiple of one row to another leaves $\det(\bA)$ unchanged.

5.  **Invertibility:** $\bA$ is invertible if and only if $\det(\bA)\neq 0$, in which case $\det(\bA^{-1})=1/\det(\bA)$.
:::

# Further Exercises

::: {.exercise .derive}
Prove that a list containing the zero vector is dependent. Prove that two nonzero vectors are dependent exactly when one is a scalar multiple of the other. Then use @thm-basis-exchange to explain why three vectors in $\fR^2$ cannot be independent.
:::

::: {.exercise .derive}
Suppose $T:\fR^n\to\fR^m$ is linear and $T(\be_j)=\bzero$ for every standard basis vector. Prove using @thm-matrix-from-basis that $T$ is the zero map. Why is checking only one vector insufficient when $n>1$? Would checking a redundant spanning list suffice?
:::

::: {.exercise .explore}
Write a matrix as both a collection of columns and a collection of rows. Use the two views to explain, without entrywise multiplication, what $\bA\bx$ and $\by^T\bA$ mean.
:::

::: {.exercise .derive}
A square matrix is **involutory** if $\bA^2=\bI$. Prove that $\bA$ is involutory if and only if $\bA$ is invertible and $\bA^{-1}=\bA$, and give an involutory $2\times2$ matrix other than $\pm\bI$. Interpret your example geometrically.
:::

::: {#exr-vector-space-foundations .derive}
Using @prp-outer-product, let $\bx\in\fR^n$ be nonzero and set $\bM=\bx\bx^T$. Show that $\bM\by=(\bx^T\by)\bx$ for every $\by\in\fR^n$, derive a closed-form formula for $\bM^k$ for all integers $k\geq 1$, and describe the null space $\mathcal{N}(\bM)$.
:::
