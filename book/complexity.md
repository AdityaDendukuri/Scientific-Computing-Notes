---
title: 'Cost Models and Sparse Storage'
---

To choose between algorithms, we compare both arithmetic and storage. A matrix may be small enough to store but too expensive to factor. A sparse matrix has sufficiently few nonzero entries that storing only those entries changes the cost of its basic operations.

We count additions and multiplications for dense products, then describe storage by coordinates and by rows. These formats also show how to assemble a sparse matrix from local contributions without first allocating a dense array.

# Asymptotic Notation and Operation Counts

::: {#def-big-o name="Asymptotic Notation"}
Let $f$ and $g$ be positive functions of an integer $n$. We write $f(n)=O(g(n))$ if there are constants $C>0$ and $n_0$ such that $f(n)\leq Cg(n)$ for every $n\geq n_0$. We write $f(n)=\Theta(g(n))$ if both $f(n)=O(g(n))$ and $g(n)=O(f(n))$ hold. The same notation extends to multiple positive parameters: we write $f(n,k)=O(g(n,k))$ when there is a constant $C>0$ such that $f(n,k)\leq Cg(n,k)$ for all sufficiently large arguments (for instance, $O(\operatorname{nnz}(\bA)+n)$ in sparse matrix algorithms).
:::

::: {.exercise .check}
Show that $3n^2+100n+5=\Theta(n^2)$, and arrange $5n^3+n$, $100n^2$, $n^2\log n$, and $2^{10}n^2$ in order of growth.
:::

::: {#def-flop name="Flop"}
A **flop** is one floating-point addition, subtraction, multiplication, division, or square root.
:::

::: {#thm-flop-costs name="Costs of the Basic Dense Kernels"}
Let $\bx,\by\in\fR^n$, $\bA\in\fR^{m\times n}$, $\bB\in\fR^{n\times p}$, and let $\bL=(\ell_{ij})\in\fR^{n\times n}$ be nonsingular and lower triangular (meaning $\ell_{ij}=0$ whenever $j>i$). The standard algorithms require

1.  $2n-1$ flops for the inner product $\bx^T\by$,

2.  $m(2n-1)$ flops for the product $\bA\bx$,

3.  $mp(2n-1)$ flops for the product $\bA\bB$,

4.  $n^2$ flops for the solution of $\bL\bz=\by$ by forward substitution.
:::

::: proof
1.  Forming $\sum_{j=1}^n x_jy_j$ uses $n$ multiplications and $n-1$ additions, totaling $2n-1$ flops.

2.  Each of the $m$ entries of $\bA\bx$ is a length-$n$ inner product, costing $m(2n-1)$ flops.

3.  Each of the $mp$ entries of $\bA\bB$ is a length-$n$ inner product, costing $mp(2n-1)$ flops.

4.  In forward substitution, row $i$ performs $i-1$ multiplications, $i-1$ subtractions, and $1$ division by $\ell_{ii}\neq 0$, totaling
    $$
    \sum_{i=1}^n[2(i-1)+1]=2\frac{n(n-1)}{2}+n=n^2.
    $$
:::

The order of evaluation matters even when the result does not change. For $\bA,\bB\in\fR^{n\times n}$ and $\bx\in\fR^n$, forming $(\bA\bB)\bx$ costs about $2n^3$ flops, whereas $\bA(\bB\bx)$ costs about $4n^2$ flops. The factorizations of later sections have costs of the same kind. Dense LU factorization requires about $\tfrac23n^3$ flops (@thm-lu-complexity), Cholesky about $\tfrac13n^3$, and Householder QR of an $m\times n$ matrix ($m\geq n$) about $2mn^2-\tfrac23n^3$.

::: {.example name="The dense barrier"}
At a sustained rate of $10^{10}$ flops per second, a dense LU factorization with $n=10^4$ requires about $\tfrac23\cdot10^{12}$ flops, or roughly one minute. With $n=10^5$ it requires about $\tfrac23\cdot10^{15}$ flops, or roughly nineteen hours, and storing the matrix in double precision requires $8\cdot10^{10}$ bytes. A finite-difference discretization on a $300\times300\times300$ grid already has $n\approx2.7\times10^7$ unknowns. Dense methods are therefore out of reach for such problems, and the matrix must be stored and used in a form that exploits its zero entries.
:::

::: {.remark name="Memory traffic"}
Flop counts ignore the cost of moving data between memory and the processor. A dense matrix–matrix product reuses each loaded entry $O(n)$ times, and blocked implementations run close to the peak arithmetic rate. A sparse matrix–vector product performs two flops for each stored nonzero but reads at least one value and one index for it. Its running time is therefore set by memory bandwidth rather than by the flop count, and reducing the number of stored entries reduces the running time directly.
:::

# Sparse Matrix Storage

A matrix is **sparse** when the number of its nonzero entries, written $\operatorname{nnz}(\bA)$, is much smaller than $n^2$. The finite-difference Poisson matrix on an $N\times N$ grid has $n=N^2$ unknowns and fewer than $5n$ nonzero entries. Stored densely, it would occupy $n^2$ words, and a matrix–vector product would cost $2n^2$ flops. A sparse format stores only the nonzero entries and their positions.

::: {#def-sparse-formats name="Coordinate and Compressed Sparse Row Formats"}
Let $\bA\in\fR^{n\times n}$ have $\operatorname{nnz}(\bA)$ nonzero entries.

1.  The **coordinate** (COO) format stores three arrays of length $t\geq\operatorname{nnz}(\bA)$ that list contributions as triplets $(i,j,a)$. The triplets may appear in any order, and repeated positions $(i,j)$ are understood to be summed (so $t=\operatorname{nnz}(\bA)$ when no duplicate positions or explicit zeros are stored).

2.  The **compressed sparse row** (CSR) format stores the nonzero values row by row in an array $\texttt{val}$, their column indices in an array $\texttt{col}$ of the same length, and an array $\texttt{ptr}$ of length $n+1$. The entries of row $i$ occupy positions $\texttt{ptr}_i,\dots,\texttt{ptr}_{i+1}-1$ of $\texttt{val}$ and $\texttt{col}$.
:::

The arrays below use mathematical indexing, beginning at one, as Julia does. In languages that count from zero, column indices and positions begin at zero, and the first row pointer is zero. The difference $\texttt{ptr}_{i+1}-\texttt{ptr}_i$ counts stored entries in row $i$ under either convention. An empty row has equal consecutive pointers.

::: {.exercise .check}
Let $\operatorname{tridiag}(-1,2,-1)$ denote the tridiagonal matrix with $2$ on the main diagonal and $-1$ on the first sub- and superdiagonals. Write the COO triplets and the CSR arrays of the $5\times5$ matrix $\operatorname{tridiag}(-1,2,-1)$, then compute $\bA\bx$ for $\bx=(1,2,3,4,5)^T$ directly from the CSR arrays.
:::

::: example
The matrix
$$
\bA=\begin{pmatrix}4&0&-1&0\\0&3&0&0\\-1&0&5&2\\0&0&2&6\end{pmatrix}
$$
has eight nonzero entries. Its CSR arrays are
$$
\begin{align*}
    \texttt{val}&=(4,-1,\;3,\;-1,5,2,\;2,6), &
    \texttt{col}&=(1,3,\;2,\;1,3,4,\;3,4), &
    \texttt{ptr}&=(1,3,4,7,9).
\end{align*}
$$
Row $3$ occupies positions $\texttt{ptr}_3=4$ through $\texttt{ptr}_4-1=6$.
:::

::: {#thm-csr-matvec name="Cost of a CSR Matrix–Vector Product"}
For $\bA$ stored in CSR format, the product $\by=\bA\bx$ computed by
$$
y_i=\sum_{k=\texttt{ptr}_i}^{\texttt{ptr}_{i+1}-1}\texttt{val}_k\,x_{\texttt{col}_k},
    \qquad i=1,\dots,n,
$$
requires at most $2\operatorname{nnz}(\bA)$ flops. The format stores $2\operatorname{nnz}(\bA)+n+1$ numbers.
:::

::: proof
Each stored entry contributes one multiplication $\texttt{val}_k x_{\texttt{col}_k}$ and at most one addition to $y_i$, totaling at most $2\operatorname{nnz}(\bA)$ flops (plus $O(n)$ row-pointer overhead, which matters if rows are empty). Storage holds $\texttt{val}$ and $\texttt{col}$ (length $\operatorname{nnz}(\bA)$ each) and $\texttt{ptr}$ (length $n+1$), totaling $2\operatorname{nnz}(\bA)+n+1$ numbers.
:::

The CSR format is efficient for computing $\bA\bx$ but inconvenient for constructing a matrix, because the position of an entry in $\texttt{val}$ depends on how many entries precede it. Matrices are therefore usually assembled in COO format, where a new entry is simply appended, and converted to CSR once assembly is complete.

::: {#thm-coo-to-csr name="Conversion from COO to CSR"}
A matrix given by $t$ triplets can be converted to CSR format in $O(t+n)$ operations.
:::

::: proofmap
Bucket the $t$ triplets by row via a count-and-prefix-sum pass, then deduplicate each row in $O(1)$ per entry using a row-timestamp array.
:::

::: proof
We use the linear-time bucket-and-stamp algorithm [@davis2006]:

1.  Zero $n$ row counters and scan the $t$ triplets $(i,j,a)$ to count entries per row: $O(t+n)$.

2.  Prefix-sum the row counts from $\texttt{tmp\_ptr}_1=1$ to locate each row’s slice in length-$t$ intermediate arrays: $O(n)$.

3.  Using a copy of $\texttt{tmp\_ptr}$ as per-row write pointers, scatter each triplet’s $(j,a)$ into its row’s next free slot: $O(t+n)$.

4.  Initialize $\texttt{stamp}_j=0$ ($j=1,\dots,n$), allocate $\texttt{pos}$ of length $n$, and set $w=1$. For each row $i=1,\dots,n$, set $\texttt{ptr}_i=w$ and scan its slice $\texttt{tmp\_ptr}_i,\dots,\texttt{tmp\_ptr}_{i+1}-1$: if $\texttt{stamp}_j=i$, add $a$ to $\texttt{val}_{\texttt{pos}_j}$; else write $\texttt{col}_w=j$, $\texttt{val}_w=a$, set $\texttt{stamp}_j=i$, $\texttt{pos}_j=w$, and increment $w$. Finish with $\texttt{ptr}_{n+1}=w$. Stamping with $i$ avoids clearing $\texttt{stamp}$ per row, so each of the $t$ entries takes $O(1)$ time: $O(t+n)$ total (columns need not be sorted within rows).
:::

::: {.example name="Assembling the Poisson matrix"}
For the one-dimensional Poisson matrix on $n$ interior grid points of $[0,1]$ with uniform spacing $h=1/(n+1)$, we append for each $i=1,\dots,n$ the triplet $(i,i,2h^{-2})$, together with $(i,i-1,-h^{-2})$ when $i>1$ and $(i,i+1,-h^{-2})$ when $i<n$. The result has $3n-2$ triplets and converts to CSR in $O(n)$ operations. Finite-element matrices are assembled in the same way by looping over elements, and each element contributes a small block of triplets that overlaps the contributions of its neighbors. The overlapping triplets are summed during the conversion.
:::

::: {.remark name="Column storage and transposes"}
The compressed sparse column (CSC) format stores $\bA$ column by column and is the CSR format of $\bA^T$. Column-oriented algorithms, such as sparse Cholesky factorization and column-oriented triangular solves, use CSC. A product $\bA^T\bx$ with a CSR matrix is computed by scattering $x_i\,\texttt{val}_k$ into position $\texttt{col}_k$ of the result. The scatter has the same flop count as the CSR product, but parallel threads that process different rows may then write to the same output entry.
:::

# Further Exercises

::: {.exercise .check}
Count the flops and the memory reads of the CSR product in @thm-csr-matvec, assuming 8-byte values and 4-byte indices. Compute the ratio of flops to bytes read, and explain why this ratio makes the product limited by memory bandwidth.
:::

::: {.exercise .derive}
Write the scatter algorithm for $\bA^T\bx$ from CSR arrays, and prove that it costs at most $2\operatorname{nnz}(\bA)$ flops.
:::

::: {#exr-complexity-exercises .compute}
Assemble the $N^2\times N^2$ five-point Poisson matrix on an $N\times N$ interior grid (@def-poisson-2d in [Linear Operators and the Poisson Equation](operators.md): diagonal entry $4$ at each grid node and $-1$ for each of its up to four nearest grid neighbors) in COO format, convert it to CSR, and compare the time of a sparse and a dense matrix–vector product for $N=50,100,200$. Report $\operatorname{nnz}$, the storage of both formats, and the two times.
:::
