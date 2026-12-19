---
title: 'From Formulas to Efficient Code'
---

::: route
**Problem.** Why can two programs computing the same matrix product take different amounts of time?

**Path.** Implement the defining sums, change memory access, reuse tiles, and measure time alongside numerical agreement.
:::

The operation counts of [Cost Models and Sparse Storage](complexity.md) describe arithmetic work. They do not describe the order in which operands move through memory. Here we preserve the mathematical operation while changing that order. The examples are in Julia.

# A Direct Matrix Product

For $A\in\fR^{m\times k}$ and $B\in\fR^{k\times n}$, entry $c_{ij}$ is the dot product of row $i$ of $A$ and column $j$ of $B$. The straightforward implementation writes this sum explicitly.

```julia
# code/matmul.jl
# C <- A*B, one dot product per entry.
function matmul!(C, A, B)
    check_product(C, A, B)
    fill!(C, 0)
    @inbounds for i in axes(A, 1), j in axes(B, 2), k in axes(A, 2)
        C[i, j] += A[i, k] * B[k, j]
    end
    return C
end
```

The caller provides the output $C$, so repeated calls can reuse the same storage. The helper `check_product` requires matching dimensions and a $C$ that is neither $A$ nor $B$, since overwriting an input would corrupt later sums. After that check, `@inbounds` safely skips the bounds test on every entry.

# Contiguous Access and Reuse

::: {#def-locality name="Locality and Arithmetic Intensity"}
Spatial locality means accessing nearby memory locations; temporal locality means using recently accessed data again. Arithmetic intensity is the ratio of arithmetic operations to bytes transferred across a specified memory boundary. The boundary matters: reuse in cache can reduce traffic from main memory without changing the flop count.
:::

::: {#def-column-major name="Column-Major Storage"}
An $m\times n$ matrix in column-major storage keeps entry $(i,j)$ at position $i+(j-1)m$, counting from one. Consecutive entries of a column are adjacent in memory, and consecutive entries of a row are $m$ positions apart. Julia, Fortran, and MATLAB use this order. Row-major storage, used by C and by default in NumPy, keeps rows contiguous instead.
:::

In the inner loop above, $A(i,k)$ advances by an entire column at every step. Making $i$ the innermost loop instead walks down columns of $A$ and $C$ and reuses one value $B(k,j)$.

```julia
# code/matmul.jl
# The same sums; the inner loop now runs down columns of A and C.
function matmul_columns!(C, A, B)
    check_product(C, A, B)
    fill!(C, 0)
    @inbounds for j in axes(B, 2), k in axes(A, 2), i in axes(A, 1)
        C[i, j] += A[i, k] * B[k, j]
    end
    return C
end
```

Both versions perform $O(mkn)$ arithmetic. The second makes independent contiguous updates that the compiler can vectorize.

::: {#def-blocking name="Blocking"}
Blocking partitions an operation into smaller subproblems so that useful data can be reused while resident in cache. A tile is one such block. Tile boundaries must cover the whole matrix, including a final partial tile when a dimension is not divisible by the block size.
:::

```julia
# code/matmul.jl
# The same sums, one tile at a time. Tiles at the edge may be smaller.
function matmul_blocked!(C, A, B; block = 32)
    check_product(C, A, B)
    block > 0 || throw(ArgumentError("block must be positive"))
    fill!(C, 0)
    tiles(n) = (s:min(s + block - 1, n) for s in 1:block:n)
    for J in tiles(size(B, 2)), K in tiles(size(A, 2)), I in tiles(size(A, 1))
        @inbounds for j in J, k in K, i in I
            C[i, j] += A[i, k] * B[k, j]
        end
    end
    return C
end
```

A block size of 32 is an experimental choice, not a universal optimum. Blocking can lose when loop overhead outweighs saved memory traffic. Production implementations, such as the BLAS library behind Julia's `A * B`, also pack tiles into contiguous buffers, use processor-specific inner loops, and divide work among threads.

# Measuring an Optimization

::: {#def-benchmark name="Benchmark Trial"}
A benchmark trial times a specified operation on specified inputs. Report the language version, compiler settings, scalar type, hardware, thread count, input sizes, repeated-trial statistic, and numerical check. Setup, computation, and plotting are separate stages unless the stated quantity intentionally includes them.
:::

```julia
# code/matmul.jl
# Median of seven runs, after one warm-up that also compiles the code.
# check() inspects the result outside the timed region.
function median_time(work, check)
    work(); check()
    times = map(1:7) do _
        t = @elapsed work()
        check()
        t
    end
    return median(times)
end
```

Julia compiles a function the first time it is called with given argument types, so the warm-up run matters. Each result is compared with `A * B` outside the timed region. The timings include clearing the output and exclude its allocation.

![Median time of seven runs for the same matrix product, in double precision on one thread of an Apple M1 Pro with Julia 1.13.4. The curves compare implementations, not different asymptotic complexities.](figures/matmul.png)

The curves are observations for one machine. A crossover or lack of improvement is a result to explain, not something to hide. Change one variable at a time: matrix size, tile size, or thread count. This serial experiment says nothing about parallel scaling.

::: {.exercise .compute}
Run the benchmark for block sizes 16, 32, and 64 with the same input matrices. Record both elapsed time and numerical differences. Explain why the same tile size need not win at every matrix order.
:::

::: {.exercise .explore}
Relate the loop order to @def-column-major. Predict which loop order would be fastest if the storage were row-major, and test the prediction by storing $A^T$, $B^T$, and $C^T$ instead.
:::
