using Statistics

function check_product(C, A, B)
    size(A, 2) == size(B, 1) && size(C) == (size(A, 1), size(B, 2)) ||
        throw(DimensionMismatch("C = A*B has incompatible sizes"))
    C === A || C === B ? throw(ArgumentError("C must not be A or B")) : nothing
end

# C <- A*B, one dot product per entry.
function matmul!(C, A, B)
    check_product(C, A, B)
    fill!(C, 0)
    @inbounds for i in axes(A, 1), j in axes(B, 2), k in axes(A, 2)
        C[i, j] += A[i, k] * B[k, j]
    end
    return C
end

# The same sums; the inner loop now runs down columns of A and C.
function matmul_columns!(C, A, B)
    check_product(C, A, B)
    fill!(C, 0)
    @inbounds for j in axes(B, 2), k in axes(A, 2), i in axes(A, 1)
        C[i, j] += A[i, k] * B[k, j]
    end
    return C
end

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
