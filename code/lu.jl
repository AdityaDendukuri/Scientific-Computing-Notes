using LinearAlgebra

# PA = LU, packed in one matrix: L strictly below the diagonal, U on and above it.
struct LUFactors
    packed::Matrix{Float64}
    swaps::Vector{Int}       # step k swapped rows k and swaps[k]
    singular::Bool           # a pivot was exactly zero
end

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

function solve(F::LUFactors, b)
    F.singular && error("the factor is singular")
    length(b) == length(F.swaps) || throw(DimensionMismatch("A and b differ in size"))
    x = Vector{Float64}(b)           # a copy, so b is unchanged
    for (k, p) in enumerate(F.swaps)
        x[k], x[p] = x[p], x[k]
    end
    return backward!(F.packed, forward_unit!(F.packed, x))
end
