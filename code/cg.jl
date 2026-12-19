using LinearAlgebra

# The matrix tridiag(-1, 2, -1), applied to x without storing it.
function poisson(x)
    n = length(x)
    return [2x[i] - (i > 1 ? x[i-1] : 0) - (i < n ? x[i+1] : 0) for i in 1:n]
end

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
