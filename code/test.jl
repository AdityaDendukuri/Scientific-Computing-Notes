# julia code/test.jl
using Test
include("lu.jl"); include("cg.jl"); include("matmul.jl")

@testset "LU" begin
    for A in ([0 2 1; 1 0 3; 4 1 2], [sin(i * j) + (i == j) for i in 1:40, j in 1:40])
        n = size(A, 1)
        F = factor_lu(A)
        L, U = UnitLowerTriangular(F.packed), UpperTriangular(F.packed)
        PA = float(copy(A))
        for (k, p) in enumerate(F.swaps)
            PA[[k, p], :] = PA[[p, k], :]
        end
        @test L * U ≈ PA
        @test maximum(abs, L) <= 1
        x = collect(1.0:n)
        b = A * x
        saved = copy(b)
        @test solve(F, b) ≈ x
        @test b == saved
        @test F.packed ≈ lu(A).factors
    end
    @test factor_lu(zeros(2, 2)).singular
    @test_throws ErrorException solve(factor_lu(zeros(2, 2)), [1, 2])
    @test_throws DimensionMismatch solve(factor_lu([2 1; 1 3]), [1])
    @test_throws DimensionMismatch factor_lu(zeros(2, 3))
    W = [i == j || j == 8 ? 1 : i > j ? -1 : 0 for i in 1:8, j in 1:8]   # Wilkinson
    @test factor_lu(W).swaps == 1:8
    @test factor_lu(W).packed[8, 8] == 2^7
end

@testset "CG" begin
    n = 80
    exact = [i * (n + 1 - i) / 2 for i in 1:n]
    s = cg(poisson, ones(n))
    @test s.status == :converged
    @test s.x ≈ exact
    T = SymTridiagonal(fill(2, n), fill(-1, n - 1))
    @test cg(v -> T * v, ones(n)).x ≈ exact
    @test cg(poisson, ones(n); maxiter = 0).status == :iteration_limit
    @test cg(v -> -v, ones(n)).status == :breakdown
    @test cg(poisson, zeros(n)).status == :converged
    @test_throws DimensionMismatch cg(poisson, ones(n); x = [0.0])
end

@testset "Matrix products" begin
    A, B = [i - j for i in 1:3, j in 1:5], [i + j for i in 1:5, j in 1:7]
    for product! in (matmul!, matmul_columns!, (C, A, B) -> matmul_blocked!(C, A, B; block = 3))
        @test product!(zeros(3, 7), A, B) == A * B
        @test_throws DimensionMismatch product!(zeros(3, 6), A, B)
    end
    S = ones(3, 3)
    @test_throws ArgumentError matmul!(S, S, S)
    @test_throws ArgumentError matmul_blocked!(zeros(3, 7), A, B; block = 0)
end

# Every listing in the book starts with "# code/file.jl" and is copied from that file.
@testset "Listings match the code" begin
    book = joinpath(@__DIR__, "..", "book")
    for page in filter(endswith(".md"), readdir(book; join = true))
        for m in eachmatch(r"^```julia\n(.*?)^```"ms, read(page, String))
            file, body = match(r"\A# code/(\S+)\n(.*)\z"s, m[1]).captures
            for part in split(strip(body), r"\n\n+")
                @test occursin(part, read(joinpath(@__DIR__, file), String))
            end
        end
    end
end
