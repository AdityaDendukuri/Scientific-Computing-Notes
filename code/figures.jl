# julia code/figures.jl     redraws book/figures (needs gnuplot)
include("cg.jl"); include("matmul.jl")
const figures = joinpath(@__DIR__, "..", "book", "figures")

function draw(name, columns, commands)
    data = join((join(row, " ") for row in zip(columns...)), "\n")
    for (terminal, ext) in (("pngcairo size 1000,620 font 'Helvetica,14'", "png"),
                            ("pdfcairo size 6.5in,4in font 'Helvetica,11'", "pdf"))
        open(`gnuplot`, "w") do io
            println(io, "\$data << END\n$data\nEND\nset terminal $terminal")
            println(io, "set output '$(joinpath(figures, "$name.$ext"))'")
            println(io, "set border 3; set tics nomirror; set grid lc rgb '#e0e0e0'\n$commands")
        end
    end
end

function matmul_times(n)
    A = [sin(0.17i + 0.23j) for i in 1:n, j in 1:n]
    B = [cos(0.11i - 0.13j) for i in 1:n, j in 1:n]
    C, reference = zeros(n, n), A * B
    check() = maximum(abs, C - reference) <= 1e-11 * n || error("wrong product")
    return [median_time(() -> product!(C, A, B), check)
            for product! in (matmul!, matmul_columns!, matmul_blocked!)]
end

sizes = [32, 64, 128, 256, 384]
times = reduce(hcat, matmul_times.(sizes))
println("Julia $VERSION, $(Sys.cpu_info()[1].model), $(Threads.nthreads()) thread")
for (n, t) in zip(sizes, eachcol(times))
    println(n, "  ", join(round.(t; sigdigits = 3), "  "))
end
draw("matmul", (sizes, eachrow(times)...), """
set logscale xy; set key top left; set format y '10^{%L}'; set xtics (32,64,128,256,384)
set xlabel 'matrix order n'; set ylabel 'median seconds (7 runs)'
plot \$data using 1:2 with linespoints lw 2 pt 7 lc rgb '#9d2235' title 'i, j, k', \\
     '' using 1:3 with linespoints lw 2 pt 7 lc rgb '#003660' title 'j, k, i (columns)', \\
     '' using 1:4 with linespoints lw 2 pt 7 lc rgb '#4f2d7f' title 'blocked, 32'""")

history = cg(poisson, ones(80)).history
println("CG: $(length(history) - 1) steps, final residual $(history[end])")
kept = findall(>(0), history)
draw("cg", (kept .- 1, history[kept]), """
set logscale y; set format y '10^{%L}'; unset key
set xlabel 'iteration'; set ylabel 'Euclidean norm of b - Ax'
plot \$data using 1:2 with linespoints lw 2 pt 7 lc rgb '#003660'""")
