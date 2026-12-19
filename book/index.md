---
title: 'Scientific Computing'
number-sections: false
---

[Preface](preface.md) · [PDF](https://github.com/AdityaDendukuri/Scientific-Computing-Notes/raw/main/main.pdf)

# Fundamentals

We begin with coordinates and linear maps, then introduce lengths, projections, and norms. These measurements let us state how large an error is and how much a matrix can amplify it. Floating-point arithmetic and operation counts complete the basic tools needed to compare numerical algorithms.

1. [Vectors, Coordinates, and Linear Maps](vectors-and-matrices.md)
2. [Inner Products, Geometry, and Norms](inner-products-and-norms.md)
3. [Matrix Norms and Condition Numbers](matrix-norms.md)
4. [Floating Point Arithmetic](floating-point.md)
5. [Quantifying Approximation Error](error-analysis.md)
6. [Cost Models and Sparse Storage](complexity.md)
7. [From Formulas to Efficient Code](performance.md)

# Direct Methods for Linear Systems

A linear system may have one solution, many solutions, or none. We first determine which case occurs and how perturbations change a solution. Elimination then constructs triangular factors that can be reused for different right-hand sides. Symmetry, positive definiteness, and a small number of nonzero entries can reduce the work.

8. [Linearity and Fundamental Subspaces](linear-systems.md)
9. [Conditioning and Numerical Stability](stability.md)
10. [LU Factorization](lu.md)
11. [Symmetric Positive Definite Matrices](positive-definite.md)
12. [Factorization Updates](structured-solvers.md)

# Orthogonality and Least Squares

Orthogonal transformations preserve Euclidean lengths. We use them to construct bases and to solve systems whose equations cannot all be satisfied. The connection is projection: a least-squares fit is the point in a column space closest to the data.

13. [Orthogonal Transformations and the QR Factorization](orthogonal.md)
14. [Linear Least Squares](least-squares.md)

# Eigenvalues and the SVD

We study directions and subspaces on which a matrix acts simply. Eigenvectors describe invariant directions of a square matrix. Singular vectors describe stretching by a rectangular matrix. These decompositions explain sensitivity and approximation, and they suggest algorithms that compute either an entire decomposition or a few selected components.

15. [Eigenvalues, Invariant Subspaces, and Their Sensitivity](eigenvalues.md)
16. [Vector Iterations and the QR Algorithm](eigen-algorithms.md)
17. [The Singular Value Decomposition](svd.md)
18. [Krylov Subspaces and the Arnoldi Process](arnoldi.md)
19. [The Lanczos Algorithm](lanczos.md)

# Interpolation and Integration

Function values are often available only at a finite set of points. We construct polynomial and piecewise-cubic interpolants from those values and ask how node placement controls the error. Integrating an interpolant produces a quadrature rule, and trigonometric interpolation leads to Fourier transforms and fast calculations on periodic grids.

20. [Polynomial and Spline Interpolation](interpolation.md)
21. [Numerical Quadrature](quadrature.md)
22. [Fourier Analysis](fourier.md)

# Sparse Systems and Iterative Methods

A discretized differential equation can have millions of unknowns but only a few nonzero matrix entries per row. We construct such a system from the Poisson equation and solve it by successive corrections. The methods differ in how they choose a correction and in which parts of the error they reduce.

23. [Linear Operators and the Poisson Equation](operators.md)
24. [Iterative Methods for Linear Systems](iterative.md)
25. [Jacobi, Gauss–Seidel, and SOR Methods](jacobi.md)
26. [The Conjugate Gradient Method](conjugate-gradient.md)
27. [The Generalized Minimal Residual (GMRES) Method](gmres.md)
28. [Multigrid Methods](multigrid.md)
29. [Randomized Methods in Linear Algebra](randomized.md)

# Ordinary Differential Equations

A differential equation specifies a rate of change rather than a finite update. We replace it by steps in time, estimate how the errors accumulate, and determine which step sizes preserve decay. The final construction concerns Hamiltonian equations, where preserving the geometry of the motion is also useful.

30. [Numerical Methods for Ordinary Differential Equations](ode-methods.md)

# Applications

The decompositions and error estimates developed earlier now enter calculations with data, graphs, and evolving states. Each application introduces the meaning of its matrix before using its algebraic structure. The later sections on stochastic dynamics and observed evolution operators require the earlier material on spectra, least squares, and matrix exponentials.

31. [Principal Component Analysis (PCA)](pca.md)
32. [Spectral Graph Theory, Diffusion Maps, and Graph Laplacians](graphs.md)
33. [Matrix Exponentials and Krylov Subspace Actions](matrix-exponential.md)
34. [Markov Chains, Continuous Generators, and the CME](markov.md)
35. [Koopman Theory, EDMD, and Continuous Generators](koopman.md)

# Appendix: Notation

These sections collect the notation, proof conventions, and definitions used in the text. They can be consulted when a symbol or a term is unfamiliar.

36. [Mathematical Notation and Proof Techniques](math-notation.md)
37. [Mathematical and Computational Glossary](concept-glossary.md)
