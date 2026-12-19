---
title: 'Mathematical Notation and Proof Techniques'
---

This section establishes the logical, set-theoretic, and matrix notation used throughout these notes, together with the standard proof structures.

# Logic and Set Notation

::: {#def-quantifiers name="Logical Quantifiers"}
- **Universal ($\forall$):** “For all.”

- **Existential ($\exists$):** “There exists.”

- **Example:** “$\forall \varepsilon > 0,\;\exists \delta > 0$” reads as “for every positive $\varepsilon$ there is a positive $\delta$.”
:::

::: {.exercise .explore}
Compare “for every real $x$ there exists a real $y$ with $y>x$” with “there exists a real $y$ such that $y>x$ for every real $x$.” Which statement is true? Explain why reversing the quantifiers changes the assertion. In an error estimate, what changes if its constant is allowed to depend on the problem size?
:::

::: {#def-implication name="Logical Connectives, Implication, and Equivalence"}
- **Connectives:** $\neg P$ (“not $P$”), $P \wedge Q$ (“$P$ and $Q$”), and $P \vee Q$ (“$P$ or $Q$”).

- **Implication ($P \Rightarrow Q$):** $P$ implies $Q$.

- **Equivalence ($P \Leftrightarrow Q$):** $P$ if and only if $Q$ (iff).

- **Contrapositive:** $\neg Q \Rightarrow \neg P$. Logically equivalent to $P \Rightarrow Q$.
:::

::: {.exercise .explore}
For a square matrix, compare the statements “if $\bA$ is invertible, then $\bA\bx=\bb$ has a solution” and “if $\bA\bx=\bb$ has a solution, then $\bA$ is invertible.” Give a counterexample to the second statement for one right-hand side. How must the solvability statement be strengthened to become equivalent to invertibility?
:::

::: {#def-set-notation name="Set Notation"}
- $x \in S$: $x$ is an element of $S$.

- $S \subseteq T$: $S$ is a subset of $T$.

- $S \cup T$ (union), $S \cap T$ (intersection), and $S \setminus T$ (set difference).

- $\{x \in S : P(x)\}$: Set-builder notation.

- **Number Sets:** $\mathbb{N}_0 = \{0, 1, 2, \dots\}$ (nonnegative integers), $\fZ$ (integers), $\fR$ (reals), $\fC$ (complex numbers), $\fR^n$ and $\fC^n$ (real and complex $n$-vectors), $\fR^{m \times n}$ and $\fC^{m \times n}$ (real and complex $m \times n$ matrices).
:::

::: {.exercise .check}
1.  Write “every invertible matrix has a nonzero determinant” using quantifiers and implication.

2.  State the contrapositive of: “if $\bA$ is invertible, then $\bA\bx = \bzero \Rightarrow \bx = \bzero$.”

3.  Let $S = \{1, 2, 3, 4\}$ and $T = \{3, 4, 5, 6\}$. Compute $S \cup T, S \cap T, S \setminus T$.
:::

# Proof Techniques

::: {#def-direct-proof name="Direct Proof"}
Assume $P$ is true and derive $Q$ through a chain of valid logical steps.
:::

::: {#def-proof-contradiction name="Proof by Contradiction"}
Assume $\neg P$ and derive a logical contradiction ($R \wedge \neg R$). Proves $P$ must hold.
:::

::: {#def-proof-induction name="Proof by Induction"}
To prove $P(n)$ holds for all integers $n \geq n_0$:

1.  **Base case:** Verify $P(n_0)$ directly.

2.  **Inductive step:** Assume $P(k)$ holds for an arbitrary integer $k \geq n_0$, and prove $P(k+1)$.
:::

::: {.remark name="Proof and numerical evidence"}
A proof establishes a claim for every input satisfying its hypotheses. A finite experiment can test an implementation or expose a counterexample, but agreement on a sample does not prove a universal claim. In an error bound, state the norm, the limiting parameter, and which quantities the constant may depend on.
:::

::: {.exercise .derive}
1.  Prove: if $\bA$ and $\bB$ are symmetric, then $\bA + \bB$ is symmetric.

2.  Prove by contradiction: if $\bA\bx = \bzero \Rightarrow \bx = \bzero$, then $\bA$ has no zero eigenvalue.

3.  By induction (@def-proof-induction), prove $\sum_{k=1}^{n} k = \frac{n(n+1)}{2}$ for all integers $n \geq 1$.
:::

# Notation Conventions

::: {.remark name="Scalars, vectors, and matrices"}
- **Scalars:** Lowercase italic ($a, b, x$).

- **Vectors:** Lowercase bold ($\bx, \by, \ba$). Default is a column vector. Special vectors include $\be_i$ ($i$th standard basis vector) and $\mathbf{1}$ (all-ones vector).

- **Matrices:** Uppercase bold ($\bA, \bB, \bQ$).

- **Indexing:** Usually begins at one, as in Julia. The Fourier sections explicitly begin at zero. Here $x_i$ denotes a vector entry and $a_{ij}$ (or $A_{ij}$) denotes the $(i,j)$ matrix entry.
:::

::: {.remark name="Matrix operations and subspaces"}
- $\bA^T$: Transpose. $\bA^*$ denotes the conjugate transpose, which agrees with $\bA^T$ for real matrices.

- $\bA^{-1}$: Matrix inverse (square, nonsingular matrices); $\bA^{-T} = (\bA^{-1})^T$.

- $\bA^\dagger$: Moore–Penrose pseudoinverse (defined for any rectangular matrix).

- $\bA^k$: $k$-th power for square $\bA$, with $\bA^0 = \bI$.

- $\ker(\bA)$ and $\mathcal{R}(\bA)$: Nullspace (kernel) and column space (range) of $\bA$.

- $\operatorname{tr}(\bA)$: Trace $\sum_{i=1}^n A_{ii}$ of a square matrix; $\operatorname{diag}(d_1,\dots,d_n)$: diagonal matrix with entries $d_1,\dots,d_n$.
:::

::: {.remark name="Sums and products"}
$$
\sum_{i=1}^{n} a_i = a_1 + \dots + a_n, \qquad
  \prod_{i=1}^{n} a_i = a_1 \dots a_n.
$$
:::

::: {.remark name="Functions"}
- $f : \fR^n \to \fR^m$: Maps $n$-vectors to $m$-vectors.

- $f \circ g$: Function composition $(f \circ g)(\bx) = f(g(\bx))$.
:::

::: {.remark name="Asymptotic notation"}
Scaling of algorithms is described using Big-O notation ($O(n^2), O(n^3)$); see [Cost Models and Sparse Storage](complexity.md) for precise definitions.
:::
