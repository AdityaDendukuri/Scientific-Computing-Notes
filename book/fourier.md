---
title: 'Fourier Analysis'
---

A periodic vector can be described by the amplitude of each oscillation it contains. The discrete Fourier transform changes basis from sampled values to those amplitudes, simplifying shifts and circular convolution. Factoring the transform recursively produces the fast Fourier transform, and multiplying each frequency by $ik$ yields a spectrally accurate differentiation algorithm for smooth periodic functions.

# The Discrete Fourier Transform

We consider discrete signals defined on a uniform periodic grid of $n$ points. The Discrete Fourier Transform (DFT) expands a vector in the orthonormal basis of discrete complex exponentials.

::: {#def-periodic-grid-signal name="Periodic Grid Signal"}
Let $t_j = 2\pi j/n$ for $j = 0, \dots, n-1$ be grid points in one period. A vector $\bx \in \fC^n$ stores samples $x_j = f(t_j)$, extended periodically by $x_{j+n} = x_j$. The grid coordinates satisfy $t_{j+n} = t_j + 2\pi$, so it is the sampled values that repeat.
:::

For integer frequency $k$, the vector with entries $e^{2\pi i jk/n}$ samples one complex oscillation. Taking Hermitian inner products with these vectors extracts their amplitudes; the minus sign in the forward transform comes from conjugating the basis vectors.

::: {#def-dft-matrix name="DFT Matrix"}
Let $\omega_n = e^{-2\pi i / n}$ denote the primitive $n$-th root of unity. The Discrete Fourier Transform matrix $\bF \in \fC^{n \times n}$ has entries
$$
F_{jk} = \frac{1}{\sqrt{n}} \omega_n^{jk} = \frac{1}{\sqrt{n}} e^{-2\pi i jk / n}, \qquad 0 \leq j, k \leq n-1.
$$
The forward transform maps a spatial signal $\bx \in \fC^n$ to its frequency representation $\hat{\bx} = \bF\bx$.
:::

::: example
For $n = 4$, the primitive fourth root of unity is $\omega_4 = e^{-i\pi/2} = -i$, and the normalized $4 \times 4$ DFT matrix is
$$
\bF_4 = \frac{1}{2}
    \begin{pmatrix}
        1 & 1 & 1 & 1 \\
        1 & -i & -1 & i \\
        1 & -1 & 1 & -1 \\
        1 & i & -1 & -i
    \end{pmatrix}.
$$
Sampling $f(t) = \cos t$ on $t_j = j\pi/2$ ($j = 0, 1, 2, 3$) gives $\bx = (1, 0, -1, 0)^T$. Multiplying yields $\hat{\bx} = \bF_4 \bx = (0, 1, 0, 1)^T$: all energy concentrates in frequencies $k = 1$ and $k = 3 \equiv -1 \pmod 4$ (matching $\cos t = \frac{1}{2}(e^{it} + e^{-it})$), and $\|\hat{\bx}\|_2^2 = 2 = \|\bx\|_2^2$.
:::

::: {#lem-dft-unitarity name="Unitarity of the DFT Matrix"}
The normalized DFT matrix $\bF$ from @def-dft-matrix is unitary:
$$
\bF^* \bF = \bF \bF^* = \bI_n.
$$
Consequently, the inverse transform is the conjugate transpose: $\bF^{-1} = \bF^*$.
:::

::: proof
Using $(\bF^*)_{jk} = \overline{F_{kj}} = \frac{1}{\sqrt{n}}\omega_n^{-jk}$,
$$
(\bF^* \bF)_{j\ell} = \frac{1}{n} \sum_{k=0}^{n-1} \left(\omega_n^{\ell - j}\right)^k.
$$
For $j = \ell$, this equals $1$. For $j \neq \ell$, $r = \omega_n^{\ell - j}$ satisfies $r \neq 1$ (since $1 \leq |\ell - j| \leq n - 1$) and $r^n = 1$, so $\sum_{k=0}^{n-1} r^k = (1 - r^n)/(1 - r) = 0$. Thus $\bF^* \bF = \bI_n$; since $\bF$ is square, $\bF^{-1} = \bF^*$ and $\bF \bF^* = \bI_n$.
:::

::: {.exercise .check name="Unitary coordinates on $n = 4$"}
Using $\bF_4$ from the opening example, verify directly that columns $0$ and $2$ are orthogonal and that $\bF_4^* \bF_4 = \bI_4$. Compute $\hat{\by} = \bF_4 \by$ and recover $\bF_4^* \hat{\by}$ for the sampled sine vector $\by = (0, 1, 0, -1)^T$.
:::

Recall from @def-hermitian-unitary that $\fC^n$ carries the Hermitian inner product $\langle \bx, \by \rangle = \bx^* \by = \sum_{j=0}^{n-1} \overline{x_j} y_j$ and induced Euclidean norm $\|\bx\|_2 = \sqrt{\bx^* \bx}$. Because $\bF$ is unitary by @lem-dft-unitarity, it preserves both quantities.

::: {#thm-dft-parseval name="Parseval’s Identity and Isometry"}
The Discrete Fourier Transform is an isometry on $\fC^n$ with respect to the Euclidean norm:
$$
\|\bF\bx\|_2 = \|\bx\|_2 \qquad \text{for all } \bx \in \fC^n.
$$
The Hermitian inner product is likewise preserved: $\langle \bF\bx, \bF\by \rangle = \langle \bx, \by \rangle$ for all $\bx, \by \in \fC^n$.
:::

::: proof
By @lem-dft-unitarity, $\bF^* \bF = \bI_n$, so for all $\bx, \by \in \fC^n$,
$$
\langle \bF\bx, \bF\by \rangle = (\bF\bx)^*(\bF\by) = \bx^* \bF^* \bF \by = \bx^* \by = \langle \bx, \by \rangle.
$$
Taking $\by = \bx$ and square roots gives $\|\bF\bx\|_2 = \|\bx\|_2$.
:::

::: {.exercise .check name="Parseval check and unnormalized scaling"}
Verify @thm-dft-parseval directly for $\bx = (1, 2, -1, 0)^T$ using $\bF_4$. Then derive the scaling factor that relates $\langle \hat{\bx}, \hat{\by} \rangle$ to $\langle \bx, \by \rangle$ when the unnormalized transform $\hat{\bx} = \sqrt{n}\,\bF\bx$ is used instead.
:::

::: {#def-frequency-bins name="Frequency Bins and Nyquist Limit"}
For a signal sampled on $n$ points with uniform spacing $h = 2\pi / n$, integer frequency index $k$ corresponds to the continuous Fourier mode $e^{ikt}$. The distinct resolvable frequencies are ordered as
$$
0, 1, 2, \dots, \lfloor n/2 \rfloor, -\lfloor (n-1)/2 \rfloor, \dots, -1.
$$
The maximum resolvable frequency is the Nyquist frequency $k_{\text{Nyq}} = \lfloor n/2 \rfloor$. Any continuous mode with frequency $|k| > k_{\text{Nyq}}$ aliases to a lower grid frequency satisfying $k' \equiv k \pmod n$.
:::

::: {.exercise .check name="Aliasing on a four-point grid"}
On the $n = 4$ periodic grid $t_j = j\pi/2$, write out the sampled vectors $(e^{ikt_j})_{j=0}^3$ for frequencies $k = 0, 1, 2, 5$ and observe that $k = 1$ and $k = 5$ produce identical vectors. More generally, prove that shifting any integer frequency by a multiple of $n$ leaves its grid samples unchanged, and explain why grid samples alone cannot distinguish aliased frequencies.
:::

::: {.remark name="Normalization convention"}
The function `fft` in the Julia package `FFTW` omits the $1/\sqrt{n}$ factor from the forward transform, defining $\hat{\bx}_{\text{code}} = \sqrt{n}\,\bF\bx$ with entries
$$
(\hat{\bx}_{\text{code}})_k = \sum_{j=0}^{n-1} x_j \omega_n^{jk}, \qquad k = 0, \dots, n-1,
$$
The corresponding `ifft` divides by $n$, so `ifft(fft(x))` returns $\bx$. Other libraries place these factors differently. Check the round trip before using a transform in a PDE solver.
:::

# Circulant Matrices and the Convolution Theorem

A linear operator that commutes with periodic spatial translation is represented by a circulant matrix. The Discrete Fourier Transform diagonalizes every circulant matrix simultaneously.

::: {#def-circulant-matrix name="Circulant Matrix"}
Let $\bc = (c_0, c_1, \dots, c_{n-1})^T \in \fC^n$. The circulant matrix $\bC = \operatorname{circ}(\bc) \in \fC^{n \times n}$ has entries $C_{jk} = c_{(j - k) \pmod n}$:
$$
\bC = \begin{pmatrix}
        c_0 & c_{n-1} & c_{n-2} & \dots & c_1 \\
        c_1 & c_0 & c_{n-1} & \dots & c_2 \\
        c_2 & c_1 & c_0 & \dots & c_3 \\
        \vdots & \vdots & \vdots & \ddots & \vdots \\
        c_{n-1} & c_{n-2} & c_{n-3} & \dots & c_0
    \end{pmatrix}.
$$
:::

::: {#thm-circulant-diagonalization name="Spectral Diagonalization of Circulant Matrices"}
Every circulant matrix $\bC = \operatorname{circ}(\bc)$ from @def-circulant-matrix is diagonalized by the unitary DFT matrix:
$$
\bC = \bF^* \boldsymbol{\Lambda} \bF,
$$
where $\boldsymbol{\Lambda} = \operatorname{diag}(\lambda_0, \dots, \lambda_{n-1})$ has eigenvalues equal to the unnormalized DFT coefficients of the first column $\bc$:
$$
\lambda_k = \sqrt{n}\,(\bF\bc)_k = \sum_{j=0}^{n-1} c_j \omega_n^{jk}.
$$
:::

::: proof
For $n \geq 2$ ($n = 1$ is trivial), let $\bS \in \fR^{n \times n}$ be the cyclic shift with first column $\be_1$ (0-indexed), so $(\bS\bx)_j = x_{(j - 1) \pmod n}$. Then $\bS^j$ is circulant with first column $\be_j$, so $\bC = \sum_{j=0}^{n-1} c_j \bS^j$.

The $k$-th column $\bv_k$ of $\bF^*$ has entries $(\bv_k)_j = \frac{1}{\sqrt{n}}\omega_n^{-jk}$, giving
$$
(\bS\bv_k)_j = \frac{1}{\sqrt{n}} \omega_n^{-(j - 1)k} = \omega_n^k (\bv_k)_j,
$$
so $\bS\bv_k = \omega_n^k \bv_k$. Applying $\bC = \sum_{j=0}^{n-1} c_j \bS^j$ yields
$$
\bC\bv_k = \left(\sum_{j=0}^{n-1} c_j \omega_n^{jk}\right) \bv_k = \lambda_k \bv_k, \qquad \lambda_k = \sqrt{n}\,(\bF\bc)_k.
$$
Assembling all $n$ columns gives $\bC\bF^* = \bF^*\boldsymbol{\Lambda}$; right-multiplying by $\bF$ (@lem-dft-unitarity) yields $\bC = \bF^*\boldsymbol{\Lambda}\bF$.
:::

::: {.exercise .derive name="Circulant spectral inversion for the periodic Poisson problem"}
Consider the discrete periodic Poisson equation $-\frac{u_{j-1} - 2u_j + u_{j+1}}{h^2} = f_j$ on $n \geq 3$ points with periodic boundary conditions.

1.  Express the coefficient matrix as a circulant matrix $\bC = \operatorname{circ}(\bc)$ and identify the entries of $\bc$.

2.  Compute the eigenvalues $\lambda_k$ of $\bC$ using @thm-circulant-diagonalization, and show that $\lambda_0 = 0$ and $\lambda_k > 0$ for $k = 1, \dots, n - 1$.

3.  Explain why the system is solvable if and only if $\sum_{j=0}^{n-1} f_j = 0$, and formulate an $O(n \log n)$ solver using the FFT below.
:::

::: {#thm-discrete-convolution name="Discrete Convolution Theorem"}
Let $\bc, \bx \in \fC^n$. The circular convolution $\bz = \bc * \bx$ has components
$$
z_j = \sum_{k=0}^{n-1} c_k x_{(j - k) \pmod n} = (\bC\bx)_j, \qquad \bC = \operatorname{circ}(\bc).
$$
Applying the Discrete Fourier Transform converts convolution to entrywise multiplication:
$$
\bF(\bc * \bx) = \sqrt{n}\,(\bF\bc) \odot (\bF\bx),
$$
where $\odot$ denotes the Hadamard (entrywise) vector product.
:::

::: proof
With $\bC = \operatorname{circ}(\bc)$ (@def-circulant-matrix), @thm-circulant-diagonalization and @lem-dft-unitarity give $\bC = \bF^*\boldsymbol{\Lambda}\bF$ with $\lambda_k = \sqrt{n}\,(\bF\bc)_k$ and $\bF\bF^* = \bI_n$, so
$$
\bF(\bc * \bx) = \bF(\bC\bx) = \boldsymbol{\Lambda}(\bF\bx) = \sqrt{n}\,(\bF\bc) \odot (\bF\bx).
$$
:::

::: {.exercise .check name="Circular convolution check and unnormalized form"}
For $\bc = (1, 1, 0, 0)^T$ and $\bx = (1, 0, -1, 0)^T$, compute $\bc * \bx$ directly from the definition and verify that it matches $\bF_4^*\big(2(\bF_4\bc) \odot (\bF_4\bx)\big)$. Then show that for the unnormalized transform $\bW_n = \sqrt{n}\,\bF$, the factor $\sqrt{n}$ disappears: $\bW_n(\bc * \bx) = (\bW_n\bc) \odot (\bW_n\bx)$.
:::

# The Fast Fourier Transform

A general dense real $n \times n$ matrix-vector product costs $2n^2$ real flops; for a complex $n \times n$ DFT matrix (counting $6$ real flops per complex multiply and $2$ real flops per complex addition), direct evaluation of $\bF\bx$ requires $8n^2$ real flops. The Cooley–Tukey Fast Fourier Transform (FFT) factors the DFT matrix into sparse structured factors, reducing the cost to $5n \log_2 n$ real flops [@cooleytukey1965].

::: {#thm-cooley-tukey name="Radix-2 Cooley–Tukey Decomposition"}
Let $n$ be an even integer, let $\bW_m = \sqrt{m}\,\bF_m \in \fC^{m \times m}$ denote the unnormalized $m$-point DFT matrix with entries $(\bW_m)_{jk} = \omega_m^{jk}$, and let $\bx \in \fC^n$. Partition $\bx$ into even-indexed and odd-indexed subvectors $\bx_E, \bx_O \in \fC^{n/2}$ defined by $(\bx_E)_j = x_{2j}$ and $(\bx_O)_j = x_{2j+1}$ for $j = 0, \dots, n/2 - 1$. Then $\hat{\bx} = \bW_n \bx$ satisfies the butterfly identities
$$
\begin{align*}
    \hat{x}_k &= (\hat{\bx}_E)_k + \omega_n^k (\hat{\bx}_O)_k, \\
    \hat{x}_{k + n/2} &= (\hat{\bx}_E)_k - \omega_n^k (\hat{\bx}_O)_k,
\end{align*}
$$
for each $k = 0, 1, \dots, n/2 - 1$, where $\hat{\bx}_E = \bW_{n/2} \bx_E$ and $\hat{\bx}_O = \bW_{n/2} \bx_O$. When $n = 2^p$, applying this reduction recursively requires $5n \log_2 n = O(n \log n)$ real floating-point operations (and dividing the output by $\sqrt{n}$ recovers the unitary transform $\bF\bx$ in $O(n)$ extra flops).
:::

::: proofmap
Split the DFT into even and odd $(n/2)$-point transforms via $\omega_n^2 = \omega_{n/2}$ and $\omega_n^{n/2} = -1$, then telescope the flop recurrence.
:::

::: proof
Splitting the sum into even and odd indices and using $\omega_n^2 = \omega_{n/2}$ gives, for $k = 0, \dots, n/2 - 1$,
$$
\hat{x}_k
    = \sum_{m=0}^{n/2 - 1} x_{2m} \omega_{n/2}^{mk} + \omega_n^k \sum_{m=0}^{n/2 - 1} x_{2m+1} \omega_{n/2}^{mk}
    = (\hat{\bx}_E)_k + \omega_n^k (\hat{\bx}_O)_k.
$$
Replacing $k$ by $k + n/2$ leaves $\omega_{n/2}^{m(k + n/2)} = \omega_{n/2}^{mk}$ unchanged and flips $\omega_n^{k + n/2} = -\omega_n^k$, giving $\hat{x}_{k + n/2} = (\hat{\bx}_E)_k - \omega_n^k (\hat{\bx}_O)_k$. With $\boldsymbol{\Omega}_{n/2} = \operatorname{diag}(1, \omega_n, \dots, \omega_n^{n/2 - 1})$ and $\bP_n \bx = (\bx_E^T, \bx_O^T)^T$,
$$
\bW_n \bx
    = \begin{pmatrix} \bI_{n/2} & \boldsymbol{\Omega}_{n/2} \\ \bI_{n/2} & -\boldsymbol{\Omega}_{n/2} \end{pmatrix}
      \begin{pmatrix} \bW_{n/2} & \bzero \\ \bzero & \bW_{n/2} \end{pmatrix}
      \bP_n \bx.
$$
Each stage performs $n/2$ complex multiplies ($3n$ real flops) for $\boldsymbol{\Omega}_{n/2}\hat{\bx}_O$ and $n$ complex additions/subtractions ($2n$ real flops), totaling $5n$ real flops, with base case $T(1) = 0$:
$$
T(n) = 2 T(n/2) + 5n.
$$
For $n = 2^p$, dividing by $2^p$ gives $T(2^p)/2^p = T(2^{p-1})/2^{p-1} + 5$; telescoping to $T(1) = 0$ yields $T(n) = 5n \log_2 n$. Scaling by $1/\sqrt{n}$ recovers $\bF\bx$ in $2n$ additional real flops.
:::

# Spectral Differentiation

For smooth periodic functions, differentiation in the Fourier domain replaces finite-difference stencils with exact multiplication in frequency.

::: {#def-spectral-diff name="Discrete Fourier Spectral Differentiation"}
Let $t_j = 2\pi j/n$ ($j = 0, \dots, n-1$) be the periodic grid from @def-periodic-grid-signal, and let $\bu \in \fC^n$ store the grid values $u_j = u(t_j)$. Following the frequency ordering of @def-frequency-bins, define the discrete differentiation multiplier vector $\tilde{\mathbf{k}} \in \fZ^n$ by
$$
\tilde{k}_m = \begin{cases}
        m, & 0 \leq m < n/2, \\
        0, & m = n/2 \text{ (when } n \text{ is even)}, \\
        m - n, & n/2 < m \leq n - 1.
    \end{cases}
$$
The *discrete Fourier spectral differentiation matrix* is
$$
\bD_n = \bF^* \operatorname{diag}(i\tilde{\mathbf{k}}) \bF \in \fC^{n \times n},
$$
which maps nodal values $\bu$ to the approximate derivative values $\bD_n \bu$. Setting the Nyquist entry $\tilde{k}_{n/2} = 0$ when $n$ is even ensures that $\bD_n$ is real-valued, so real data $\bu \in \fR^n$ yield a real derivative vector matching the zero grid derivative of the Nyquist cosine mode $\cos(nt/2)$.
:::

::: {#thm-spectral-differentiation name="Spectral Differentiation of Periodic Functions"}
Let $u : \fR \to \fC$ be a continuously differentiable, $2\pi$-periodic function with Fourier series $u(t) = \sum_{k=-\infty}^\infty \hat{u}_k e^{ikt}$. Then the derivative $u'$ has Fourier coefficients
$$
\widehat{(u')}_k = ik \hat{u}_k \qquad \text{for all } k \in \fZ.
$$
Furthermore, if $u$ extends to a $2\pi$-periodic function that is analytic and bounded by $M$ in a strip $\{z \in \fC : |\operatorname{Im}(z)| < d\}$ with $d > 0$, then the discrete spectral derivative $\bD_n \bu$ from @def-spectral-diff converges geometrically to $u'$ at the grid points $t_j = 2\pi j/n$:
$$
\max_{0 \leq j \leq n-1} |u'(t_j) - (\bD_n \bu)_j| = O(n e^{-d n/2}).
$$
:::

::: proofmap
Integrate by parts for $\widehat{(u')}_k$, cancel low modes $|k| < \lceil n/2 \rceil$, and sum the aliased tail using @thm-periodic-trapezoidal-spectral.
:::

::: proof
Integrating by parts over $[0, 2\pi]$ (using $u \in C^1$ and $2\pi$-periodicity to drop the boundary term) gives
$$
\widehat{(u')}_k
    = \frac{1}{2\pi} \int_0^{2\pi} u'(t) e^{-ikt}\,dt
    = \frac{ik}{2\pi} \int_0^{2\pi} u(t) e^{-ikt}\,dt
    = ik \hat{u}_k.
$$

When $u$ is analytic with $|u(z)| \leq M$ on $|\operatorname{Im}(z)| < d$, @thm-periodic-trapezoidal-spectral gives $|\hat{u}_k| \leq M e^{-d|k|}$, so both $u(t) = \sum_k \hat{u}_k e^{ikt}$ and $u'(t) = \sum_k ik \hat{u}_k e^{ikt}$ converge absolutely and uniformly on $\fR$. For each $k \in \fZ$, let $m \equiv k \pmod n$ ($0 \leq m < n$) and $\tilde{k} = \tilde{k}_m$ from @def-spectral-diff. On $t_j = 2\pi j/n$, $\be^{(k)} = (e^{ikt_j})_{j=0}^{n-1}$ is $\sqrt{n}$ times column $m$ of $\bF^*$, so $\bD_n \be^{(k)} = i\tilde{k}\,\be^{(k)}$ and
$$
u'(t_j) - (\bD_n \bu)_j = \sum_{k=-\infty}^\infty i(k - \tilde{k}) \hat{u}_k e^{ikt_j}.
$$
Let $K = \lceil n/2 \rceil$. For $|k| < K$, @def-spectral-diff gives $\tilde{k} = k$; for $|k| \geq K$, $|\tilde{k}| < n/2 \leq K \leq |k|$ gives $|k - \tilde{k}| \leq 2|k|$. Setting $q = e^{-d} \in (0, 1)$ and $k = K + r$,
$$
|u'(t_j) - (\bD_n \bu)_j|
    \leq \sum_{|k| \geq K} 2|k|\,|\hat{u}_k|
    \leq 4M \sum_{k=K}^\infty k q^k
    = 4M q^K \left(\frac{K}{1 - q} + \frac{q}{(1 - q)^2}\right).
$$
Since $n/2 \leq K \leq (n + 1)/2$, we have $q^K \leq e^{-dn/2}$ and $K = O(n)$, yielding $\max_j |u'(t_j) - (\bD_n \bu)_j| = O(n e^{-dn/2})$.
:::

# Further Exercises

::: {.exercise .derive name="Fast linear convolution via zero padding"}
Let $\bx \in \fR^p$ and $\by \in \fR^q$ be two discrete sequences, whose linear convolution has length $m = p + q - 1$.

1.  Explain how zero-padding $\bx$ and $\by$ to length $N \geq p + q - 1$ prevents periodic wraparound in circular convolution (@thm-discrete-convolution).

2.  Compare the arithmetic operation count of direct linear convolution ($2pq$ real flops) against FFT-based circular convolution ($O(N \log N)$ flops from @thm-cooley-tukey).

3.  For $p = q = 10^5$, estimate the speedup obtained by the FFT algorithm.
:::

::: {.exercise .explore name="Cooley–Tukey butterfly and bit-reversal permutation"}
Consider the radix-2 FFT algorithm (@thm-cooley-tukey) with $n = 8$.

1.  Write the indices $0, 1, \dots, 7$ in 3-bit binary notation ($b_2 b_1 b_0$).

2.  Reverse the bits ($b_0 b_1 b_2$) to construct the bit-reversal permutation vector $\mathbf{p}$.

3.  Show that permuting the input by $\mathbf{p}$ allows the recursive Cooley–Tukey butterflies to be evaluated in place without allocating auxiliary arrays.
:::

::: {#exr-fourier-exercises .compute name="Spectral differentiation and the Gibbs phenomenon"}
Implement the Fourier spectral differentiation matrix $\bD_n$ from @def-spectral-diff for $n = 16, 32, 64$ points on $[0, 2\pi)$.

1.  Apply $\bD_n$ to $u(t) = \sin(t)$ and measure the maximum pointwise error against $\cos(t)$, confirming that the error reaches machine precision for small $n$.

2.  Apply $\bD_n$ to $v(t) = \frac{1}{2 + \cos(t)}$. Estimate the strip half-width $d > 0$ from @thm-spectral-differentiation and confirm geometric convergence.

3.  Apply $\bD_n$ to $w(t) = t$ on $[0, 2\pi)$. Identify the jump discontinuity in its periodic extension, plot the derivative error near and away from that jump, and explain why the geometric convergence theorem no longer applies.
:::

::: reading
The Cooley–Tukey paper is short and still worth reading as an example of how reorganizing a calculation changes its cost [@cooleytukey1965]. Trefethen’s approximation text gives a gentle route from polynomial approximation to spectral accuracy [@trefethen2013].
:::
