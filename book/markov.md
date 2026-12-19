---
title: 'Markov Chains, Continuous Generators, and the CME'
---

A finite random system has a probability of occupying each possible state. A Markov model specifies how these probabilities change using only the current state. We first use a matrix of transition probabilities for a discrete step, then a matrix of transition rates for continuous time.

The matrix conventions matter: throughout this section, probabilities are column vectors, so column $j$ describes transitions out of state $j$. We derive conservation and positivity, then assemble reaction models and examine the error introduced by retaining only a finite set of states.

# Discrete-Time Markov Chains

::: {#def-probability-vector name="Probability Vector"}
A vector $\bx\in\fR^n$ is a probability vector if
$$
x_i\geq 0,\qquad \sum_{i=1}^n x_i=1.
$$
The entry $x_i$ represents the probability of occupying state $i$.
:::

::: {#def-column-stochastic name="Column-Stochastic Matrix"}
A matrix $\bP \in \fR^{n \times n}$ is column-stochastic if:

1.  $P_{ij} \geq 0$ for all $i,j$.

2.  $\sum_{i=1}^n P_{ij} = 1$ for each column $j$.
:::

::: example
For two states, take $\bP=\begin{pmatrix}0.8&0.1\\0.2&0.9\end{pmatrix}$. Starting in state one gives distribution $(0.8,0.2)^T$ after one step. Starting from probabilities $(0.6,0.4)^T$ gives a mixture of the two columns, namely $(0.52,0.48)^T$.
:::

::: {.exercise .check}
Compute the second step for each initial distribution. Prove from @def-probability-vector and @def-column-stochastic that multiplying any probability vector by a column-stochastic matrix produces another probability vector. Identify separately where you use nonnegative entries and where you use the column sums.
:::

::: {.remark name="Column-stochastic versus row-stochastic convention"}
Column $j$ of $\bP$ contains the transition probabilities from state $j$ to all destination states $i$, so $P_{ij} = \Pr(j \to i)$ and column probability distributions update by left multiplication: $\bx^{(k+1)} = \bP \bx^{(k)}$. By contrast, the diffusion operator $\bM = \bD^{-1}\bK$ in [Spectral Graph Theory, Diffusion Maps, and Graph Laplacians](graphs.md) (@def-diffusion-operator) is *row-stochastic* ($\bP = \bM^T$). Keep track of this transpose when moving between the two sections.
:::

::: {#thm-stochastic-spectrum name="Spectrum of a Stochastic Matrix"}
If $\bP \in \fR^{n\times n}$ is column-stochastic (@def-column-stochastic), then $\lambda=1$ is an eigenvalue, and every eigenvalue satisfies $|\lambda|\leq 1$.
:::

::: proofmap
Pass to $\bP^T$ via $\mathbf{1}^T\bP = \mathbf{1}^T$, then apply a maximum-entry bound to any eigenpair of $\bP^T$.
:::

::: proof
Since $\mathbf{1}^T\bP=\mathbf{1}^T$, $\bP^T\mathbf{1}=\mathbf{1}$, so $1$ is an eigenvalue of $\bP^T$ and hence of $\bP$ (as $\det(\bP^T-z\bI)=\det(\bP-z\bI)$). For any eigenpair $(\lambda,\bv)$ of $\bP^T$ ($\bv\in\fC^n\setminus\{\bzero\}$), choose $j$ with $|v_j|=\max_i|v_i|>0$. Using $P_{ij}\geq 0$ and $\sum_{i=1}^n P_{ij}=1$,
$$
|\lambda||v_j|
    = \left|\sum_{i=1}^n P_{ij}v_i\right|
    \leq \sum_{i=1}^n P_{ij}|v_i|
    \leq |v_j|\sum_{i=1}^n P_{ij}
    = |v_j|.
$$
Dividing by $|v_j|>0$ yields $|\lambda|\leq 1$ for every eigenvalue of $\bP^T$, hence of $\bP$.
:::

::: {#def-stationary-distribution name="Stationary Distribution"}
A probability vector $\boldsymbol{\pi}$ is stationary for $\bP$ if $\bP \boldsymbol{\pi} = \boldsymbol{\pi}$. It is a right eigenvector of $\bP$ associated with $\lambda=1$, normalized so that $\mathbf{1}^T\boldsymbol{\pi}=1$.
:::

::: {.exercise .explore}
The matrix $\begin{pmatrix}0&1\\1&0\end{pmatrix}$ moves deterministically between two states. Find a stationary distribution (@def-stationary-distribution), then start from $\be_1$ and show that the distributions do not converge. A stationary distribution can exist without attracting every initial distribution. Which hypothesis of @thm-pf-chains below rules out this example?
:::

::: {#thm-pf-chains name="Perron–Frobenius for Markov Chains"}
If a column-stochastic matrix $\bP$ is primitive—meaning $\bP^k > 0$ entrywise for some integer $k \geq 1$ (equivalently, $\bP$ is both irreducible, so every state is reachable from every other in finitely many steps, and aperiodic)—then:

1.  $\lambda_1 = 1$ is an algebraically and geometrically simple eigenvalue.

2.  $|\lambda_i| < 1$ for all other eigenvalues $\lambda_i \neq 1$.

3.  There is a unique stationary distribution $\boldsymbol{\pi}$, and it is strictly positive in every entry.

4.  For any initial probability vector $\bx^{(0)}$, $\lim_{k\to\infty} \bP^k \bx^{(0)} = \boldsymbol{\pi}$.

(The proof uses the general Perron–Frobenius theorem for nonnegative matrices and is omitted here; see @meyer2000 or @hornjohnson2012.)
:::

::: {#def-spectral-gap name="Spectral Gap and Mixing Time"}
For a primitive chain (@thm-pf-chains) with eigenvalues ordered as $1 = \lambda_1 > |\lambda_2| \geq \dots \geq |\lambda_n|$, the spectral gap is
$$
\delta = 1 - |\lambda_2|.
$$
For a diagonalizable matrix, the error $\|\bx^{(k)} - \boldsymbol{\pi}\|_2$ decays asymptotically as $O(|\lambda_2|^k) = O((1-\delta)^k)$. Using the small-gap approximation $-\ln(1-\delta) \approx \delta$ and omitting the eigenvector-conditioning prefactor gives the asymptotic heuristic for the number of steps $k_\varepsilon$ to reach error tolerance $\varepsilon$:
$$
k_\varepsilon \approx \frac{\ln(1/\varepsilon)}{\delta}.
$$
:::

::: {.exercise .compute name="Discrete spectrum and mixing"}
Under the column-stochastic convention, let $\bP=\begin{pmatrix}0.8&0.1\\0.2&0.9\end{pmatrix}$. Find its stationary distribution $\boldsymbol{\pi}$, its second eigenvalue, and the spectral gap $\delta$ (@def-spectral-gap). Starting from $\bx^{(0)}=\be_1$, derive the exact formula for $\|\bP^k\bx^{(0)}-\boldsymbol{\pi}\|_2$. Compare the first $k$ for which this error is at most $10^{-3}$ with the estimate $\ln(10^3)/\delta$, and explain why the latter is only an asymptotic rule.
:::

::: {#def-detailed-balance name="Detailed Balance (Reversibility)"}
A Markov chain satisfies detailed balance with respect to a stationary distribution $\boldsymbol{\pi}$ if
$$
P_{ij} \pi_j = P_{ji} \pi_i \qquad \text{for all } i, j.
$$
A chain satisfying detailed balance is reversible.
:::

::: {#thm-reversible-real-spectrum name="Real Spectrum of Reversible Chains"}
Let $\bP$ satisfy detailed balance (@def-detailed-balance) with stationary distribution $\boldsymbol{\pi} > \bzero$. Define $\bD_{\boldsymbol{\pi}} = \operatorname{diag}(\boldsymbol{\pi})$. Then the matrix
$$
\bS = \bD_{\boldsymbol{\pi}}^{-1/2} \bP \bD_{\boldsymbol{\pi}}^{1/2}
$$
is symmetric. Consequently, all eigenvalues of $\bP$ are real, and $\bP$ has an orthogonal basis of eigenvectors in the inner product weighted by $\bD_{\boldsymbol{\pi}}^{-1}$.
:::

::: proof
Since $\boldsymbol{\pi} > \bzero$, $\bD_{\boldsymbol{\pi}}^{\pm 1/2}$ exist, and detailed balance ($P_{ij}\pi_j = P_{ji}\pi_i$) gives
$$
S_{ij} = \pi_i^{-1/2}P_{ij}\pi_j^{1/2}
    = \frac{P_{ij}\pi_j}{\sqrt{\pi_i\pi_j}}
    = \frac{P_{ji}\pi_i}{\sqrt{\pi_i\pi_j}}
    = S_{ji}.
$$
Thus $\bS$ is real symmetric with a real orthonormal eigenbasis $\bq_1,\dots,\bq_n$ and real eigenvalues $\lambda_1,\dots,\lambda_n$. Setting $\bv_i = \bD_{\boldsymbol{\pi}}^{1/2}\bq_i$ yields a basis satisfying $\bP\bv_i = \bD_{\boldsymbol{\pi}}^{1/2}\bS\bq_i = \lambda_i\bv_i$ and
$$
\bv_i^T\bD_{\boldsymbol{\pi}}^{-1}\bv_j
    = \bq_i^T\bD_{\boldsymbol{\pi}}^{1/2}\bD_{\boldsymbol{\pi}}^{-1}\bD_{\boldsymbol{\pi}}^{1/2}\bq_j
    = \bq_i^T\bq_j = \delta_{ij}.
$$
:::

# Continuous-Time Markov Chains and the CME

A rate differs from a probability. If the transition rate from $j$ to $i$ is $A_{ij}$, then over a small time $\Delta t$ the corresponding transition probability is $A_{ij}\Delta t+o(\Delta t)$. The probability of remaining in $j$ is one minus the total exit rate times $\Delta t$, to first order. Thus the transition matrix has expansion $\bI+\Delta t\bA+o(\Delta t)$, which explains the signs and column sums of a generator.

::: {.exercise .check}
For two states with rates $1\to2$ equal to $a>0$ and $2\to1$ equal to $b>0$, write the generator and derive both equations for $p_1'$ and $p_2'$. Show that $p_1+p_2$ remains constant and find the stationary probabilities. Check the units of each matrix entry.
:::

::: {#def-ctmc-generator name="Continuous-Time Infinitesimal Generator"}
A continuous-time Markov jump process on a discrete state space evolves according to
$$
\frac{d}{dt}\bp(t) = \bA \bp(t),
$$
where $\bp(t)$ is the probability distribution vector and $\bA$ is an infinitesimal generator matrix satisfying:

1.  $A_{ij} \geq 0$ for all $i \neq j$ (transition rates between distinct states are nonnegative).

2.  $\sum_{i} A_{ij} = 0$ for every column $j$ (column sums vanish).

3.  $A_{jj} = -\sum_{i \neq j} A_{ij} \leq 0$ (diagonal entries equal the negative total exit rate from state $j$).

If condition (2) is relaxed to $\sum_i A_{ij} \leq 0$ for all $j$ (while keeping $A_{ij} \geq 0$ for $i\neq j$ and $A_{jj}\leq 0$), $\bA$ is called a **subgenerator**.
:::

::: {#prp-uniformization name="Uniformization of a Finite Generator"}
Let $\bA \in \fR^{n\times n}$ be a **finite** generator (or subgenerator) as in @def-ctmc-generator, so that the maximum exit rate $\gamma_{\min} = \max_{1\leq j\leq n}(-A_{jj}) < \infty$ is finite. For any scalar $\gamma \geq \gamma_{\min}$ with $\gamma > 0$, define $\bP = \bI + \bA/\gamma$. Then for all $t \geq 0$:
$$
e^{t\bA} = e^{-\gamma t}\sum_{k=0}^{\infty} \frac{(\gamma t)^k}{k!} \bP^k.
$$
Moreover:

1.  If $\bA$ is a generator, then $\bP$ and $e^{t\bA}$ are column-stochastic (entrywise nonnegative with column sums equal to $1$), so $e^{t\bA}$ preserves positivity and total probability mass and satisfies $\|e^{t\bA}\|_1 = 1$.

2.  If $\bA$ is a subgenerator, then $\bP$ and $e^{t\bA}$ are entrywise nonnegative and substochastic ($\mathbf{1}^T e^{t\bA} \leq \mathbf{1}^T$), so $\|e^{t\bA}\|_1 \leq 1$.

(Uniformization requires $\max_j(-A_{jj}) < \infty$; an infinite birth–death generator has unbounded exit rates and cannot be uniformized directly without truncation.)
:::

::: proof
Since $-\gamma t\bI$ and $(\gamma t)\bP$ commute and sum to $t\bA$, @thm-matrix-exponential-properties(1) gives
$$
e^{t\bA} = e^{-\gamma t\bI} e^{\gamma t\bP} = e^{-\gamma t}\sum_{k=0}^{\infty}\frac{(\gamma t)^k}{k!}\bP^k.
$$
Since $P_{ij} = A_{ij}/\gamma \geq 0$ ($i \neq j$) and $P_{jj} = 1 + A_{jj}/\gamma \geq 1 - \gamma_{\min}/\gamma \geq 0$, $\bP \geq \bzero$, hence $\bP^k \geq \bzero$ and $e^{t\bA} \geq \bzero$ for $t \geq 0$.

For a generator ($\mathbf{1}^T\bA = \bzero^T$), $\mathbf{1}^T\bP = \mathbf{1}^T$ implies $\mathbf{1}^T\bP^k = \mathbf{1}^T$, whence $\mathbf{1}^T e^{t\bA} = e^{-\gamma t}\sum_{k=0}^{\infty}\frac{(\gamma t)^k}{k!}\mathbf{1}^T = \mathbf{1}^T$ and $\|e^{t\bA}\|_1 = 1$. For a subgenerator ($\mathbf{1}^T\bA \leq \bzero^T$), $\mathbf{1}^T\bP \leq \mathbf{1}^T$ and $\bP \geq \bzero$ inductively give $\mathbf{1}^T\bP^k \leq \mathbf{1}^T$, whence $\mathbf{1}^T e^{t\bA} \leq \mathbf{1}^T$ and $\|e^{t\bA}\|_1 \leq 1$.
:::

::: {.exercise .check}
For the two-state generator $\bA = \begin{pmatrix}-a & b \\ a & -b\end{pmatrix}$ with $a=2, b=3$, choose $\gamma = 3$ and form $\bP = \bI + \bA/\gamma$ from @prp-uniformization. Compute the first four partial sums of the uniformization series at $t=0.5$, compare with the exact $e^{0.5\bA}$, and verify that every partial sum is entrywise nonnegative.
:::

A reaction model applies the same balance to molecule counts. Each term adds probability arriving from one neighboring count and subtracts probability leaving the current count. We take the propensity of an infeasible reaction to be zero, and terms involving states outside the nonnegative count space to be zero. For an infinite state space, conservation requires a nonexplosive process: only finitely many jumps occur in a finite time almost surely. The infinite-state statements below assume a well-defined conservative process and the summability needed for the displayed equations.

::: {#def-cme name="Chemical Master Equation (CME)"}
Let $\mathbb{N}_0 = \{0, 1, 2, \dots\}$ denote the nonnegative integers. Consider a chemically reacting system with $S$ molecular species and $R$ reaction channels. The discrete state $\bx \in \mathbb{N}_0^S$ records the copy number of each species. Each reaction channel $k \in \{1,\dots,R\}$ is characterized by a stoichiometric change vector $\bnu_k \in \fZ^S$ and a propensity function $\alpha_k(\bx; \bc) \geq 0$ parameterized by rate constants $\bc$.

The Chemical Master Equation governs the probability $p(\bx, t)$ of occupying state $\bx$ at time $t$:
$$
\frac{\partial p(\bx, t)}{\partial t}
    =
    \sum_{k=1}^R \Big[ \alpha_k(\bx - \bnu_k; \bc)\, p(\bx - \bnu_k, t) - \alpha_k(\bx; \bc)\, p(\bx, t) \Big].
$$
Enumerating the reachable states yields the linear system of ordinary differential equations
$$
\dot{\bp}(t) = \bA(\bc) \bp(t), \qquad \bp(0) = \bp_0,
$$
whose exact formal solution is the matrix exponential action $\bp(t) = \exp(t\bA(\bc)) \bp_0$.
:::

::: {.exercise .check}
For births at constant rate $\lambda$ and deaths at rate $\mu x$, write the CME (@def-cme) for $p_x'(t)$. Treat $x=0$ separately. Identify which terms represent arrivals and departures, and explain why a death term from state zero must vanish. Write the first three columns of the infinite generator.
:::

# Generator Assembly and Stochastic Simulation

Two computations start from the list of reactions. The first builds the generator $\bA(\bc)$ on a finite set of states and evolves the whole distribution. The second samples individual trajectories of the jump process and never enumerates the state space. The generator is needed for the finite state projection below. Sampled trajectories provide the data for the Koopman estimators of [Koopman Theory, EDMD, and Continuous Generators](koopman.md), and their histograms give an independent check on computed distributions.

::: {#def-generator-assembly name="Generator Assembly by Forward Enumeration"}
Let $\mathcal S$ be a finite set of $n$ states, stored in a hash table that maps each state $\bx$ to its index $\iota(\bx)\in\{1,\dots,n\}$. For each $\bx\in\mathcal S$ and each reaction $k$ with $\alpha_k(\bx;\bc)>0$:

1.  Compute the destination $\by=\bx+\bnu_k$.

2.  If $\by\in\mathcal S$, append the triplet $\big(\iota(\by),\iota(\bx),\alpha_k(\bx;\bc)\big)$.

Finally, append the diagonal triplet $\big(\iota(\bx),\iota(\bx),-\sum_k\alpha_k(\bx;\bc)\big)$ for each $\bx$, and convert the triplets to CSR format by @thm-coo-to-csr. If multiple reaction channels share the same stoichiometric change $\bnu_k$ and therefore emit duplicate $(\text{row},\text{col})$ triplets, their rates are summed during the COO-to-CSR conversion.
:::

The diagonal entry contains the total exit rate, including the rates of reactions whose destination lies outside $\mathcal S$. Column $\iota(\bx)$ therefore sums to minus the rate at which probability leaves $\mathcal S$ from $\bx$, which is the leakage measured by the finite state projection bound. Assembly visits each pair of a state and a reaction once and performs one expected constant-time hash lookup for each, so it costs $O(nR)$ operations and produces at most $n(R+1)$ nonzero entries. Searching all pairs of states for possible transitions would cost $O(n^2)$ instead.

::: {#def-ssa name="Stochastic Simulation Algorithm"}
Let the process be in state $\bx$ at time $t$. Gillespie’s direct method advances it as follows [@gillespie1977].

1.  Compute the propensities $\alpha_k(\bx;\bc)$ and their sum $a_0(\bx)=\sum_{k=1}^R\alpha_k(\bx;\bc)$. If $a_0(\bx)=0$, stop.

2.  Draw independent $u_1,u_2$ uniformly from $(0,1)$.

3.  Set $\tau=-\ln(u_1)/a_0(\bx)$, and choose the smallest $k$ with $\sum_{l=1}^k\alpha_l(\bx;\bc)\geq u_2\,a_0(\bx)$.

4.  Replace $t$ by $t+\tau$ and $\bx$ by $\bx+\bnu_k$.
:::

::: {#thm-ssa-exact name="Exactness of the Stochastic Simulation Algorithm"}
Assume $a_0(\bx)>0$, with zero-rate channels unable to fire. Suppose that from state $\bx$ each positive-rate reaction $k$ fires after an independent exponential waiting time with rate $\alpha_k(\bx;\bc)$, and that the first reaction to fire determines the next state. Then the time to the next reaction is exponential with rate $a_0(\bx)$, the next reaction is $k$ with probability $\alpha_k(\bx;\bc)/a_0(\bx)$, and these two events are independent. The waiting time and reaction index produced by @def-ssa have exactly this joint distribution.
:::

::: proofmap
Factor the joint law of the competing exponential clocks $(K,T)$, then verify inverse-transform sampling.
:::

::: proof
Omit rate-zero channels (which never fire) and write $\alpha_k>0$ ($a_0=\sum_k\alpha_k>0$). For independent $T_k\sim\mathrm{Exp}(\alpha_k)$, set $T=\min_k T_k$ and $K=\arg\min_k T_k$ (ties have probability zero by continuity). By independence,
$$
\Pr(K=k,\,T\in ds)/ds = \alpha_k e^{-\alpha_k s}\prod_{l\neq k} e^{-\alpha_l s} = \alpha_k e^{-a_0 s},
$$
so integrating over $s>\tau$ gives
$$
\Pr(K=k,\,T>\tau) = \int_\tau^\infty \alpha_k e^{-a_0 s}\,ds = \frac{\alpha_k}{a_0}e^{-a_0\tau}.
$$
Setting $\tau=0$ gives $\Pr(K=k)=\alpha_k/a_0$ and summing over $k$ gives $\Pr(T>\tau)=e^{-a_0\tau}$; their product equals the joint law, proving independence.

In @def-ssa, $\Pr(-\ln u_1/a_0>\tau)=\Pr(u_1<e^{-a_0\tau})=e^{-a_0\tau}$, and the cumulative-sum bin for channel $k$ has length $\alpha_k$ in $[0,a_0]$ (probability $\alpha_k/a_0$); independence of $u_1,u_2$ preserves independence of $(\tau,k)$ [@gillespie1977].
:::

Recomputing all propensities and selecting a reaction by linear search costs $O(R)$ per event. A tree reduces the selection cost to $O(\log R)$, but the total event cost also includes updating every propensity affected by the reaction. The expected number of steps up to time $T$ is about $\mathbb{E}\big[\int_0^Ta_0(\bX(t))\,dt\big]$, which is large when some reactions are fast. An expected value $\mathbb{E}[f(\bX(T))]$ is estimated by averaging $f$ over $N$ independent trajectories. For $N$ independent trajectories with finite variance $\sigma_f^2 = \operatorname{Var}(f(\bX(T)))$, the sample average has exact standard deviation $\sigma_f/\sqrt{N}$ (and is asymptotically normal by the central limit theorem). Each additional digit of accuracy therefore requires a hundred times more trajectories. The finite state projection below computes an approximation to the distribution instead. Its cost depends on the number of retained states and the accuracy required of both truncation and time propagation.

# Finite State Projection (FSP)

::: {.remark name="Truncating the state space"}
The CME generator $\bA(\bc)$ is defined over an infinite or very large discrete state space $\mathbb{N}_0^S$. A finite computation therefore requires truncation, aggregation, or another representation that avoids enumerating the full state space.
:::

Truncating the state space removes paths after they leave the retained set. It should not redirect an outgoing transition back into that set. We therefore keep the original negative diagonal entries while dropping the off-diagonal entries for omitted destinations. The resulting loss of total probability measures the discrepancy caused by truncation. Renormalizing the remaining probabilities would conceal that loss.

::: {#def-fsp name="Finite State Projection (FSP)"}
Let the discrete state space be partitioned into a finite retained index set $J \subset \mathbb{N}_0^S$ with $|J| = K$, and an infinite or omitted complement set $J^c$. Permuting states so that $J$ appears first partitions the full generator:
$$
\bA = \begin{pmatrix} \bA_J & \bA_{J, J^c} \\ \bA_{J^c, J} & \bA_{J^c} \end{pmatrix}.
$$
The Finite State Projection of Munsky and Khammash [@munskykhammash2006] approximates the true marginal probability on $J$ by solving the isolated subgenerator system
$$
\dot{\bp}_J(t) = \bA_J \bp_J(t), \qquad \bp_J(0) = \bp_0|_J.
$$
Here $\bA_J$ is a finite subgenerator (@def-ctmc-generator): it has nonpositive diagonal entries, nonnegative off-diagonal entries, and nonpositive column sums because transitions into $J^c$ act as probability leaks.
:::

::: {#thm-fsp-leakage-bound name="FSP 1-Norm Leakage Bound"}
Let $\bp(t)$ be the exact probability distribution solving $\dot{\bp} = \bA\bp$ from any initial probability distribution $\bp_0$ (typically supported on $J$), so that $\mathbf{1}^T\bp(t) = 1$ for all $t \geq 0$. Let $\bp_J(t) = \exp(t\bA_J)\bp_0|_J$ be the FSP solution of @def-fsp. Then:

1.  Pointwise underestimation: $\bzero \leq \bp_J(t) \leq \bp|_J(t)$ for all $t \geq 0$.

2.  The full-space error of the zero-padded FSP approximation equals the leaked mass:
    $$
    \|\bp(t) - \widetilde{\bp}_J(t)\|_1 = 1 - \mathbf{1}^T\bp_J(t),
    $$
    where $\widetilde{\bp}_J(t)$ is $\bp_J(t)$ padded with zeros on $J^c$. The retained-state error satisfies
    $$
    \|\bp|_J(t)-\bp_J(t)\|_1
            =\mathbf{1}^T\bp|_J(t)-\mathbf{1}^T\bp_J(t)
            \leq 1-\mathbf{1}^T\bp_J(t).
    $$
:::

::: proofmap
Integrate the defect ODE via variation of constants, apply @prp-uniformization for nonnegativity, and collapse the $1$-norm.
:::

::: proof
Subtracting $\frac{d}{dt}\bp_J = \bA_J\bp_J$ from the exact marginal equation $\frac{d}{dt}\bp|_J = \bA_J\bp|_J + \bA_{J,J^c}\bp|_{J^c}$ (both starting from $\bp_0|_J$), the defect $\boldsymbol{\delta}_J = \bp|_J - \bp_J$ satisfies
$$
\frac{d}{dt}\boldsymbol{\delta}_J(t) = \bA_J\boldsymbol{\delta}_J(t) + \bA_{J,J^c}\bp|_{J^c}(t), \qquad \boldsymbol{\delta}_J(0) = \bzero,
$$
whose variation-of-constants solution is
$$
\boldsymbol{\delta}_J(t) = \int_0^t e^{(t-s)\bA_J}\bA_{J,J^c}\bp|_{J^c}(s)\,ds.
$$
Because $\bA_J$ is a finite subgenerator, $e^{\tau\bA_J} \geq \bzero$ for all $\tau \geq 0$ (@prp-uniformization). Together with $\bp_0|_J \geq \bzero$, $\bA_{J,J^c} \geq \bzero$, and $\bp|_{J^c}(s) \geq \bzero$, this yields $\bp_J(t) = e^{t\bA_J}\bp_0|_J \geq \bzero$ and $\boldsymbol{\delta}_J(t) \geq \bzero$, so $\bzero \leq \bp_J(t) \leq \bp|_J(t)$ for $t \geq 0$.

Nonnegativity of $\boldsymbol{\delta}_J(t)$ drops the absolute values: $\|\bp|_J(t) - \bp_J(t)\|_1 = \mathbf{1}^T\bp|_J(t) - \mathbf{1}^T\bp_J(t)$. Using $\mathbf{1}^T\bp|_J(t) + \mathbf{1}^T\bp|_{J^c}(t) = 1$ and $\bp|_{J^c}(t) \geq \bzero$ gives $\|\bp|_{J^c}(t)\|_1 = 1 - \mathbf{1}^T\bp|_J(t)$, hence
$$
\|\bp(t) - \widetilde{\bp}_J(t)\|_1
    = \|\bp|_J(t) - \bp_J(t)\|_1 + \|\bp|_{J^c}(t)\|_1
    = \big(\mathbf{1}^T\bp|_J(t) - \mathbf{1}^T\bp_J(t)\big) + \big(1 - \mathbf{1}^T\bp|_J(t)\big)
    = 1 - \mathbf{1}^T\bp_J(t),
$$
which also bounds $\|\bp|_J(t) - \bp_J(t)\|_1$. (Because $\widetilde{\bp}_J$ is a subprobability vector, $\sup_B|\bp(B) - \widetilde{\bp}_J(B)|$ equals this full leaked mass, and any numerical $1$-norm error $\varepsilon_{\mathrm{num}}$ adds by the triangle inequality [@munskykhammash2006].)
:::

::: {.exercise .derive name="FSP 1-norm leakage bound derivation"}
Consider a CTMC with generator $\bA$ partitioned into retained set $J$ and complement $J^c$.

1.  Prove that $\mathbf{1}^T\bA_J \leq \bzero^T$ elementwise, with strict inequality for at least one entry if transitions from $J$ to $J^c$ exist.

2.  Show that $\frac{d}{dt}\big(\mathbf{1}^T\bp_J(t)\big) \leq 0$, confirming that total modeled probability mass decreases monotonically over time.

3.  Let $\varepsilon=1-\mathbf{1}^T\bp_J(T)$. Verify from @thm-fsp-leakage-bound that the zero-padded FSP error is exactly $\varepsilon$ in the $1$-norm. Explain what additional identification of omitted states would be needed before comparing an absorbing sink with the exact distribution.
:::

# Truncation Strategy: Probability Flux versus Probability Mass

::: {.remark name="Failure of instantaneous mass truncation in stiff cascades"}
A naive heuristic for expanding or pruning states in the FSP retains only states where the instantaneous probability $p_i(t)$ exceeds a threshold $\varepsilon$. Consider a multiscale reaction cascade $S_1 \xrightarrow{k_1} S_2 \xrightarrow{k_2} S_3$ with $k_2 \gg k_1$. Because intermediate state $S_2$ exits rapidly, its instantaneous mass stays tiny ($p_2(t) \approx (k_1/k_2) p_1(t) \ll 1$), so mass-based pruning deletes $S_2$ even though all probability reaching $S_3$ must pass through it—severing the flow and causing an $O(1)$ error in $p_3(T)$. Robust adaptive FSP schemes therefore track cumulative probability flux rather than instantaneous mass alone.
:::

::: {#def-probability-flux name="Probability Flux"}
For a transition from state $j$ to state $i$ with rate $A_{ij} > 0$, the instantaneous probability flux at time $t$ is
$$
\Phi_{ij}(t) = A_{ij} p_j(t).
$$
The cumulative probability flux entering state $i$ over the time interval $[0, T]$ is
$$
F_i(T) = \int_0^T \sum_{j \neq i} A_{ij} p_j(s)\, ds.
$$
:::

# Further Exercises

::: {.exercise .compute name="Simulation of a birth–death process"}
Consider the reactions $\emptyset\to X$ with propensity $k_1$ and $X\to\emptyset$ with propensity $k_2x$, started from $x=0$. Implement @def-ssa, and compare the histogram of $X(T)$ over $10^4$ trajectories with the Poisson distribution of mean $(k_1/k_2)(1-e^{-k_2T})$. Then assemble the generator on the states $0,\dots,n_{\max}$ by @def-generator-assembly, compute $e^{T\bA}\be_1$, and compare all three distributions.
:::

::: {.exercise .check name="Detailed balance"}
Consider the column-stochastic matrix
$$
\bP=\begin{pmatrix}0.6&0.2&0\\0.4&0.5&0.1\\0&0.3&0.9\end{pmatrix}.
$$
Find its stationary distribution $\boldsymbol{\pi}$, verify detailed balance (@def-detailed-balance) on each edge, and compute $\bS = \bD_{\boldsymbol{\pi}}^{-1/2}\bP\bD_{\boldsymbol{\pi}}^{1/2}$ from @thm-reversible-real-spectrum. Verify directly that $\bS$ is symmetric and that the eigenvalues of $\bP$ are real.
:::

::: {.exercise .derive name="Probability mass versus cumulative flux in stiff cascades"}
Consider the three-state continuous-time Markov chain
$$
X_1 \xrightarrow{k_1} X_2 \xrightarrow{k_2} X_3
$$
with $k_1 = 1$, $k_2 = 10^4$, and initial condition $\bp(0) = (1, 0, 0)^T$.

1.  Solve the system analytically for $p_1(t), p_2(t), p_3(t)$.

2.  Show that $\max_{t \geq 0} p_2(t) \approx 10^{-4}$. If a threshold $\varepsilon = 10^{-3}$ is used to prune states by instantaneous mass, state $X_2$ is discarded at all times.

3.  Using @def-probability-flux, compute the cumulative flux $F_2(T) = \int_0^T k_1 p_1(s)\, ds$ entering $X_2$ for $T = 3$. Show that over $95\%$ of the total system probability passes through $X_2$ despite its negligible instantaneous mass.

4.  Explain why adaptive truncation based on cumulative probability flux preserves state $X_2$ while mass-based thresholding disconnects the state space.
:::

::: {#exr-markov-cme .derive name="Birth–death process and infinite generator truncation"}
For a simple birth–death process with birth rate $\lambda$ and death rate $\mu x$, write down the tridiagonal subgenerator $\bA_J$ (@def-fsp) for copy numbers $x \in \{0, 1, \dots, N\}$. Formulate the exit rate from boundary state $N$ and derive the leakage rate $\frac{d}{dt}\mathbf{1}^T\bp_J(t)$ as a function of $p_N(t)$.
:::

::: reading
Meyer and Horn–Johnson cover Perron–Frobenius theory for nonnegative and stochastic matrices [@meyer2000; @hornjohnson2012]. Gillespie introduces the exact stochastic simulation algorithm [@gillespie1977], the finite-state projection method and its error certificate originate with Munsky and Khammash [@munskykhammash2006], and Higham’s treatment of matrix functions is useful background for the exponential calculations used here [@higham2008].
:::
