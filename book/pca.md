---
title: 'Principal Component Analysis (PCA)'
---

An observation with $p$ measured features is a point in $\fR^p$. A collection of observations may vary strongly along a few directions and very little along the others. Principal component analysis chooses orthogonal directions that retain as much of this variation as possible.

We first subtract the mean observation so that variation is measured about the origin. We then express the variance along a direction as a Rayleigh quotient. The SVD identifies the directions and gives the error caused by retaining only some of them.

# Definitions and Preprocessing

::: {#def-pca-centering name="Data Centering"}
Given a raw data matrix $\bX_{\mathrm{raw}} \in \fR^{n\times p}$ ($n\geq2$ samples, $p$ features) with feature mean vector $\bar{\bx} = \frac{1}{n}\bX_{\mathrm{raw}}^T\mathbf{1} \in \fR^p$ (entries $\bar{x}_j = \frac{1}{n}\sum_{i=1}^n (\bX_{\mathrm{raw}})_{ij}$), the **centered** data matrix is
$$
\bX_c = \bX_{\mathrm{raw}} - \mathbf{1}\bar{\bx}^T.
$$
Throughout this section, we drop the subscript and denote the centered data matrix by $\bX$. Singular values $\sigma_i$ for $i > \min(n,p)$ are understood to be zero, and variance ratios are defined only when $\|\bX\|_F>0$.
:::

::: {#def-sample-covariance name="Sample Covariance Matrix"}
Using the centered data matrix $\bX$ of @def-pca-centering, the sample covariance matrix is $\bS = \frac{1}{n-1}\bX^T\bX \in \fR^{p\times p}$.

- **Diagonal:** $S_{jj}$ is the sample variance of feature $j$.

- **Off-diagonal:** $S_{ij}$ is the sample covariance between features $i$ and $j$.

- **Property:** $\bS$ is symmetric positive semidefinite (SPSD).
:::

::: {#exr-pca-covariance .derive}
1.  Show from @def-pca-centering that centering makes each column of $\bX$ have mean zero.

2.  Prove that the diagonal entries of $\bS$ in @def-sample-covariance are sample variances.

3.  Prove that $\bS$ is symmetric positive semidefinite by computing $\bz^T\bS\bz$.
:::

# Principal Directions and Scores

By @def-pca-centering and @def-sample-covariance, for any unit direction $\bv\in\fR^p$, the projected observations are the entries of $\bX\bv$. Their mean is zero because the columns of $\bX$ are centered, so their sample variance is
$$
\frac{\|\bX\bv\|_2^2}{n-1}=\bv^T\bS\bv.
$$
The first principal direction maximizes this variance. By the spectral theorem and the Courant–Fischer characterization (@thm-courant-fischer), it is an eigenvector for the largest eigenvalue of $\bS$, and each subsequent direction maximizes variance subject to orthogonality to the preceding ones.

::: {.exercise .check}
Take centered observations $(2,0)$, $(-2,0)$, $(0,1)$, and $(0,-1)$ as rows of $\bX$. Compute the variance along $\bv=(\cos\theta,\sin\theta)^T$ and find its maximum. Identify the first and second principal directions. What changes if every second coordinate is multiplied by three?
:::

::: {#thm-pca-svd name="Principal Directions and Scores"}
Let $\bX = \bU\bsigma\bV^T$ be a full SVD of the centered data matrix of @def-pca-centering, with orthogonal $\bU \in \fR^{n \times n}$, orthogonal $\bV \in \fR^{p \times p}$, and $\bsigma \in \fR^{n \times p}$ having diagonal entries $\sigma_1 \geq \sigma_2 \geq \dots \geq \sigma_{\min(n,p)} \geq 0$ (and $\sigma_i = 0$ for $i > \min(n,p)$). Then for the sample covariance matrix $\bS$ of @def-sample-covariance:

- **Principal Directions (Loadings):** The columns $\bv_1,\dots,\bv_p$ of $\bV$ are orthonormal eigenvectors of $\bS$, sequentially maximizing $\bv^T\bS\bv$ subject to orthogonality to the preceding directions.

- **Principal Components (Scores):** $\bZ = \bX\bV = \bU\bsigma \in \fR^{n\times p}$, with uncorrelated centered columns $\bz_i = \bX\bv_i$.

- **Variances:** $\lambda_i = \operatorname{Var}(\bz_i) = \frac{\sigma_i^2}{n-1}$ for $i = 1, \dots, p$.
:::

::: proofmap
Substitute the SVD into $\bS$ and $\bZ$, apply @thm-courant-fischer to $\bS$, and compute $\bZ^T\bZ/(n-1)$.
:::

::: proof
Since $n \geq 2$, $n-1 > 0$. Substituting $\bX = \bU\bsigma\bV^T$ and $\bU^T\bU = \bI_n$ into $\bS$ gives
$$
\bS = \frac{1}{n-1}\bX^T\bX
    = \frac{1}{n-1}\bV\bsigma^T(\bU^T\bU)\bsigma\bV^T
    = \bV\left(\frac{\bsigma^T\bsigma}{n-1}\right)\bV^T.
$$
Because $\bV \in \fR^{p\times p}$ is orthogonal and $\frac{\bsigma^T\bsigma}{n-1} = \operatorname{diag}(\lambda_1,\dots,\lambda_p)$ with nonincreasing $\lambda_i = \sigma_i^2/(n-1) \geq 0$ ($\sigma_i = 0$ for $i > \min(n,p)$), $\bv_1,\dots,\bv_p$ are orthonormal eigenvectors of $\bS$. By @thm-courant-fischer, each $\bv_k$ sequentially maximizes $\bv^T\bS\bv$ over unit vectors orthogonal to $\bv_1,\dots,\bv_{k-1}$.

Using $\bV^T\bV = \bI_p$, $\bZ = \bX\bV = \bU\bsigma(\bV^T\bV) = \bU\bsigma$. Since $\mathbf{1}^T\bX = \bzero^T$, we have $\mathbf{1}^T\bZ = \mathbf{1}^T\bX\bV = \bzero^T$, so the score columns are centered with sample covariance
$$
\bS_{\bZ} = \frac{1}{n-1}\bZ^T\bZ = \frac{1}{n-1}\bsigma^T(\bU^T\bU)\bsigma = \operatorname{diag}(\lambda_1,\dots,\lambda_p),
$$
giving $\operatorname{Var}(\bz_i) = \lambda_i$ and zero sample covariance for $i \neq j$ (uncorrelatedness does not imply statistical independence; see @jolliffe2002).
:::

::: {.remark name="PCA stability"}
Forming $\bX^T\bX$ squares the 2-norm condition number: $\kappa_2(\bX^T\bX)=\kappa_2(\bX)^2$ when $\bX$ has full column rank. Compute the singular vectors directly from an SVD when small singular values or numerical rank matter.
:::

::: {#exr-pca-svd .derive}
Show that centering in @def-pca-centering is left multiplication by $\bC=\bI-\mathbf1\mathbf1^T/n$. Prove that $\bC^2=\bC=\bC^T$, deduce $\operatorname{rank}(\bX)\leq n-1$, and explain why at most $n-1$ principal components can have positive variance even when $p>n$.
:::

# Variance and Dimensionality Reduction

::: {#def-pve name="Proportion of Variance Explained (PVE)"}
Assume $\|\bX\|_F > 0$. Using the singular values from @thm-pca-svd, the proportion of variance explained by the first $k$ principal components ($1 \leq k \leq \min(n,p)$) is
$$
\operatorname{PVE}_k = \frac{\sum_{i=1}^k \sigma_i^2}{\sum_{i=1}^{\min(n,p)} \sigma_i^2}.
$$
:::

::: {#thm-pca-optimal-approximation name="Optimal Approximation"}
Let $\bX = \bU\bsigma\bV^T$ be the SVD of the centered data matrix in @thm-pca-svd, and let $1 \leq k \leq \min(n,p)$. Set $\bV_k = [\bv_1,\dots,\bv_k] \in \fR^{p\times k}$. Then the rank-$\leq k$ projection
$$
\bX_k = \sum_{i=1}^k \sigma_i \bu_i \bv_i^T = \bX\bV_k\bV_k^T
$$
minimizes $\|\bX - \bB\|_F$ over all matrices $\bB \in \fR^{n\times p}$ with $\operatorname{rank}(\bB) \leq k$, attaining squared Frobenius error
$$
\|\bX - \bX_k\|_F^2 = \sum_{i=k+1}^{\min(n,p)} \sigma_i^2.
$$
:::

::: proof
By @thm-eckart-young, $\bX_k = \sum_{i=1}^k \sigma_i \bu_i \bv_i^T$ minimizes $\|\bX - \bB\|_F$ over rank-$\leq k$ matrices $\bB$ with squared error $\sum_{i=k+1}^{\min(n,p)} \sigma_i^2$. Orthonormality of $\bV$ gives $\bV^T\bV_k = [\bI_k;\ \bzero]$, so $\bX\bV_k\bV_k^T = \bU\bsigma(\bV^T\bV_k)\bV_k^T = \bX_k$.
:::

::: {#exr-pca-optimal-approximation .derive}
1.  Verify directly from $\bX = \bU\bsigma\bV^T$ that the $i$th row of $\bX_k = \bX\bV_k\bV_k^T$ is the orthogonal projection of the $i$th observation onto $\operatorname{span}\{\bv_1,\dots,\bv_k\}$.

2.  Using @thm-pca-optimal-approximation and @def-pve, show that $\operatorname{PVE}_k=1-\|\bX-\bX_k\|_F^2/\|\bX\|_F^2$.

3.  Explain why a PVE threshold is a modeling choice, not a theorem.
:::

# Implementation Details

::: {.remark name="Standardization"}
If features have different units, PCA will be dominated by large-scale features. When equal feature weighting is intended, standardize each nonconstant column of $\bX_{\mathrm{raw}}$ by its sample standard deviation $s_j = \sqrt{S_{jj}}$ (from @def-sample-covariance): $\widetilde{X}_{ij} = ((\bX_{\mathrm{raw}})_{ij} - \bar{x}_j)/s_j$.
:::

::: {.remark name="Interpretation"}
Principal components are directions of large variance. A large loading identifies a direction of variation in the data matrix. It does not by itself explain why that variation occurs.
:::

::: {#def-kernel-pca name="Dual PCA for $p \gg n$"}
When the number of features greatly exceeds the number of samples ($p \gg n$), we may compute the eigendecomposition of the smaller $n\times n$ Gram matrix $\bK = \bX\bX^T = \bU(\bsigma\bsigma^T)\bU^T$ instead of the $p\times p$ sample covariance matrix $\bS$. For each positive singular value $\sigma_i$ (as in @thm-pca-svd), the feature-space principal direction is recovered from $\bv_i = \bX^T\bu_i/\sigma_i$.
:::

# Further Exercises

::: {.exercise .check}
Center $\bX_{\mathrm{raw}} = \begin{pmatrix} 2 & 1 \\ -1 & 3 \\ -1 & -4 \end{pmatrix}$ by @def-pca-centering and compute $\bS$. Find $\operatorname{PVE}_1$ using @def-pve.
:::

::: {.exercise .derive}
Verify from @thm-pca-svd that the sum of principal component variances $\sum_{i=1}^p \lambda_i$ equals the total variance $\operatorname{tr}(\bS)$.
:::

::: {.exercise .explore}
If two largest singular values are equal, show that any orthonormal basis of their right singular subspace gives the same variance and reconstruction error. Explain which PCA subspace is determined and which individual directions are not uniquely determined.
:::

::: {.exercise .compute}
Load the Iris dataset (or construct a synthetic multi-scale dataset with features spanning two orders of magnitude). Compute the principal components and $\operatorname{PVE}_k$ (@thm-pca-svd, @def-pve) both before and after standardizing the features as in the Standardization remark. Plot the observations in the first two principal coordinates in each case, and explain how feature scaling changes both the loadings and the apparent cluster separation.
:::

::: reading
Jolliffe is a standard statistical reference for principal component analysis [@jolliffe2002]. The Golub–Kahan paper gives the bidiagonalization behind modern large-scale SVD calculations [@golubkahan1965].
:::
