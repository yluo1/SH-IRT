# Tutorial: Spherical Harmonic (SH) Density Estimation, Sampling, and Optimal Transport

In this tutorial, we cover SH density estimation, sampling, and optimal transport / interpolation methods introduced in the paper
>Luo, Y. (2026). [Spherical Harmonic Sliced Wasserstein Displacement Interpolation for Acoustic Source and Reflection Density Modeling](https://arxiv.org/abs/2609.22028). arXiv:2609.22028 

The high-level topics are as follows:
* [Density Function Estimation](#density-function-estimation)
  * [Kernel Density Projections](#kernel-density-projections)
  * [Maximum Log-Likelihood and Log-Spectral Densities](#maximum-log-likelihood-and-log-spectral-densities)
* [Density Sampling Methods](#density-sampling-methods)
* [Spherical Sliced Wasserstein Interpolation](#spherical-sliced-wasserstein-interpolation)
  * [Path Interpolation of Theoretical Densities](#path-interpolation-of-theoretical-densities)
  * [Path Interpolation of Simulated Spatial Room Impulse Response Densities](#path-interpolation-of-simulated-srir-densities)

## Density Function Estimation

In the [Spherical Harmonic Basis Fitting Tutorial](tutorial_sh_fit.md#magnitude-response-fit), we’ve shown that non-negative SH expansions can be constructed from the sum-of-magnitude-squared (SOMS) expansions. This is useful in density estimation tasks where we wish to model spatially band-limited parametric distributions over the spherical coordinates. For example, an acoustic source and its reflections in an enclosed room can be modeled via weighted image-sources[^ALLEN_ISM] distributed in spherical coordinates $(\theta, \phi, r)$. Integrating the weighted image-source energy over distance $r$ yields the acoustic energy over $(\theta, \phi)$, which can be modeled as a spatial non-negative function over the SH bases $`\bf{Y}(\theta, \phi) \in \mathbb{C}^{1 \times (L_D + 1)^2}`$ of max-order $`L_D = 2 L_C`$ as follows:

$$f_{\bf{D}}(\theta, \phi) =  \bf{Y}(\theta, \phi) \bf{D}, \qquad \bf{D} = \sum_{s=1}^{S} \bf{C}_s \diamond \bf{\tilde{C}}_s \in \mathbb{C}^{N_D \times 1}, \quad \bf{C}_s \in \mathbb{C}^{N_C \times 1},$$

where $`N_C = (L_C+1)^2`$ and $`N_D = (L_D+1)^2`$. The SH expansion coefficients $\bf{D}$ are the SOMS expansions of $S$ number of SH expansions $\bf{C}_s$ under the SH product $\diamond$ and conjugate $\tilde{\bf{C}}$ operators[^LUO_COV]. Moreover, $`f_{\bf{D}}(\theta, \phi)`$ is a valid density function if it’s non-negative everywhere and integrates to unity over the spherical coordinates. The conjugate-product satisfies the former condition. The latter condition can be satisfied by observing that the phase components $`e^{im\phi}`$ of SH bases integrate to $0$ for $m > 0$. Thus, we require only the $`0^{th}`$ order coefficient of $\bf{D}$ to be the normalized constant given by

$$D_0^0 = \frac{1}{2 \sqrt{\pi}} \quad  \Leftrightarrow \quad \sum_{s=1}^S \bf{C}_s^H \bf{C}_s = 1,$$

which is satisfied iff the SOMS expansion coefficients $\bf{C}$ have unity energy summation. This allows us evaluate the data log-likelihood of $N$ number of samples at spherical coordinates $\bf{\theta} = [\theta_1, …, \theta_N]$, $\bf{\phi} = [\phi_1, …, \phi_N]$ w.r.t. the SOMS expansion coefficients in $\bf{D}$ and subsequently all of $\bf{C}_s$ given by

$$\displaystyle
\begin{split} 
\ell \left ( \bf{D}, \bf{\theta}, \bf{\phi} \right ) & = \sum_{n=1}^N \log  f_{\bf{D}}(\theta_n, \phi_n)\\
& = \sum_{n=1}^N \log \sum_{s=1}^S \left (  \bf{Y}_{\theta_n \phi_n} \bf{C}_s \right )^* \left (  \bf{Y}_{\theta_n \phi_n} \bf{C}_s \right ).
\end{split}$$

Let us now consider several SH density estimation methods supported in the function [sh_pdf_est.m](../sh/sh_pdf_est.m).

### Kernel Density Projections

In non-parametric kernel density estimation, we typically assign a kernel function $`f_{n}(\theta, \phi)`$ to the $n^{th}$ sample at spherical coordinates $`(\theta_n, \phi_n)`$, and evaluate the density function $f(\theta, \phi) = \frac{1}{N} \sum_{n=1}^N f_n(\theta, \phi)$. Often, the kernel function is smoothed by increasing the kernel’s spatial bandwidth as to avoid over overfitting to small $N$ at the cost to increased bias. For large $N$, the computational cost are prohibitive for directly evaluating $f(\theta, \phi)$. It is more efficient to expand the band-limited kernels $f_n(\theta, \phi)$ along the finite-order SH bases, sum their SH expansion coefficients, and then evaluate the magnitude squared density.

For example, a reasonable band-limited and isotropic kernel is the SH expansion of the Dirac function at $(\theta_n, \phi_n)$ following the Legendre addition theorem given by

$$f_{\bf{C}_n}(\theta, \phi) \propto  \sum_{l=0}^{L_C} \sum_{m=-1}^{l} Y_l^m (\theta, \phi) Y_l^{m*} (\theta_n, \phi_n),$$

where its normalized SH expansion coefficients $`\bf{C}_n = \bf{Y}_{\theta_n \phi_n}^*  / \sum_{n=1}^N  \bf{Y}_{\theta_n \phi_n} \bf{Y}_{\theta_n \phi_n}^H`$ are simply projections onto the SH bases. The density $f_{\bf{D}}(\theta, \phi)$ is given by the SOMS expansion of the coefficients following

$$\bf{D} = \sum_{n=1}^{N} \bf{C}_n \diamond \bf{\tilde{C}}_n, \quad \textrm{(post-sum)}$$

which ensures that the density is a non-negative function. Moreover, SOMS improves over the original pre-sum of projections (magnitude-square-of-summation expansions) given by

$$\bf{D} = \bf{C} \diamond \bf{\tilde{C}}, \qquad \bf{C} = \sum_{n=1}^N \bf{C}_n, \quad \textrm{(pre-sum)}$$

as band-limited expansions $`\bf{Y}(\theta, \phi) \bf{C}_n`$ have spatial aliasing or negative-valued ripples that induce holes in the spatial density in the summed expansion $\bf{Y}(\theta, \phi)  \bf{C}$. Let us compare the pre-sum magnitude square density estimate to the SOMS post-sum density estimate for $N = 100$ number of uniformly distributed spherical coordinates $(\bf{\theta}, \bf{\phi})$ over a unit sphere for max-order $L_C = 6$:

```
rng(11213);
max_odr = 6;
is_real = true;

% Generate sample spherical coordinates
N = 100; % Number of points 
theta = acos(2 * rand(N, 1) - 1); 
phi = rand(N, 1) * 2 * pi;

dB_lim = [-48, 0];
fontsize = 20;

% Estimate kernel projection (pre-sum)
[C_pre, D_pre loglike_pre] = sh_pdf_est(theta, phi, max_odr, is_real, 'KernelDensityProjPre');

sh_plt(D_pre, 'mercator', is_real, 'disp_phase', false, 'disp_theta_phi', [theta, phi], 'dB_lim', dB_lim, 'fontsize', fontsize, 'fig_size', [560, 320]);
title('Pre-sum Kernel Projection Density', 'fontsize', fontsize);

% Estimate kernel projection (post-sum)
[C_post, D_post, loglike_post] = sh_pdf_est(theta, phi, max_odr, is_real, 'KernelDensityProjPost');

sh_plt(D_post, 'mercator', is_real, 'disp_phase', false, 'disp_theta_phi', [theta, phi], 'dB_lim', dB_lim, 'fontsize', fontsize, 'fig_size', [560, 320]);
title('Post-sum Kernel Projection Density', 'fontsize', fontsize);
```

or equivalently in the function [tst_sh_pdf_est.m](../tst/tst_sh_pdf_est.m):

```
tst_sh_pdf_est('proj');
```

 | Pre-sum Kernel Projection: Log-likelhood -249.6 |  Post-sum Kernel Projection: Log-likelhood -222.5 |  
 | :---: |  :---: | 
  | <img src="../figs/figs_pdf/KernelDensityProjPre.png" width="400"/> |  <img src="../figs/figs_pdf/KernelDensityProjPost.png" width="400"/> |  

Inspecting the pre-sum density, we see the presence of holes coincident to sample spherical coordinates, which significantly degrades the overall log-likelihood. The post-sum density is smoother and therefore has higher variance, but doesn’t introduce cancellation artifacts as it sums non-negative functions.

### Maximum Log-Likelihood and Log-Spectral Densities

We can directly maximize the log-likelihood objective $\ell \left ( \bf{D}, \bf{\theta}, \bf{\phi} \right )$ via re-arranging the terms into a change-of-variables w.r.t. the unknown Hermitian covariance matrix $\bf{Q}$ between SH expansions $\bf{C}_s$ following

$$\ell \left ( \bf{D}, \bf{\theta}, \bf{\phi} \right )  = \ell(\bf{Q}) = \sum_{n=1}^N \log \left ( \textrm{Trace} \left (  \bf{Q} \left ( \bf{Y}_{\theta_n \phi_n}^H  \bf{Y}_{\theta_n \phi_n} \right ) \right ) \right ), \qquad  \bf{Q} =  \sum_{s=1}^S \bf{C}_s^H \bf{C}_s,$$

where $\bf{Q} \in \mathbb{C}^{N_C \times N_C}$ lifts the quadratic $\bf{C}_s\bf{C}_s^H$ and linearizes the product in the trace term. This allows us to then maximize the log-likelihood $\bf{Q}$ w.r.t. the full-rank matrix $\bf{Q}$ via semi-definite programming (SDP) following 

$$\bf{Q}_{\ast} = \textrm{arg max}_{\bf{Q}} \textrm{ } \ell (\bf{Q}) \qquad \textrm{s.t.} \qquad \bf{Q} \succeq 0, \quad \textrm{Trace}(\bf{Q}) = 1,$$

where $\bf{Q}$ is constrained to be positive semi-definite and have unity trace for normalization, and the sum of log-linear functions in the objective is convex. The expansion coefficients $\bf{C}_s$ are recovered from the columns of the matrix square-root $`\bf{C} = \bf{V}\bf{\Sigma}^{\frac{1}{2}}`$ of the solution’s eigen-decomposition $`\bf{Q}_{\ast} = \bf{V}\bf{\Sigma}\bf{V}^H`$ where $\bf{V}$ are the column-matrix of eigenvectors and $\bf{\Sigma}$ the diagonal matrix of eigenvalues. We note that maximizing the log-likelihood over $\bf{Q}$ has both the downsides of over-fitting to the samples when $N$ is small, and requiring a quadratic-order $`(N_C / 2)^2`$ number of variables in terms of run-time complexity, which is computationally prohibitive when $N$ is large. Instead, we consider a simpler log-likelihood objective over the spectra of the previous [kernel projection density](#kernel-density-projections) method as follows:

Let us define the empirical covariance matrix $\bf{Q}$ of each of the $N$ sample's SH projection coefficients $\bf{C}_n$ via

$$\bf{Q} = \sum_{n=1}^N \bf{C}_n^H \bf{C}_n = \bf{V} \bf{\Sigma} \bf{V}^H,$$

where $\bf{V}$ and $\bf{\Sigma}$ are its column-matrix of eigenvectors and diagonal matrix of eigenvalues respectively. This allows log-likelihood trace term to be linearized into the following inner product 

$$\textrm{Trace} \left (   \left ( \bf{V}^H \bf{Y}_{\theta_n \phi_n}^H  \bf{Y}_{\theta_n \phi_n} \bf{V} \right ) \bf{\Sigma} \right ) = \bf{\mu}^T_n \bf{\lambda}, $$

where $\bf{\mu}, \bf{\lambda} \in \mathbb{R}^{N_C \times 1}$ are the diagonal entrants of $`\left ( \bf{V}^H \bf{Y}_{\theta_n \phi_n}^H \bf{Y}_{\theta_n \phi_n} \bf{V} \right )`$ and $\bf{\Sigma}$ respectively. Let us treat $\bf{\lambda}$ as variables, and optimize the log-likelihood w.r.t. $\bf{\lambda}$ subject to non-negative and unity summation linear constraints in the following convex program:

$$\bf{\lambda}_{\ast} = \textrm{arg max}_{\bf{\lambda}} \textrm{ } \sum_{n=1}^N \log \left ( \bf{\mu}_n^T \bf{\lambda} \right ) \qquad \textrm{s.t.} \qquad \bf{\lambda} \geq \bf{0}, \quad \bf{\lambda}^T \bf{1} = 1, $$

where the columns of $`\bf{C} = \bf{V}\textrm{Diag}(\bf{\lambda})^{\frac{1}{2}}`$ contain the recovered SH expansion coefficients. i.e. $`\bf{C}_s = \sqrt{\lambda_s} \bf{V}_s`$ for $1 \leq s \leq S = N_C$ as $\bf{\lambda}$ scale the SH expansion coefficients contained in the columns of $\bf{V}$. Therefore, this formulation requires lower computational complexity compared to the log-likelihood over full-rank $\bf{Q}$ as the objective is computed over $N_C$ number of variables (linear instead of quadratic) and subjected to non-negative instead of positive-definite constraints.

We also consider an alternative but slightly more expensive formulation that constrains the sum-of-squares of $\bf{\lambda}$ to be within unity following

$$\bf{\lambda}_{\ast} = \textrm{arg max}_{\bf{\lambda}} \textrm{ } \sum_{n=1}^N \log \left ( \bf{\mu}_n^T \bf{\lambda} \right ) \qquad \textrm{s.t.} \qquad \bf{\lambda} \geq \bf{0}, \quad \bf{\lambda}^T \bf{\lambda} \leq 1,$$

which ensures that the feasible space is convex, and that the constraint is binding at solution $`\bf{\lambda}^T_{\ast} \bf{\lambda}_{\ast} = 1`$; further scaling of $\bf{\lambda}$ would otherwise increase the log-likelihood. The columns of $`\bf{C} = \bf{V}\textrm{Diag}(\bf{\lambda})`$ contain the recovered SH expansion coefficients where $`\bf{C}_s = \lambda_s \bf{V}_s`$. Compared to the former L1-norm linear constraint, the L2-norm constraint yields less-sparse solutions in $\bf{\lambda}$ which induces densities with higher variance.

Let us now compare the maximum log-spectral and log-likelihood methods:

```
rng(11213);
max_odr = 6;
is_real = true;

% Generate sample spherical coordinates
N = 100; % Number of points
theta = acos(2 * rand(N, 1) - 1); 
phi = rand(N, 1) * 2 * pi;

dB_lim = [-48, 0];
fontsize = 20;

% Estimate log-spectral L2 constrained density
[C_logspecsq, D_logspecsq, loglike_logspecsq]    = sh_pdf_est(theta, phi, max_odr, is_real, 'SpectralMaxLogLikeSq');

sh_plt(D_logspecsq, 'mercator', is_real, 'disp_phase', false, 'disp_theta_phi', [theta, phi], 'dB_lim', dB_lim, 'fontsize', fontsize, 'fig_size', [560, 320]);
title('Maximum Log-Spectral Sq. Density', 'fontsize', fontsize);

% Estimate log-spectral L1 constrained density
[C_logspeclin, D_logspeclin, loglike_logspeclin] = sh_pdf_est(theta, phi, max_odr, is_real, 'SpectralMaxLogLikeLin');

sh_plt(D_logspeclin, 'mercator', is_real, 'disp_phase', false, 'disp_theta_phi', [theta, phi], 'dB_lim', dB_lim, 'fontsize', fontsize, 'fig_size', [560, 320]);
title('Maximum Log-Spectral Lin. Density', 'fontsize', fontsize);

% Estimate max log-likelihood density
[C_maxloglike, D_maxloglike, loglike_maxloglike] = sh_pdf_est(theta, phi, max_odr, is_real, 'MaxLogLike', 'MaxLogLike_mode', 'sdp', 'MaxLogLike_relax_eq_constr', false);

sh_plt(D_maxloglike, 'mercator', is_real, 'disp_phase', false, 'disp_theta_phi', [theta, phi], 'dB_lim', dB_lim, 'fontsize', fontsize, 'fig_size', [560, 320]);
title('Maximum Log-Likelihood Density', 'fontsize', fontsize);
```

| Maximum Log-spectral Sq. Constraint: Log-likelhood -216.5 |  Maximum Log-spectral Lin. Constraint: Log-likelhood -209.7 |   Maximum Log-Likelihood: Log-likelhood -192.9 |  
 | :---: |  :---: | :---: | 
  | <img src="../figs/figs_pdf/SpectralMaxLogLikeSq.png" width="400"/> |  <img src="../figs/figs_pdf/SpectralMaxLogLikeLin.png" width="400"/> |    <img src="../figs/figs_pdf/MaxLogLike.png" width="400"/> |  

where we observe that both log-spectral methods increase the log-likelihood over the kernel projection density estimations, whilst not over-fitting to the samples as in the maximum log-likelihood. For reference, the data log-likelihood under the ground-truth uniform density $\bf{C} = \bf{e}_1$ (standard basis) is $−253.1$. The L2-norm constrained log-spectral density is smoother than that of the L1-norm. Both methods place priors on the empirical principal component expansions of the kernel projections before log-likelihood refinement. Therefore, the L1-norm is preferred when the ground-truth density is sharp or has low-entropy (e.g. direct and early reflections of spatial room impulse response), and the L2-norm favored for diffuse or high-entropy densities (late reflections, reverberation). 

Next, we present two efficient sampling methods for SH density expansions.

## Density Sampling Methods

Efficient SH density sampling methods are useful for generative modeling, monte-carlo simulation, and flow matching / optimal transport problems. For example, we can generate a spatial room-impulse response (SRIR) in the function [sh_rand_pp.m](../sh/sh_rand_pp.m) by sampling reflected acoustic source directions over time-evolving SH density functions, and with successive time-delays drawn from a Poisson process[^HUANG_EDP]. We can then interpolate between their time-evolving source and reflection densities via optimal transport methods using inverse-transform sampling methods, and inverse cumulative distribution functions (CDFs). As a starting point, let us consider the well-known accept-reject sampling, which we apply to SH density functions $`f_{\bf{D}}(\theta, \phi)`$.

In accept-reject sampling, candidate samples are drawn from a simpler distribution that upper-bounds our target density function $`f_{\bf{D}}(\theta, \phi)`$, and are accepted if they fall into the latter’s regime. Let us construct a simple uniform density from a constant upper-bound of $`f_{\bf{D}}(\theta, \phi)`$ via the summation of the modulus expansion coefficients in $\bf{D}$, weighted by upper-bounds of SH bases’ moduli. The modulus $`\lvert Y_l^m(\theta, \phi) \rvert`$ of each SH basis function can be upper-bounded w.r.t. their degree $l$ as the associated Legendre polynomials are upper-bounded by the Legendre polynomials[^LEGENDRE_BOUND] following

$$ \sqrt{\frac{(l-m)!}{(l+m)!}}  | P_l^m(x)| \leq |P_l(x)|, \quad  \max_{-1 \leq x \leq 1} | P_l(x) |  = 1 \qquad \Rightarrow \qquad \lvert Y_l^m(\theta, \phi) \rvert \leq \sqrt{\frac{2l + 1}{4\pi}} \quad \Rightarrow \quad  \lvert Y_l^m(\theta, \phi)  D_l^m \rvert \leq \sqrt{\frac{2l + 1}{4\pi}} \lvert D_l^m \rvert.$$

Weighting the SH expansion coefficient’s modulus by the SH bases' upper-bound moduli yields the following upper-bounding uniform density as the dependence on spherical coordinates disappear:

$$ f_{\bf{D}}(\theta, \phi) \leq \sum_{l=0}^{L_D} \sum_{m=-l}^l  \lvert Y_l^m(\theta, \phi)  D_l^m \rvert \quad \leq \quad g_{\bf{D}}(\theta, \phi) =  \sum_{l=0}^{L_D} \sqrt{\frac{2l + 1}{4\pi}}  \sum_{m=-l}^l \lvert D_l^m \rvert.$$

Thus for a candidate spherical coordinate $(\theta, \phi)$ uniformly sampled over a unit-sphere, and a sample $u \sim U(0,1)$ drawn from a uniform distribution, we can accept the candidate if $u \leq \frac{f_{\bf{D}}(\theta, \phi)}{g_{\bf{D}}(\theta, \phi)}$, and reject otherwise. The expected sampling efficiency or number of accept/reject ratio decreases as the uniform density $g_{\bf{D}}(\theta, \phi)$ deviates from a target $f_{\bf{D}}(\theta, \phi)$ that has sharp peaks and valleys. For example, randomized densities generated from higher max-order $L_C$ SH bases, or density estimates of direct and early reflection parts of a SRIR are highly non-uniform. In such instances, we consider the following inverse-transform sampling method, which requires us to efficiently compute the inverse CDFs of marginal and conditional SH density functions.

In inverse-transform sampling, we sequentially sample co-latitude $`\theta_{\ast}`$ followed by azimuth $`\phi_{\ast} | \theta_{\ast}`$ from quantiles $u_1, u_2 \sim U(0,1)$ drawn from a uniform distribution, and pushed through the inverse marginal CDF $`\theta_{\ast} = F^{-1}_{\Theta}(u_1)`$, and inverse conditional CDF $`\phi_{\ast} = F^{-1}_{\Phi | \theta_{\ast}}(u_2)`$ respectively. The forward and inverse CDF references are defined in the following table:

| Name | Description |  Function |  
| :---: |  :---: |  :---: | 
|Marginal CDF $F_{\Theta}(\theta)$| Integrates the SH density $f_{\bf{D}}(\Theta, \Phi)$ over co-latitude $\Theta$ where $0 \leq \Theta \leq \theta \leq \pi$. <br> Marginalizes over all of azimuth $\Phi$ where $0 \leq \Phi \leq 2 \pi$. | [sh_cdf_theta.m](../sh/sh_cdf_theta.m) |
| Conditional CDF $`F_{\Phi \| \theta_{\ast}}(\phi)`$ | Integrates the SH density $f_{\bf{D}}(\Theta = \theta_{\ast}, \Phi)$ over azimuth $\Phi$ where $0 \leq \Phi \leq \phi \leq 2\pi $.  | [sh_cdf_phi_cond.m](../sh/sh_cdf_phi_cond.m) |
| Inverse marginal CDF $`F^{-1}_{\Theta}(u)`$ | Returns $\theta$ satisfying $`u = F_{\Theta}(\theta)`$ where $0 \leq u \leq 1$. |  [sh_cdf_inv_theta.m](../sh/sh_cdf_inv_theta.m) |
| Inverse conditional CDF $`F^{-1}_{\Phi \| \theta_{\ast}}(u)`$ | Returns $\phi$ satisfying $`u = F_{\Phi \| \theta_{\ast}}(\phi)`$ where $0 \leq u \leq 1$ |  [sh_cdf_inv_phi_cond.m](../sh/sh_cdf_inv_phi_cond.m) |

Both the marginal and conditional CDF are differentiable w.r.t. $\theta$, and $\phi$ respectively, and their derivatives can be computed efficiently. The marginal CDF’s derivative is a weighted summation over the $L_D$ Legendre polynomials in $\theta$, and the conditional CDF’s derivative is weighted summation of a complex phasor of $\phi$ and a pre-computed table of $(L_D+1)^2$ associated Legendre polynomials in $\theta_{\ast}$. Therefore, their inverse CDF functions are amenable to bracketed Newton-Rhapson methods as the CDFs are monotonic, and their derivatives are inexpensive to compute. We can access both accept-reject and inverse-transform SH density sampling methods in the function [sh_pdf_sample.m](../sh/sh_pdf_sample.m). 

Let us consider the following run-time comparison between the two methods for sampling $N=500$ points over randomized densities:

```
max_odr = 6;
is_real = false;
dB_lim = [-120, 0];
rseed = 2341;
num_samples = 500;

% Generate randomized density
rng(1277);
C_pdf = sh_msq(sh_rand(floor(max_odr / 2), 1, is_real, true), is_real);
C_pdf = sh_nrm(C_pdf, 'Sum');

% Sample spherical coordinates from density
rng(rseed);
tic;
[theta_acceptRejectUniform, phi_acceptRejectUniform] = sh_pdf_sample(C_pdf, num_samples, 'acceptRejectUniform', is_real);
duration_acceptRejectUniform = toc

rng(rseed);
tic;
[theta_inverseTransform, phi_inverseTransform] = sh_pdf_sample(C_pdf, num_samples, 'inverseTransform', is_real);
duration_inverseTransform = toc

% Plotting
h_ar = sh_plt(C_pdf, 'mercator', is_real, 'disp_theta_phi', [theta_acceptRejectUniform, phi_acceptRejectUniform], 'disp_phase', false, 'dB_lim', dB_lim);
title( ['Accept / Reject Sampling Runtime: ', num2str(round(duration_acceptRejectUniform*1000)), ' ms' ], 'fontsize', 18);

h_inv = sh_plt(C_pdf, 'mercator', is_real, 'disp_theta_phi', [theta_inverseTransform, phi_inverseTransform], 'disp_phase', false, 'dB_lim', dB_lim);
title( ['Inverse Transform Sampling Runtime: ', num2str(round(duration_inverseTransform*1000)), ' ms'], 'fontsize', 18);
```

and the equivalent comparisons for increasing max-order expansions in the function [tst_sh_pdf_sample.m](../tst/tst_sh_pdf_sample.m):

```
tst_sh_pdf_sample('theta_phi', 6);
tst_sh_pdf_sample('theta_phi', 12);
tst_sh_pdf_sample('theta_phi', 18);
```

| Max-odr. Expansion| Accept / Reject Sampling |  Inverse Transform Sampling|  
 | :---: |  :---: |  :---: | 
| 6 | <img src="../figs/figs_pdf/sampling_acceptreject_theta_phi_odr_6.png" width="400"/> |  <img src="../figs/figs_pdf/sampling_invtrans_theta_phi_odr_6.png" width="400"/> |  
| 12 | <img src="../figs/figs_pdf/sampling_acceptreject_theta_phi_odr_12.png" width="400"/> |  <img src="../figs/figs_pdf/sampling_invtrans_theta_phi_odr_12.png" width="400"/> |  
| 18 | <img src="../figs/figs_pdf/sampling_acceptreject_theta_phi_odr_18.png" width="400"/> |  <img src="../figs/figs_pdf/sampling_invtrans_theta_phi_odr_18.png" width="400"/> |  

For an illustration, let us the forward and inverse marginal CDFs of SH density expansion coefficients `C_pdf` from the previous example over uniformly spaced co-latitude $\Theta$ and quantiles $u$:

```
% Compute forward CDF
N_fwd = 100;
theta_fwd = linspace(0, pi, N_fwd);
CDF_C = sh_cdf_theta(C_pdf, theta_fwd);

% Compute inverse CDF
N_inv = 11;
u = linspace(0, 1, N_inv)';
theta_CDF_inv = sh_cdf_inv_theta(C_pdf, u);

% Plotting
fontsize = 26;
h_cdf = figure;
h_cdf.Position = [100, 100, [500, 600] * 4/5];
plot(rad2deg(theta_fwd), CDF_C, '-', rad2deg(theta_CDF_inv), u, '*', 'linewidth', 4, 'markersize', 14); grid on; axis tight; 
h_lg = legend('$u = F_{\Theta}(\theta)$', '$\theta_* = F_{\Theta}^{-1}(u_*)$', ...
    'location', 'best', 'interpreter', 'latex');
set(h_lg, 'fontsize', fontsize );
xlabel('Co-latitude $\theta$ (Degree)', 'fontsize', fontsize, 'interpreter', 'latex');
ylabel('CDF $F_{\Theta}(\theta)$', 'fontsize', fontsize, 'interpreter', 'latex');
set(gca, 'fontsize', fontsize - 1);
title('Cumulative Distribution', 'fontsize', fontsize + 1, 'interpreter', 'latex');
```

<img src="../figs/figs_pdf/sample_cdf_inv.png" width="300"/>


where we can observe that CDFs tend to be smoother away from the poles as there’s more area to integrate. For $\theta$ near the poles where $\frac{d F_{\Theta}(\theta)}{d \theta} \sim 0$, the Newton-Rhapson method will over-shoot the co-latitude bounds at which we revert to the bisection method for bracketing.

Next, we apply our inverse CDF methods to efficiently compute so-called spherical sliced Wasserstein metrics and SH density displacement interpolations.

## Spherical Sliced Wasserstein Interpolation

The Wasserstein metric measures the minimum transport cost across all possible coupling between two input densities. The so-called spherical sliced Wasserstein-2 (SSW) distance between densities $`f_{\bf{D}_0}(\theta, \phi)`$, $`f_{\bf{D}_1}(\theta, \phi)`$ is an attractive variant for density functions on a sphere as they can be computed from projections onto uniformly distributed 2-dimensional great-circles. i.e. SSW integrates over 1-dimensional Wasserstein-2 distance $W_2^2$ between inverse marginal CDFs of rotated SH density expansions $`\bf{D}_0`$, $`\bf{D}_1`$ given by 

$$\textrm{SSW}_2^2(\bf{D}_0, \bf{D}_1) = \int_{\Omega} W_2^2( \bf{R}_{\Omega} \bf{D}_0, \bf{R}_{\Omega} \bf{D}_1) d \bf{R}_{\Omega}, \qquad  W_2^2(\bf{D}_0, \bf{D}_1) = \int_{u=0}^{1} \left \lvert  F_{\Theta}^{-1}(u | \bf{D}_0) - F_{\Theta}^{-1}(u | \bf{D}_1) \right \rvert^2 du, $$

which we numerically compute in the function [sh_pdf_dist.m](../sh/sh_pdf_dist.m). The SH rotation matrices $`\bf{R}_{\Omega} \in \mathbb{C}^{N_D \times N_D}`$ are uniformly sampled from the SO(3) group, and generated from the function [sh_rot_mat.m](../sh/sh_rot_mat.m). Each rotation aligns a great-circle’s normal vector to a point on a uniform spherical grid generated from the spherical Fibonacci spiral function [sh_grd_fib.m](../sh/sh_grd_fib.m) as shown in the following illustrations: 

|<img src="../figs/figs_pdf/shcoord.png" width="313"/>|<img src="../figs/figs_pdf/shgrid.png" width="400"/>|
| :---: |  :---: | 

For 1-dimensional Wasserstein interpolation at normalized time $t$ where $0 \leq t \leq 1$, under some  arbitrary rotation $\bf{R}_{\Omega}$, we desire a density function whose inverse CDF satisfies

$$\theta(u, \Omega, t) = (1-t) F_{\Theta}^{-1}(u |  \bf{R}_{\Omega} \bf{D}_0) - t F_{\Theta}^{-1}(u | \bf{R}_{\Omega} \bf{D}_1), $$

for the quantiles $u$ in $0 \leq u \leq 1$. Such a density $\bf{D}$ has a CDF that minimizes the squared residuals w.r.t. the quantiles $u$ following

$$\int_{u=0}^{1} \left \lvert F_{\Theta}(\theta(u, \Omega, t) | \bf{R}_{\Omega} \bf{D} ) - u \right \rvert^2 du,$$

which is ill-posed under a single rotation as the density can be freely rotated about the $\Omega$-axis as the CDF $F_{\Theta}(\theta)$ marginalizes over all of azimuth. Instead, we seek the density $\bf{D}$ that minimizes the SSW distance given by

$$\bf{D}_t = \textrm{arg min}_{\bf{D}} \int_{\Omega} \int_{u=0}^{1} \left \lvert F_{\Theta}(\theta(u, \Omega, t) | \bf{R}_{\Omega} \bf{D} ) - u \right \rvert^2 du \textrm{ } d \bf{R}_{\Omega},$$

which additionally integrates the squared residual quantiles over all rotations. The discretized version is implemented in the function [sh_pdf_transport.m](../sh/sh_pdf_transport.m), which further constrains $\bf{D}$ to be a normalized SOMS expansion as to ensure that $f_{\bf{D}}(\theta, \phi)$ is a valid density function. Let us walkthrough two applications in the remaining sections.


### Path Interpolation of Theoretical Densities

In geometric audio, moving acoustic source and reflection echo paths are semi well-behaved w.r.t a target receiver. In the absence of occluders and clipping, the direct acoustic path between source-receiver is continuous over time, as are image-source paths in an empty shoe-box room. Therefore, their densities must also adhere to continuous spatial-temporal evolution. 

Let us first consider the geodesic transport of some theoretical SH density presets defined in the function [sh_pdf_preset.m](../sh/sh_pdf_preset.m). i.e. for a pair of SH density presets, we compute their SSW interpolations at normalized times $t$:

```
max_odr = 8;
is_real = false;
ell = 3/4;
t = [0, 0.25, 0.5, 0.75, 1]; % Normalized time

C_pdf = sh_pdf_preset('FwdLeft', 'SqExp', max_odr, is_real, 'ell', ell);
D_pdf = sh_pdf_preset('FwdRight', 'SqExp', max_odr, is_real, 'ell', ell);
E_pdf = sh_pdf_transport(C_pdf, D_pdf, t, 'SlicedWass', is_real, ...
        'SW_N_C_fac', 12, 'SW_N_u', 12, 'SW_tol', 1e-8);

% Plotting
for i = 1:numel(t)
    sh_plt(E_pdf(:, :, i), 'mercator', is_real, 'dB_lim', [-48, 0], 'disp_phase', false, 'fig_pos', [0, 400],  'fig_size', [450, 300] * (0.75), ...
        'title_name_override', ['t = ', num2str(t(i))] );
end
```

which different preset SH density pairs can be specified through the wrapper function [tst_sh_pdf_transport.m](../tst/tst_sh_pdf_transport.m) as follows:

```
t =  [0.25, 0.5, 0.75];
enable_export = false;

% Left to Right
tst_sh_pdf_transport('SlicedWass', 'FwdLeft', 'SqExp', 'FwdRight', 'SqExp',  t, 'preset_title', 'Left to Right', 'enable_export', enable_export);

% Center to Left + Right
tst_sh_pdf_transport('SlicedWass', 'FwdCenter', 'SqExp', 'FwdCenter', 'SqExpLeftRight',  t, 'preset_title', 'Center to Left + Right', 'enable_export', enable_export);

% Center to Random
tst_sh_pdf_transport('SlicedWass', 'FwdCenter', 'SqExp', 'FwdCenter', 'DiracRandom', t, 'preset_title', 'Center to Random', 'enable_export', enable_export);

% Center to Uniform
%tst_sh_pdf_transport('SlicedWass', 'FwdCenter', 'SqExp', 'FwdCenter', 'Uniform',  t, 'preset_title', 'Center to Uniform', 'enable_export', enable_export);

% Random to Random
tst_sh_pdf_transport('SlicedWass', 'FwdCenter', 'DiracRandom', 'FwdCenter', 'DiracRandom',  t, 'rseed', 3561, 'preset_title', 'Random to Random', 'enable_export', enable_export);
```

| $t = 0$ | $t = 0.25$  | $t = 0.5$ | $t = 0.75$ |  $t = 1$ |  
 | :---: |  :---: |  :---: | :---: |  :---: | 
| <img src="../figs/figs_pdf/trans/FwdLeftSqExp_FwdRightSqExp_1.png" width="445"/> | <img src="../figs/figs_pdf/trans/FwdLeftSqExp_FwdRightSqExp_2.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdLeftSqExp_FwdRightSqExp_3.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdLeftSqExp_FwdRightSqExp_4.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdLeftSqExp_FwdRightSqExp_5.png" width="400"/> |
| <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterSqExpLeftRight_1.png" width="445"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterSqExpLeftRight_2.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterSqExpLeftRight_3.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterSqExpLeftRight_4.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterSqExpLeftRight_5.png" width="400"/> |
| <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterDiracRandom_1.png" width="445"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterDiracRandom_2.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterDiracRandom_3.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterDiracRandom_4.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterDiracRandom_5.png" width="400"/> |
| <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterUniform_1.png" width="445"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterUniform_2.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterUniform_3.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterUniform_4.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterSqExp_FwdCenterUniform_5.png" width="400"/> |
| <img src="../figs/figs_pdf/trans/FwdCenterDiracRandom_FwdCenterDiracRandom_1.png" width="445"/> | <img src="../figs/figs_pdf/trans/FwdCenterDiracRandom_FwdCenterDiracRandom_2.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterDiracRandom_FwdCenterDiracRandom_3.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterDiracRandom_FwdCenterDiracRandom_4.png" width="400"/> | <img src="../figs/figs_pdf/trans/FwdCenterDiracRandom_FwdCenterDiracRandom_5.png" width="400"/> |

We can observe that the Wasserstein barycenter densities at $t = 0.5$ are neither additive nor multiplicative mixtures of the preset pairs, but are geodesic medians of their transported masses. We give some physical interpretations and abductions to the illustrated cases:

* **Left to Right**: Although the barycenter is primarily uni-modal, its sharpness relative to the presets is not preserved. The spherical domain allows left mass to advect in multiple directions towards the right mass, which differs from a Cartesian domain. A SH rotation of the left density towards the right would have more accurately modeled a moving anechoic source.
* **Center to Left + Right**: The bifurcating mass would model either a coincident source-pair that has moved apart from each other, or a receiver in a distant far-field that approaches a separated source-pair. In both cases, the barycenter is remains correctly bimodal.
* **Center to Random**: The advecting mass follows a plausible diffusion process fluid dynamics.
* **Center to Uniform**: This follows the long-term horizon of smooth entropy decay.
* **Random to Random**: The entropy or relative entropy across time-steps is preserved.

Next, we evaluate interpolated densities of acoustic source and reflections of simulated SRIRs such as the image-source model.

### Path Interpolation of Simulated SRIR Densities

Let us generate SRIRs from SH expansion of the image-source model[^LUO_SHISM] via the function [sh_ism.m](../sh/sh_ism.m) from the case-study in the function [tst_sh_ism_transport.m](../tst/tst_sh_ism_transport.m). The room characteristics, end-point source / receiver coordinates, and SH max-order expansions are defined as follows:

```
max_src_odr = 1;	% Source max-order expansion
max_rec_odr = 8;	% Receiver max-order expansion
is_real = true;
T = 0.155;		% RIR Time (Sec) duration

l   = [7.   8    5];    % Room dimensions (m)

gamma_pos = ones(1,3) * (1/3); % Room reflection coefficients (+axis walls)
gamma_neg = ones(1,3) * (1/3); % Room reflection coefficients (-axis walls)

r   = [0.1  0.3  0.5];    % Receiver coordinates
s_C = [1    -1   0];      % Source's start-point coordinate,  left forward
s_D = [1     1   0];      % Source's end-point coordinate,  right forward
```

Let us compute the ground-truth SH-ISM SRIR expansions at the source’s start, mid, and end-points:

```
s_E = (s_C + s_D) / 2;       % Source's mid-point coordinates

% For 'proj_msq_mex', compute the mex-file for acceleration:
% codegen('sh_enc_proj_msq', '-o', 'sh/sh_enc_proj_msq_mex')

% Otherwise, use the following options
% varargin_ism = {'mode_enc', 'proj_msq', 'jitter_coord_bnd', [1 1] * 1e-3};

% Generate SH-ISM expansions
varargin_ism = {'mode_enc', 'proj_msq_mex', 'jitter_coord_bnd', [1 1] * 1e-3};

[C, t_C] = sh_ism(max_src_odr, max_rec_odr, is_real, T, s_C, r, l, gamma_pos, gamma_neg, varargin_ism{:});
[D, t_D] = sh_ism(max_src_odr, max_rec_odr, is_real, T, s_D, r, l, gamma_pos, gamma_neg, varargin_ism{:});
[E, t_E] = sh_ism(max_src_odr, max_rec_odr, is_real, T, s_E, r, l, gamma_pos, gamma_neg, varargin_ism{:});
```

The ground-truth densities are computed by integrating contributions of each image-source’s omni-directional component over a time-interval to each SH basis centered at the receiver:

```
% Compute SH density by integrating expansions in the specified time interval
t_lim = [0, inf];       % All time
% t_lim = [0, 0.05];    % Direct + Early reflections
% t_lim = [0.05, inf];  % Late reflections

t_C_idx = t_C >= min(t_lim) & t_C <= max(t_lim);
t_D_idx = t_D >= min(t_lim) & t_D <= max(t_lim);
t_E_idx = t_E >= min(t_lim) & t_E <= max(t_lim);

C_pdf = sum(squeeze(C(1, :, t_C_idx)), 2);
C_pdf = sh_nrm(C_pdf, 'Sum');

D_pdf = sum(squeeze(D(1, :, t_D_idx)), 2);
D_pdf = sh_nrm(D_pdf, 'Sum');

E_pdf = sum(squeeze(E(1, :, t_E_idx)), 2);
E_pdf = sh_nrm(E_pdf, 'Sum');
```

We can now compute the SSW barycenter interpolation at normalized time $t=0.5$ via the function [sh_pdf_transport.m](../sh/sh_pdf_transport.m), and compare the density to linear interpolation $`(1-t) f_{\bf{D}_0}(\theta, \phi) + t f_{\bf{D}_1}(\theta, \phi)`$ and product interpolation $`\left ( f_{\bf{D}_0}(\theta, \phi) \right )^{1-t}  \left ( f_{\bf{D}_1}(\theta, \phi) \right )^{t}`$ as follows:

```
% Compute interpolated densities
[E_pdf_linear] 	= sh_pdf_transport(C_pdf, D_pdf, 0.5, 'LinearInterp', is_real);
[E_pdf_geometric] 	= sh_pdf_transport(C_pdf, D_pdf, 0.5, 'GeometricInterp', is_real);
[E_pdf_wasserstein] 	= sh_pdf_transport(C_pdf, D_pdf, 0.5, 'SlicedWass', is_real);

% Plot Horizontal map
fontsize = 18;
varargin_sh_plt_horizontal = {'disp_phase', false, 'dB_lim', [-120, -20], 't', t_C, 'disp_xaxis_ker_size', 1024, 'fig_size', [500, 300] * (3/4), 'fontsize', fontsize};
h_RIR_left      = sh_plt(squeeze(C(1, :, :)), 'horizontal', is_real, varargin_sh_plt_horizontal{:}, 'title_name_override', 'SH-ISM Expansion (t = 0)', 'disp_cb', false);
h_RIR_center    = sh_plt(squeeze(E(1, :, :)), 'horizontal', is_real, varargin_sh_plt_horizontal{:}, 'title_name_override', 'SH-ISM Expansion (t = 0.5)', 'disp_ylabel', false, 'disp_yticks', false, 'disp_cb', false);
h_RIR_right     = sh_plt(squeeze(D(1, :, :)), 'horizontal', is_real, varargin_sh_plt_horizontal{:}, 'title_name_override', 'SH-ISM Expansion (t = 1)', 'disp_ylabel', false, 'disp_yticks', false,  'disp_cb', false);

% Plot density
varargin_sh_plt_density = {'disp_phase', false, 'dB_lim', [-38, 6], ...
    'fig_pos', [800, 100], 'fig_size', [500, 300] * (3/4), 'fontsize', fontsize};

h_density_left =    sh_plt(C_pdf, 'mercator', is_real, varargin_sh_plt_density{:}, 'title_name_override', 'RIR Start Density Mean', 'disp_cb', false);
h_density_center =  sh_plt(E_pdf, 'mercator', is_real, varargin_sh_plt_density{:}, 'title_name_override', 'RIR Center Density Mean', 'disp_cb', false, 'disp_ylabel', false, 'disp_yticks', false);
h_density_right =   sh_plt(D_pdf, 'mercator', is_real, varargin_sh_plt_density{:}, 'title_name_override',  'RIR End Density Mean', 'disp_ylabel', false, 'disp_yticks', false,  'disp_cb', false);

h_arithemtic    = sh_plt(E_pdf_linear, 'mercator', is_real, varargin_sh_plt_density{:}, 'title_name_override', 'Linear Density (t = 0.5)', 'disp_cb', false);
h_geometric     = sh_plt(E_pdf_geometric, 'mercator', is_real, varargin_sh_plt_density{:}, 'title_name_override', 'Product Density (t = 0.5)', 'disp_cb', false, 'disp_ylabel', false, 'disp_yticks', false);
h_barycentric   = sh_plt(E_pdf_wasserstein, 'mercator', is_real, varargin_sh_plt_density{:}, 'title_name_override', 'Wasserstein Density (t = 0.5)', 'disp_ylabel', false, 'disp_yticks', false,  'disp_cb', false);  
```

 |  <img src="../figs/figs_pdf/SRIR/RIR_left.png" width="441"/>  | <img src="../figs/figs_pdf/SRIR/RIR_center.png" width="400"/>  | <img src="../figs/figs_pdf/SRIR/RIR_right.png" width="400"/>  |  
| :---: |  :---: |  :---: 
 <img src="../figs/figs_pdf/SRIR/arithemtic_mean.png" width="441"/>  | <img src="../figs/figs_pdf/SRIR/geometric_mean.png" width="400"/>  | <img src="../figs/figs_pdf/SRIR/barycentric_mean.png" width="400"/>  |  

where the first row displays the ground-truth distribution of the SRIR’s acoustic source and image-source energy over the horizontal plane / time at the start-mid-end points. The second row shows the interpolated densities at the mid-point using only the end-point densities. We can observe that the SSW barycenter preserves the primary acoustic source’s sharpness and early reflections, unlike linear interpolation which produces bimodal density, and product interpolation which only preserved overlapping early reflections.

Last, we generate a denser line-path between the end-point coordinates, and compare their interpolations w.r.t. the SSW metric via the function [sh_pdf_dist.m](../sh/sh_pdf_dist.m):

```
% Generate path coordinates and normalized times
N = 11; % Number of points along line-path
t = linspace(0, 1, N)';
s_E = (1-t) * s_C + t * s_D; % Source position along path

% Track distances
d_linear = zeros(N, 1);
d_geometric = zeros(N, 1);
d_wasserstein = zeros(N, 1);

% Iterate over path
for n = 1:N

    % Generate RIR density along path
    [E, t_E] = sh_ism(max_src_odr, max_rec_odr, is_real, T, s_E(n,:), r, l, gamma_pos, gamma_neg, varargin_ism{:});
    t_E_idx = t_E >= min(t_lim) & t_E <= max(t_lim);

    E_pdf = sum(squeeze(E(1, :, t_E_idx)), 2);
    E_pdf = sh_nrm(E_pdf, 'Sum');

    [E_pdf_linear]      = sh_pdf_transport(C_pdf, D_pdf, t(n), 'LinearInterp', is_real);
    [E_pdf_geometric]   = sh_pdf_transport(C_pdf, D_pdf, t(n), 'GeometricInterp', is_real);
    [E_pdf_wasserstein] = sh_pdf_transport(C_pdf, D_pdf, t(n), 'SlicedWass', is_real);

    d_linear(n)         = sh_pdf_dist(E_pdf, E_pdf_linear, 'SlicedWasserstein2', is_real);
    d_geometric(n)      = sh_pdf_dist(E_pdf, E_pdf_geometric, 'SlicedWasserstein2', is_real);
    d_wasserstein(n)    = sh_pdf_dist(E_pdf, E_pdf_wasserstein, 'SlicedWasserstein2', is_real);
    
end

% Plot SSWs for interpolated densities
fontsize = 18;
h_fig = figure;
h_fig.Position = [100, 100, [550, 300] * (3/4)];
plot(t, d_linear, 'o-', t, d_geometric, 's-', t, d_wasserstein, '*-', 'linewidth', 1.5, 'MarkerSize', 12);
grid on; axis tight;
xlabel('Normalized Path Time $t$', 'fontsize', fontsize, 'interpreter', 'latex');
ylabel('$SSW_2^2(\bf{D}_t, \bf{D}_{t*})$', 'fontsize', fontsize, 'interpreter', 'latex');
ylim([-inf, max([max(d_linear), max(d_geometric), max(d_wasserstein)]) * 1.1]);
title('Wasserstein Distances across RIRs', 'fontsize', fontsize + 1);
set(gca, 'fontsize', fontsize - 1);
h_lg = legend('Linear', 'Product', 'Wasser.', 'location' ,'northwest');
set(h_lg, 'fontsize', fontsize - 1);

% Plot room, source, and receiver 
fontsize = 20;
h_fig_path = figure; 
h_fig_path.Position = [100, 100, [350, 225] * 1];
rectangle('Position', [-l(1)/2, -l(2)/2, l(1), l(2) ], 'Linewidth', 1.5 ); hold on;
plot(s_E(:, 1), s_E(:, 2), 'bx-', r(1), r(2), '*', 'linewidth', 1.5, 'MarkerSize', 12); hold on;
text(s_E(1, 1) + 0.15, s_E(1, 2) - 2.25, 't = 0 \rightarrow', 'HorizontalAlignment','left', 'fontsize', fontsize - 3)
% text(s_E(floor(N/2), 1) + 1, s_E(floor(N/2), 2) + 0.35, 't = 0.5', 'HorizontalAlignment', 'center', 'fontsize', fontsize - 3)
text(s_E(end, 1) + 0.15, s_E(end, 2) + 2.25, '\leftarrow t = 1', 'HorizontalAlignment','right', 'fontsize', fontsize - 3)
view(-90, 90)
set(gca, 'YDir','reverse')
grid on; 
xlabel('X Dim. (Meters)', 'fontsize', fontsize);
ylabel('Y Dim. (Meters)', 'fontsize', fontsize);
title('Room Config.', 'fontsize', fontsize);
h_lg_path = legend('Source Path', 'Receiver');
h_lg_path.Position = [0.325, 0.275, 0.4, 0.2];
set(h_lg_path, 'fontsize', fontsize - 1);
set(gca, 'fontsize', fontsize - 1);
```

| <img src="../figs/figs_pdf/SRIR/RIR_Wasserstein_room.png" width="366"/> | <img src="../figs/figs_pdf/SRIR/RIR_Wasserstein_dists.png" width="450"/>
| :---: |  :---: |

The line-path of the source is shown in the left figure, which tracks a moving source. The SSW distances are shown in the right figure for linear, product, and Wasserstein densities across the path (smaller values are better). We note that by integrating the SRIRs over their entire duration for the SH densities, we establish the worst-case performances. Future developments can consider tiled SH densities over the temporal domain, and its extension to the SSW metric.


[^ALLEN_ISM]: Allen, J. B., & Berkley, D. A. (1979). "Image method for efficiently simulating small‐room acoustics". The Journal of the Acoustical Society of America, 65(4), 943-950.

[^LUO_COV]: Luo, Y. (2021). [Spherical Harmonic Covariance and Magnitude Function Encodings for Beamformer Design](https://link.springer.com/article/10.1186/s13636-021-00230-7). EURASIP Journal on Audio, Speech, and Music Processing, 2021(1), 41.

[^LUO_SHISM]: Luo, Y., Kim, W. (2020). "Fast source-room-receiver acoustics modeling". In 2020 28th European Signal Processing Conference (EUSIPCO) (pp. 51-55). IEEE.

[^LEGENDRE_BOUND]: https://functions.wolfram.com/Polynomials/LegendreP2/21/ShowAll.html

[^HUANG_EDP]: Huang, P. and Abel, J.S., (2007, October). "Aspects of reverberation echo density". Audio Engineering Society Convention 123. Audio Engineering Society.