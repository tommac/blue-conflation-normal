# Equivalence of best linear unbiased consolidation and Hill's conflation characterizes the normal distribution

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24908207.svg)](https://doi.org/10.5281/zenodo.24908207)

## Abstract

Let $X_1 \sim P_{\mu,\sigma_1}$ and $X_2 \sim P_{\mu,\sigma_2}$ be independent unbiased measurements of $\mu \in \mathbb{R}$ from a location-scale family $f_{\mu,\sigma}(x) = \sigma^{-1} f((x-\mu)/\sigma)$ with standardized baseline density $f$. Statistical theory provides two canonical consolidations of $(X_1, X_2)$: the Gauss–Markov best linear unbiased estimator $\hat{X}_{\mathrm{BLUE}}(\sigma_1,\sigma_2) = (\sigma_1^{-2} X_1 + \sigma_2^{-2} X_2)/(\sigma_1^{-2} + \sigma_2^{-2})$, which averages random variables by inverse variance, and Hill's conflation $\&(P_{\mu,\sigma_1}, P_{\mu,\sigma_2})$, whose density is proportional to $f_{\mu,\sigma_1}(x) f_{\mu,\sigma_2}(x)$ and minimizes Shannon information loss. Hill (2011) observed that when $f$ is standard normal, both consolidations yield the same law $\mathcal{N}(\mu, \sigma_1^2 \sigma_2^2 / (\sigma_1^2 + \sigma_2^2))$. We prove the converse under weak regularity: assuming only that $f \in C^0(\mathbb{R}) \cap L^\infty(\mathbb{R})$ is non-negative with mean $0$, variance $1$, $f(0) > 0$, and second derivative $f”(0)$ existing at the single point $x = 0$, coincidence of the two consolidated laws along even one sequence of diverging auxiliary scales $\sigma_2 = \tau_k \to +\infty$ at fixed $\sigma_1 = \sigma$ uniquely forces $f \in C^\infty(\mathbb{R})$ and $f_{\mu,\sigma}(x) = (2\pi)^{-1/2}\sigma^{-1} \exp(-(x-\mu)^2 / (2\sigma^2))$. We also establish the exact $O(\epsilon^2)$ weak discrepancy operator and $O(\epsilon^4)$ Kullback–Leibler divergence defect, derive $(2\pi)^{-1/2}$ by one-dimensional rational calculus, and construct explicit counterexamples proving every hypothesis is sharp.

## What was done

- A sample-size-two characterization of the normal law under minimal regularity (Theorem 2.1): for f in C^0(R) cap L^infty(R) with mean 0, variance 1, f(0) > 0, and Peano second derivative f''(0) at x = 0 alone, equality of the Gauss-Markov BLUE law and Hill's conflation along a single diverging scale sequence tau_k -> +infty forces f in C^infty(R) and f_{mu,sigma}(x) = (2 pi)^(-1/2) sigma^(-1) exp(-(x - mu)^2 / (2 sigma^2)), with normalization derived via one-dimensional rational integration.
- Exact high-noise perturbation theory and Kullback-Leibler defect (Theorem 2.2): proves the O(eps^2) weak discrepancy operator Delta_2[f](x) = (1/2)(f'' + 2 x f' + (2 + kappa(x^2 - 1)) f) pitting Ornstein-Uhlenbeck diffusion against origin likelihood curvature, and establishes the quartic asymptotic lim_{eps -> 0+} eps^(-4) D_KL(p_eps || q_eps) = (1/2) int (Delta_2[f]^2 / f) dx.
- Sharpness of every hypothesis (Proposition 2.3): constructs an explicit non-Gaussian polynomial-Gaussian density f_ce matching both the consolidated means and O(eps^2) consolidated variances of BLUE and conflation, alongside bivariate Student-t_nu and Cauchy counterexamples for independence and finite variance.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; ~1 second) checking 1D ray-ratio Gaussian normalization, rational completion of the square, ODE factorization, exact rational moments of f_ce, and the quartic KL divergence coefficient. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026blueconflation,
  author = {Maciejewski, Tom},
  title  = {Equivalence of best linear unbiased consolidation and {Hill}'s conflation characterizes the normal distribution},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24908207},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
