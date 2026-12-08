# Equivalence of best linear unbiased consolidation and Hill's conflation characterizes the normal distribution

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24959703.svg)](https://doi.org/10.5281/zenodo.24959703)

## Abstract

Let $X_1 \sim P_{\mu,\sigma_1}$ and $X_2 \sim P_{\mu,\sigma_2}$ be independent unbiased measurements of $\mu \in \mathbb{R}$ from a location-scale family $f_{\mu,\sigma}(x) = \sigma^{-1} f((x-\mu)/\sigma)$ with standardized baseline density $f$. Statistical theory provides two canonical consolidations of $(X_1, X_2)$: the Gauss–Markov best linear unbiased estimator $\hat{X}_{\mathrm{BLUE}}(\sigma_1,\sigma_2) = (\sigma_1^{-2} X_1 + \sigma_2^{-2} X_2)/(\sigma_1^{-2} + \sigma_2^{-2})$ and Hill's conflation $\&(P_{\mu,\sigma_1}, P_{\mu,\sigma_2})$, whose density is proportional to $f_{\mu,\sigma_1}(x) f_{\mu,\sigma_2}(x)$. Hill (2011) observed that when $f$ is standard normal, both consolidations yield $\mathcal{N}(\mu, \sigma_1^2 \sigma_2^2 / (\sigma_1^2 + \sigma_2^2))$. We prove the converse under minimal point regularity: assuming only $f \in C^0(\mathbb{R}) \cap L^\infty(\mathbb{R})$ is non-negative with mean $0$, variance $1$, $f(0) > 0$, and a second-order Peano expansion at $x = 0$, coincidence of the two consolidated laws—or $o((\sigma/\tau_k)^2)$ expectation agreement on $C_c^\infty(\mathbb{R})$—along one sequence $\sigma_2 = \tau_k \to +\infty$ at fixed $\sigma_1 = \sigma$ forces $f'(0) = 0$, $f \in C^\infty(\mathbb{R})$, and $f_{\mu,\sigma}(x) = (2\pi)^{-1/2}\sigma^{-1} \exp(-(x-\mu)^2 / (2\sigma^2))$. For positive $f \in C^2(\mathbb{R}) \cap L^\infty(\mathbb{R})$, we derive the $O(\epsilon)$ origin-slope and $O(\epsilon^2)$ weak defect expansion and, under $x^8$-integrability and uniform relative-discrepancy bounds, an $O(\epsilon^4)$ Kullback–Leibler law. Finally, a positive $C^\infty$ non-Gaussian density matches consolidated means and $O(\epsilon^2)$ variances while unconditionally satisfying the quartic Kullback–Leibler hypotheses.

## What was done

- Sample-size-two characterization of the normal law under minimal regularity (Theorem 2.1): for f in C^0(R) cap L^infty(R) with mean 0, variance 1, f(0) > 0, and second-order Peano expansion at x = 0 alone, equality of the Gauss-Markov BLUE law and Hill's conflation along a single diverging auxiliary scale sequence tau_k -> +infty (or o((sigma/tau_k)^2) expectation agreement against C_c^infty(R) test functions) forces f'(0) = 0, f in C^infty(R), and f_{mu,sigma}(x) = (2 pi)^(-1/2) sigma^(-1) exp(-(x - mu)^2 / (2 sigma^2)), with normalization derived via one-dimensional rational integration.
- High-noise perturbation expansion and conditional quartic Kullback-Leibler law (Theorem 2.2): proves the O(eps) origin-slope term -(f'(0)/f(0)) int x psi f dx and O(eps^2) consolidation defect operator Delta_2[f] = (1/2)(f'' + 2 x f' + (2 + kappa(x^2 - 1)) f) against C_c^2(R) test functions, and—when f'(0) = 0, int x^8 f dx < infty, and |(p_eps - q_eps)/q_eps| <= M eps^2 (1 + x^4) uniformly on R x (0, eps_0)—proves lim_{eps -> 0+} eps^(-4) D_KL(p_eps || q_eps) = (1/2) int (Delta_2[f]^2 / f) dx via the global bound 0 <= (1 + z) log(1 + z) - z <= z^2 (z > -1).
- Insufficiency of second-order consolidated moment matching and unconditional KL verification (Proposition 2.3): constructs an explicit strictly positive C^infty non-Gaussian density f_ce matching both the consolidated means (0 for all eps > 0) and O(eps^2) consolidated variances (1 - eps^2 + o(eps^2)) of BLUE and conflation while unconditionally satisfying |z_eps(x)| <= 23 eps^2 (1 + x^4) on R x (0, 1/2) with non-vanishing quartic KL coefficient I_KL(f_ce) approx 0.0396897479.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (14 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic Q[z,y,a,b] completion of the square, formal power-series expansion over Q[x,y][[eps]]/(eps^3) and (d/dx + x)^2 factorization, 2D-to-1D Gaussian normalization, exact Q[u, eps^2] rational discrepancy identity and certified M <= 23 bound on f_ce, and O(eps^2) convergence of D_KL(p_eps || q_eps)/eps^4 to I_KL(f_ce). |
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
  doi    = {10.5281/zenodo.24959703},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
