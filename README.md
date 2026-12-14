# Equivalence of best linear unbiased consolidation and Hill's conflation characterizes the normal distribution

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25202760.svg)](https://doi.org/10.5281/zenodo.25202760)

## Abstract

Let $X_1 \sim P_{\mu,\sigma_1}$ and $X_2 \sim P_{\mu,\sigma_2}$ be independent unbiased measurements of $\mu \in \mathbb{R}$ from a location-scale family $f_{\mu,\sigma}(x) = \sigma^{-1} f((x-\mu)/\sigma)$ with standardized baseline density $f$. Two canonical consolidations of $(X_1, X_2)$ are the Gauss–Markov best linear unbiased estimator $\hat{X}_{\mathrm{BLUE}}(\sigma_1,\sigma_2) = (\sigma_1^{-2} X_1 + \sigma_2^{-2} X_2)/(\sigma_1^{-2} + \sigma_2^{-2})$ and Hill's conflation $\&(P_{\mu,\sigma_1}, P_{\mu,\sigma_2})$, whose density is proportional to $f_{\mu,\sigma_1}(x) f_{\mu,\sigma_2}(x)$ when integrable. Hill (2011) observed that for standard normal $f$, both yield $\mathcal{N}(\mu, \sigma_1^2 \sigma_2^2 / (\sigma_1^2 + \sigma_2^2))$ for all $\sigma_1, \sigma_2 > 0$. We prove the converse across all scale pairs—or along one sequence with vanishing scale ratio $\sigma/\tau_k \to 0$—assuming $f \in C^0(\mathbb{R}) \cap L^\infty(\mathbb{R})$ is non-negative with mean $0$, variance $1$, $f(0) > 0$, and a second-order Peano expansion at $x = 0$: coincidence of the consolidated laws (or $o((\sigma/\tau_k)^2)$ expectation agreement on $C_c^\infty(\mathbb{R})$) along $\sigma_2 = \tau_k \to +\infty$ at fixed $\sigma_1 = \sigma$ forces $f'(0) = 0$, $f \in C^\infty(\mathbb{R})$, and $f_{\mu,\sigma}(x) = (2\pi)^{-1/2}\sigma^{-1} \exp(-(x-\mu)^2 / (2\sigma^2))$. For positive $f \in C^2(\mathbb{R}) \cap L^\infty(\mathbb{R})$, we derive the $O(\epsilon)$ origin-slope and $O(\epsilon^2)$ weak defect expansion, prove pointwise convergence $\epsilon^{-2}(p_\epsilon - q_\epsilon) \to \Delta_2[f]$ when $f'(0) = 0$, and under $x^8$-integrability and $|(p_\epsilon - q_\epsilon)/q_\epsilon| \le M\epsilon^2(1 + x^4)$ establish an $O(\epsilon^4)$ Kullback–Leibler law. Finally, a positive $C^\infty$ non-Gaussian density matches consolidated means and variances through $1 - \epsilon^2 + o(\epsilon^2)$ while unconditionally satisfying the quartic Kullback–Leibler hypotheses.

## What was done

- Single-sequence weak characterization of the normal law (Theorem 2.1): for independent standardized location-scale measurements with f in C^0(R) cap L^infty(R), f(0) > 0, and a second-order Peano expansion at x = 0, expectation agreement between Gauss-Markov BLUE consolidation and Hill's conflation to o((sigma/tau_k)^2) against C_c^infty(R) test functions along one sequence tau_k -> +infty forces f'(0) = 0, f in C^infty(R), and Gaussianity.
- High-noise weak expansion, automatic pointwise remainder, and quartic Kullback-Leibler law (Theorem 2.2): for positive f in C^2(R) cap L^infty(R), proves the O(eps) origin-slope and O(eps^2) weak defect expansion, derives the fixed-x pointwise expansion p_eps(x) - q_eps(x) = eps^2 Delta_2[f](x) + o(eps^2) directly via dominated convergence, and under x^8-integrability and |z_eps(x)| <= M eps^2 (1 + x^4) proves lim eps^(-4) D_KL(p_eps || q_eps) = (1/2) int (Delta_2[f]^2 / f) dx.
- Explicit moment-matching counterexample and exact Q[u, eps^2] majorant table (Proposition 2.3): constructs a positive even C^infty density matching consolidated means for all eps > 0 and variances through 1 - eps^2 + o(eps^2), tabulates the 5 degree-grouped exact rational coefficient sums of its 43-term discrepancy numerator proving M_exact = 2730772647205579 / 123936768000000 < 23, and evaluates its limiting KL coefficient I_KL(f_ce) approx 0.0396897479.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (15 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking separable 1D Gaussian vs. 1D rational ray quadratures, symbolic Q[z,y,a,b] completion of the square, formal Q[x,y][[eps]]/(eps^3) and (d/dx+x)^2 operator identities, the 43-term Q[u,eps^2] discrepancy numerator and 5-row rational bound M < 23, and dual-grid numerical quadrature (analytical tail < 3.8e-37) with cancellation-free finite-eps KL diagnostics. |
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
  doi    = {10.5281/zenodo.25202760},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
