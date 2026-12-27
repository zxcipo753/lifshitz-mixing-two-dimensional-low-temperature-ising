# The Lifshitz mixing exponent for the two-dimensional Ising model with plus boundary conditions

**Peiwei Wu and Qian Peng** · December 26, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Citation metadata](CITATION.cff)

## Result

Consider the zero-field nearest-neighbour Ising model on an $n\times n$ square with all exterior spins fixed at plus. Each site has an independent rate-one heat-bath clock. For every fixed finite $\beta>\beta_c$ and all sufficiently large $n$, Theorem 1.1 gives

$$
c_\beta n^2 \le t_{\mathrm{mix}}^+(1/4)
\le n^2\exp\!\left(C_\beta\sqrt{\log n\,\log\log n}\right).
$$

The upper bound holds for every initial state. The lower bound already holds from all minus. The bounds determine the exponent 2 and leave open an upper bound of order $n^2$ with a constant depending only on $\beta$.

## Reading the proof

- **Sections 2–8** compare spin updates near the interface with a block resampling under the equilibrium exterior law. The equilibrium input is the decorated contour representation in [Ganguly and Gheissari, *Polynomial mixing for 2D Ising with plus boundary conditions*](https://arxiv.org/abs/2611.31180). Section 2 specifies the precise statements used.
- **Sections 9–12** compare the marked cuts with a rounded Gaussian bridge, establish the weak Poincaré inequality, and pass from all minus to a warm initial law by a sequence of simultaneous comparisons.
- **Sections 13–14** give the independent lower bound, a bound on early passage between phases, and consequences for relaxation, entropy and autocorrelation. These sections can be read immediately after Section 1.
- **Appendices A–C** give examples of dependence at physical cuts and local stochastic order after a reset, then describe the finite checks.

## Build and check

From the repository root, build the self-contained source with [Tectonic](https://tectonic-typesetting.github.io/). Both figures and the bibliography are included in the source.

~~~sh
tectonic main.tex
~~~

Run each program with Python 3.8 or newer. Both use only the standard library.

~~~sh
python3 -I -B -W error verify.py
python3 -I -B -W error verify_lower.py
~~~

[The interface checks](verify.py) enumerate small domains and test the contour weights, pin comparisons, exposure histories and the two appendix examples. They also test a finite renewal law, rational Gaussian precision matrices and selected curve geometries. These calculations use integer and rational arithmetic.

[The lower-bound checks](verify_lower.py) test the scale inequalities through level 200, the grid crossing identity on all masks up to side four, and entropy-speed algebra for magnetization on squares of sides two and three. The logarithmic comparisons use floating point.

The proofs of the asymptotic estimates are analytic. The programs check finite cases and do not certify the mixing bounds or the external theorems.

## Citation and license

Peiwei Wu and Qian Peng. *The Lifshitz mixing exponent for the two-dimensional Ising model with plus boundary conditions*. Preprint, 2026. [Repository](https://github.com/zxcipo753/lifshitz-mixing-two-dimensional-low-temperature-ising).

Released under the [Creative Commons Attribution 4.0 International license](LICENSE).

## Lean 4 Companion Archive (`v1.0.1`)

`ising-lifshitz-lean4-v101.tar.gz` provides a partial Stage-1 Lean 4 formalization archive covering 107 verified structural root theorems (zero `sorry`, standard axioms only); the complete analytic proof remains in `main.tex` / `main.pdf`.
