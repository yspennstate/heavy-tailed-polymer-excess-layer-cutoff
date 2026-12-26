# The energy above a growing cutoff in heavy-tailed directed polymers

Zenodo: [doi:10.5281/zenodo.25011323](https://doi.org/10.5281/zenodo.25011323) (all versions).

Yitzchak Shmalo

For the (1+1)-dimensional directed polymer at fixed temperature in an environment with regularly varying tail of index alpha > 1 (the regimes lambda_n -> 0 and lambda_n -> lambda are non-empty only for alpha >= 2), we study the partition function Z^+_n of the energy above a growing level K. With lambda_n = n sqrt(nK) P(omega > K), we prove P(log Z^+_n > zK) ~ I(z) lambda_n with an explicit constant I(z) when lambda_n -> 0, and that (log Z^+_n)/K tends to 0, to a Poisson variational law, or to infinity as lambda_n tends to 0, to a positive constant, or to infinity. For K = n^r the critical exponent 3/(2 alpha - 1) is below 1/3 exactly when alpha > 5. For alpha > 6 capping at some K = n^r, r < 1/3, changes the full log partition function by o(n^(1/3)) in L^1; for 5 < alpha <= 6 this pathwise method fails. Fixed-temperature Airy asymptotics for alpha > 5 (Zygouras's Question 5) remain open.

- `main.tex`, [`main.pdf`](main.pdf): the paper.
- `code/check_constant.cpp`: the single-site probability with exact binomial kernels, against the constant I(z) (`data/constant.tsv`).
- `code/const2.cpp`: the closed form of I(z) against a two-dimensional quadrature, and the single-site ratio for larger K (`data/const2.out`).
- `code/exactsum.cpp`: the exact single-site sum of Remark 3.1 for a pure Pareto tail (`data/exactsum.out`).
- `code/corr.py`: the finite-size prediction from the local central limit prefactor (`data/corr.out`).
- `code/full_mc.cpp`: the full probability, exact for one exceedance and by Monte Carlo with exact chain expansion for two to eight (`data/full_mc.out`).
- `code/check_sparse.py`: the chain expansion of the partition function against direct evaluation on 256 small configurations (`data/exact_checks.txt`).

The C++ programs compile with `g++ -O2`; the Python scripts use the standard library only.
