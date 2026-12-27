# Almost sure convergence of the eigenvalue distribution of heavy-tailed random matrices without a density assumption

[Paper (PDF)](main.pdf)

Yitzchak Shmalo, December 2026.

DOI: https://doi.org/10.5281/zenodo.24833542

Let X_n be an n x n matrix with independent entries distributed as a complex random variable xi with
t^alpha P(|xi| >= t) -> 1, 0 < alpha < 2, and an angular limit. Bordenave and Chafai stated, following Bordenave,
Caputo and Chafai, that the eigenvalue distribution of n^(-1/alpha) X_n converges in probability to a measure mu_alpha,
and almost surely when xi has a bounded density; they wrote that they believe the convergence is almost sure in
general. The paper proves this. The law of xi may have atoms, and the matrices for different n may be coupled
arbitrarily. The main new input is a polynomial lower bound on the least singular value of X_n + M whose failure
probability is O(n^(-h)) for any prescribed h, for every entry law that is not constant and has a finite moment of some
positive order. The paper also proves almost sure convergence of the eigenvalue distribution of X_n / a_n under the
regular-variation hypothesis of Bordenave, Caputo and Chafai alone, and notes that the tail constant 1 cannot be
dropped when the normalization is n^(-1/alpha).

## Files

- `main.tex`, `main.pdf`: the paper.
- `code/check_ingredients.py`: tests three finite ingredients of the proofs; see `code/README.md`. Python 3 standard
  library only.

## License

Text: CC BY 4.0. Code: MIT.
