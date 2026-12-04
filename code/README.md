# Scripts for "Almost sure convergence of the eigenvalue distribution of heavy-tailed random matrices without a density assumption"

Repository: https://github.com/yspennstate/heavy-tailed-circular-law-almost-sure

Requires only the Python 3 standard library. Run with `python3 check_ingredients.py` (a few seconds).

## `check_ingredients.py`

Finite tests of three ingredients of the proofs. The script prints three lines, and an `AssertionError` if any test fails:

```
20000 complex Fourier comparisons passed.
50 rectangular integer matrices passed the exact row-distance check.
Truncation exponents checked at six alpha values.
```

1. **Fourier comparison (Lemma 3.2, Step 1).** For the complex lattice law with atoms 0 (mass 0.81), 1+2i (0.09),
   -2+i (0.08) and 10000-3i (0.02), truncated at |x| < 4, it checks
   |phi_xi(t)| <= 1 - (q^2/2)(1 - |phi_Y(t)|^2) at 20 000 random frequencies t in [-30,30]^2.
2. **Row distances (Lemma 2.1(c)).** For 50 random integer 4x6 matrices it checks, in exact rational arithmetic,
   that ((AA^*)^{-1})_{ii} = dist(R_i, R_{-i})^{-2}, computing the left side from Gram cofactors and the right side
   by Gram-Schmidt projection. Summing over i gives the negative second moment identity.
3. **Exponents (Section 6).** For alpha in {0.01, 0.1, 0.5, 1, 1.9, 1.999}, with K = 4/alpha, gamma = 1/64,
   eta = 1/(8 alpha), it checks K*gamma < eta < 1/alpha, 1 - K*alpha/2 = -1 and 2*alpha*eta < 1 - gamma.

These are finite checks of proof ingredients; they do not test the limit theorems.
