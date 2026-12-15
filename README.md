# Smooth laws and extreme values for consecutive prime bias coefficients

Robin Gounder and Samuel Schmidt · 15 December 2026 · Research preprint

[Paper](Gounder-Schmidt-Prime-Bias-Coefficients.pdf) · [LaTeX source](bias.tex) · [Version 1.0.0](https://github.com/Kohze/prime-bias-sawtooth/releases/tag/v1.0.0)

[Lemke Oliver and Soundararajan](https://arxiv.org/abs/1709.06168) asked about differentiability of the limiting distribution of the secondary coefficient in their proposed formula for consecutive primes. They also asked about large values and how the coefficients change with the prime modulus.

## Results

* Theorems 1 and 4 give smooth densities with near-exponential Fourier decay. The proof conditions on the real shift in a common model for the bias coefficient, the additive Fourier transform of Dedekind sums and the continuous normalized summatory totient error.
* Theorem 2 gives matching bounds of double-exponential order for both modular tails in a specified range. The lower bound for the maximum has leading constant $e^\gamma/2$. The upper bound with that leading constant is open.
* Theorem 3 identifies the correction when comparing the same residue index across congruent prime moduli.
* Corollary 8 gives a logarithmic convergence rate. Section 8 treats the integer Erdős–Shapiro error and joint laws for a family of generalized divisor errors.

The conclusions concern the secondary coefficients. The proposed asymptotic for actual consecutive prime counts remains conjectural. We do not obtain a matching lower tail for the totient error. The limiting triple in Section 2 is a coupling of distributions. The two modular statistics use the same residue.

## Reproduction

Run in this directory with Python 3.10 or later and the standard library.

```text
python -B verify_files.py
python -B verify.py
```

The first checks the distributed files against [SHA256SUMS](SHA256SUMS). The second runs ten exact finite checks described in [CHECKS.md](CHECKS.md), including the effect of retaining the factor two in the common coupling. The analytic proofs are in the manuscript. No Lean formalization is included.

Compile `bias.tex` twice with XeLaTeX, Times New Roman, newtxmath, fontspec and the standard packages listed in the preamble. Rebuilt PDFs may differ in metadata and font embedding.

OpenAI models assisted with research, writing and checks. This preprint has not undergone independent peer review.
