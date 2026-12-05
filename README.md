# Ramanujan's rational 1/π series modulo p⁴

Sumit Kumar Jha

This repository contains a mod p⁴ law for all 21 rational Ramanujan-type series for 1/π in the three hypergeometric families (½)³, (½)(⅓)(⅔) and (½)(¼)(¾). It also contains the transfer of the proof of Ramanujan's 1103 supercongruence ([zhao-1103-supercongruence](https://github.com/ramanujamath/zhao-1103-supercongruence)) to all of these series.

## The law

For a series Σ (An + B) aₙ zⁿ = C√d/π with aₙ = (½)ₙ(1/s)ₙ(1−1/s)ₙ/n!³, put S(p) = Σ_{n<p}(An + B) aₙ zⁿ. Then for every prime p ≥ 5 not dividing the denominator of z,

    S(p) ≡ B·χ(p)·p + c·p³·L(3−p, χ)   (mod p⁴),
    c = −κ_ℓ · z·A·D_ℓ(τ₀) / (√(1−z) · L(2, χ)),   κ_ℓ = γ_s · 240/(ℓ²−1).

(A is the slope and B the constant term, as in the manuscript. The older scripts `check_law.py` and `verify_inputs.py` use the reverse letters.)

The symbols are as follows.

- χ is the odd quadratic character attached to √d.
- ℓ = 4, 3, 2 is the level of the family with s = 2, 3, 4.
- γ_s = ½·(1/s)(1−1/s), so κ_ℓ = 2, 10/3, 15/2 for ℓ = 4, 3, 2.
- τ₀ is the CM point of the series.
- D_ℓ(τ) = 𝒢(ℓτ) − 𝒢(τ), with 𝒢(τ) = (Im τ)²/(4π²) Σ′ |m + nτ|⁻⁴.

For the 1103 series this gives c = −5/1089 (Zhao's constant). For (42n+5)/64ⁿ it gives c = −2, that is −p³E_{p−3} (Sun's conjecture, proved by Hu–Mao).

## Status

- **The law.** It is verified exactly for all 21 series and all good primes p < 140 (`data/law_table.csv`, `scripts/check_law.py`). The closed formula for c agrees with the fitted constants to 30 digits.
- **The proof.** Every series-dependent input of the 1103 proof is either proved, reduced to a classical identity, or verified, for all 21 series (`paper/all21.pdf`). These inputs are:
  - the Frobenius matrix and the weighted truncation;
  - the model with Γ₀(ℓ)-structure;
  - the Fricke isogeny and descent datum;
  - the CM eigenline;
  - the Eisenstein normalization;
  - the genus identity;
  - the finite endpoint.
- **What the result is conditional on.** Theorem 3 of `paper/all21.pdf` assumes the items still marked `AUTHOR-CHECK` in the 1103 paper. None of these depend on the series. Every series-dependent input is now settled: Section 4 writes out the exact Euler factors for 7n+1, 65n+8, 5n+1 and D = −60, and Section 5 checks the hypotheses of Chisholm–Deines–Long–Nebe–Swisher for all 21 series, so the Frobenius sign is χ(p)·p in every case (Bauer's series, with z = −1, via their Remark 2 or Mortenson's proof of (B.2)).

## Layout

| Path | Contents |
|---|---|
| `manuscript/main.tex`, `manuscript/main.pdf` | **Self-contained manuscript** (22 pp.): full proof for all 21 series, independent of the unrefereed 1103 preprint. Section 1.5 is a guide for the referee; Appendices A–C give the notation, a worked example at p = 13 and the list of machine checks |
| `scripts/referee_check.py` | **One script for the referee**: one check per numbered statement of the manuscript, in its notation (about a minute) |
| `paper/all21.tex`, `paper/all21.pdf` | Working summary: the law, the input table for levels 2, 3 and 4, and the status |
| `notes/` | Working notes: `step1_level4` (Frobenius matrix), `step2_level4` (model, Fricke, CM line), `step3_level4` (Eisenstein normalization), `levels34` (levels 3 and 4 combined) |
| `data/law_table.csv` | The 21 series with χ and the constant c |
| `data/c_formula_check.csv` | The closed formula for c against the fitted constants, with D_real and W |
| `scripts/check_law.py` | Exact check of the mod p⁴ law |
| `scripts/verify_inputs.py` | Checks of the weighted formula (exact), CM eigenline, genus identity, formula for c (numerical) and finite endpoints (exact) |
| `scripts/check_level4_frobenius.py` | The level-4 weighted formula on its own |

## Running

Python 3 with `sympy` and `mpmath`:

```sh
cd scripts
python3 referee_check.py          # every check named in Appendix C of the manuscript (about a minute)
python3 check_law.py 140        # the law, all 21 series, p < 140
python3 verify_inputs.py all    # all inputs (a few minutes)
```

## Prior results

- **Known cases.** Several individual congruences are already known:
  - (42n+5)/64ⁿ: Hu–Mao, Ramanujan J. 42 (2017).
  - (6n+1)/4ⁿ: Mao–Wen.
  - Bauer's (4n+1)(−1)ⁿ series.
  - Many level-3 and level-4 refinements were conjectured by Z.-W. Sun.

  What is new here is the uniform law with the explicit constant c, and the single argument that covers ordinary and supersingular primes.
- **The 1103 proof itself is unrefereed.** See its `REVISION_NOTES.md`.
