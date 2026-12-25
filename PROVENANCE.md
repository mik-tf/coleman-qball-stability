# Provenance

This file records how the paper was made. Certificates and cross-checks can be repeated from `code/`.

## Timeline

| Date | Step |
|---|---|
| 2026-12-25 | Analytic reduction of the two-parameter $(\omega, \gamma)$ Coleman Q-ball family to a single rescaled profile curve $\mu \in (0, 3/4)$ and thin-wall energy/spectral-gap bounds |
| 2026-12-25 | Zero-libm binary64 C99 interval-arithmetic certifiers (`code/qball_cert.c`, `code/thinwall_cert.c`, `code/iv.h`), compiled at `-O2` and `-O0` with byte-identical outputs in `results/` and zero FMA, hardware square root, x87, or libm |
| 2026-12-25 | Independent 260-bit Taylor/mpmath cross-check (`code/mpcheck.py`, 2,916 tests, 0 violations) and decimal audit (`code/numeric_audit.py`) |
| 2026-12-25 | Residual-risk upgrades: strict `strtod` read-back outward decimal printing (`dirfmt`), 6 paired sabotage controls (`code/run_all.sh`), and 36,156-check Chebyshev-Lobatto adversarial boundary scan (`code/boundary_scan.py`, `results/residual_risk_audit_2026-12-25.txt`) |
| 2026-12-25 | Paper (`paper.md`), figures (`figures/`), and plain-language companion introduction (`intro/`), version 1.0 |
| 2026-12-25 | Independent cross-family AI referee rounds and writing review |
| 2026-12-25 | Release metadata staging |

## Not done

No human referee has examined the proof. Google Scholar, MathSciNet, zbMATH, and Lean Zulip were not consulted in the literature search. The boundary scan is a Chebyshev collocation check, not a proof. There is no Lean formalization. Quantum decay and gauge fields are not treated.

## Authorship

The author is Michaël Perreault. The use of AI is stated in the paper.
