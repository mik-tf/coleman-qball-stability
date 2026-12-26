# Certified Branch, Turning Point, and Vakhitov-Kolokolov Spectral Stability of Three-Dimensional Coleman Q-Balls

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-26. (DOI: [10.5281/zenodo.25643732](https://doi.org/10.5281/zenodo.25643732))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643732.svg)](https://doi.org/10.5281/zenodo.25643732)

We prove with computer assistance the complete stability diagram of the positive radial ground-state Q-ball branch in the three-dimensional sextic Coleman model for every coupling `gamma > 3/4`, establish the unique nondegenerate turning point `omega_c(gamma)` and absolute stability threshold `omega_abs(gamma) < omega_c(gamma)`, certify their values across couplings, and resolve the single-turning-point conjecture for the 3D cubic-quintic nonlinear Schrödinger mass curve.

## Main results

- **Unique turning point and stability diagram (Theorems 1.1-1.3):** For every `gamma > 3/4`, there are exactly two transition frequencies `omega_min < omega_abs < omega_c < 1`. The charge `Q(omega)` has a single nondegenerate minimum at `omega_c`, Q-balls satisfy `E < Q` on `(omega_min, omega_abs)`, are orbitally stable on `(omega_min, omega_c)`, and are unstable with an exponentially growing radial mode on `(omega_c, 1)`.
- **Certified values (Theorem 1.4):** For all `gamma > 3/4`, `omega_abs > 0.817570` and `omega_c > 0.917328`. At `gamma = 1`, `omega_abs in [0.872410338, 0.872410340]` and `omega_c in [0.941473853, 0.941473862]`.
- **Cubic-quintic NLS mass curve (Corollary 1.5):** The ground-state mass curve of `-Delta u + u - u^3 + nu u^5 = 0` on `R^3` has a unique critical point `nu_0 in [0.02554529, 0.02554531]`.
- **Certificates and checks:** Verified by zero-libm IEEE-754 binary64 C99 interval certifiers (`code/qball_cert.c`, `code/thinwall_cert.c`), an independent 260-bit `mpmath` cross-check (`code/mpcheck.py`, 2,916 tests, 0 violations), 6 paired sabotage controls (`code/run_all.sh`), and a 36,156-check Chebyshev-Lobatto boundary scan (`code/boundary_scan.py`).

## Contents

- `coleman-qball-stability.pdf` and `paper.md`: the research manuscript.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`, `fig_turning.png`).
- `figures/`: the manuscript figures (`fig1_phase.png`, `fig2_charge.png`, `fig3_profiles.png`, `make_figures.py`).
- `code/`: C99 interval certifiers (`qball_cert.c`, `thinwall_cert.c`, `iv.h`), verification scripts (`run_all.sh`, `replay.sh`, `mpcheck.py`, `boundary_scan.py`, `numeric_audit.py`), and `replay_record.txt`.
- `results/`: archived certificate transcripts (`sweep_1.txt`, `sweep_2.txt`, `sweep_3.txt`, `points.txt`, `brackets.txt`, `thinwall.txt`, `mpcheck.txt`, `residual_risk_audit_2026-12-25.txt`) and `SHA256SUMS`.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `ldd`, and Python 3 (with `mpmath` and `scipy`):

```bash
sh code/run_all.sh
```

`code/run_all.sh` compiles `code/qball_cert.c` and `code/thinwall_cert.c` at `-O2` and `-O0` with `-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`, audits both binaries for zero FMA, zero hardware square root, zero x87, and zero `libm`, confirms byte-identical `-O0` and `-O2` outputs matching `results/`, runs all 6 paired sabotage controls, runs `code/mpcheck.py`, and verifies `results/SHA256SUMS`.

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
