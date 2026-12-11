# New World-Record Qubit Stabilizer Codes (`[[n, k, d]]_2`) via Exact MacWilliams-Guided Search

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25095439.svg)](https://doi.org/10.5281/zenodo.25095439)

**Author:** Eugene Volokitin (`volokitineugene@gmail.com`)  
**Affiliation:** Saint Petersburg State University of Aerospace Instrumentation (SUAI), Saint Petersburg, Russia  
**Date:** December 11, 2026  
**Zenodo DOI (v1):** [10.5281/zenodo.25095439](https://doi.org/10.5281/zenodo.25095439) (Concept DOI: [10.5281/zenodo.25095438](https://doi.org/10.5281/zenodo.25095438))  
**License:** CC-BY-4.0 (manuscript & data) / MIT (verification scripts)

## Summary of Breakthrough Results

This repository and Zenodo archive provide complete, independently verified certificates for **6 mutually independent primary primitive qubit stabilizer codes** (plus **4 additional primitive family members**, improving **91 live entries** of Markus Grassl's `codetables.de/QECC` as of December 2026):

| Code `[[n, k, d]]_2` | Prior `codetables.de` | `r = n - k` | `(m, p, k_0)` | Frontier Impact |
|---|---:|---:|---|---|
| **`[[69, 47, 6]]_2`** | `[5, 7]` | 22 | `(23, 3, 11)` | Beats Grassl QC `[[69,47,5]]` |
| **`[[155, 135, 5]]_2`** | `[4, 6]` | 20 | `(31, 5, 10)` | **+25 beyond world `n_max = 130`** |
| **`[[164, 144, 5]]_2`** | `[4, 6]` | 20 | `(41, 4, 10)` | **+34 beyond world `n_max = 130`** |
| **`[[207, 185, 5]]_2`** | `[4, 6]` | 22 | `(23, 9, 11)` | **+21 beyond world `n_max = 186`** |
| **`[[210, 188, 5]]_2`** | `[4, 6]` | 22 | `(35, 6, 11)` | **+24 beyond world `n_max = 186`** |
| **`[[252, 228, 5]]_2`** | `[4, 6]` | 24 | `(63, 4, 12)` | Primitive `r = 24` Hermitian QC record |

Additional independently discovered primitive family members at `r = 22` (also reachable by dropping 1–2 circulant blocks from `[[207, 185, 5]]_2` or `[[210, 188, 5]]_2`): `[[140, 118, 5]]_2`, `[[161, 139, 5]]_2`, `[[175, 153, 5]]_2`, `[[184, 162, 5]]_2`.

## Quick Verification

### 1. Pure-Python Matrix-Level Exact Verifier (requires `numpy`, `scipy`)
```bash
python records/FINAL/verify_qecc_independent.py --calibrate
python records/FINAL/verify_qecc_independent.py records/FINAL/json/q2_n69_k47_d6.json --negative-test
python records/FINAL/verify_qecc_independent.py records/FINAL/json/q2_n164_k144_d5.json --negative-test
```

### 2. Magma Verification
```bash
magma records/FINAL/magma/verify_6_primary_records.m
magma records/FINAL/magma/verify_all_10_records.m
```

## Archive Contents
- `paper.pdf` & `paper.tex`: Complete arXiv preprint (`quant-ph` / `cs.IT`) with explicit generator polynomials.
- `records/FINAL/magma/`: Runnable Magma scripts for every code plus master verification scripts.
- `records/FINAL/json/`: Exact binary symplectic stabilizer matrices `[H_X | H_Z]` and polynomial metadata.
- `records/FINAL/matrices/`: Human-readable polynomial and `[H_X | H_Z]` text certificates.
- `records/FINAL/propagation_table_91_cells.{json,csv,md}`: All 91 constructively improved `codetables.de/QECC` entries (including explicit 0-based shortening coordinate sets).
- `records/FINAL/verify_qecc_independent.py` & `verification_log.txt`: Standalone matrix-level verifier and full verification log.
- `records/FINAL/SHA256SUMS.txt`: Cryptographic SHA-256 checksums for all artifacts.

## Zenodo Metadata
- **Keywords:** Quantum error-correcting codes, stabilizer codes, qubit codes, Hermitian self-orthogonal codes, quasi-cyclic codes, MacWilliams identity, codetables.de
- **Related identifiers:** Markus Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`https://www.codetables.de/QECC/`)
