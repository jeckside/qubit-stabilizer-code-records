# New World-Record Qubit Stabilizer Codes `[[n, k, d]]_2` via Exact MacWilliams-Guided Search over Hermitian Quasi-Cyclic $\mathbb{F}_4$-Linear Codes

- **Author:** Eugene Volokitin (`volokitineugene@gmail.com`)
- **Affiliation:** Saint Petersburg State University of Aerospace Instrumentation (SUAI), Saint Petersburg, Russia
- **Date:** December 11, 2026
- **Live SOTA Baseline:** Markus Grassl's Quantum Error-Correcting Code Tables (`https://www.codetables.de/QECC/`, synchronized December 2026 across all 33,152 qubit cells $n \le 256$ plus 2024–2026 arXiv preprints)

---

## 1. Executive Summary

Using an exact 128-bit integer Shor–Laflamme / MacWilliams weight-enumerator oracle coupled with an orbit-compressed 24-thread Tabu Search engine over 1-generator Hermitian self-orthogonal quasi-cyclic (QC) $\mathbb{F}_4$-linear codes, we discovered and **100% exactly certified** **10 new primitive qubit stabilizer codes** strictly beating Markus Grassl's live world table `codetables.de/QECC`:

- **6 Mutually Independent Primary Primitive Qubit World Records** (none derivable from any existing table entry, any 2024–2026 publication, or any other code in our collection via subcode, extension, pure puncturing, or Rains puncture-code shortening):
  1. **`[[69, 47, 6]]_2`** — beats live `[5, 7] -> 6` (`r = 22`, `m = 23, p = 3, k_0 = 11`, pure, $N_{\log}(6) = 20{,}562$).
  2. **`[[155, 135, 5]]_2`** — beats live `[4, 6] -> 5` (`r = 20`, `m = 31, p = 5, k_0 = 10`, pure, **+25 qubits beyond prior world $n_{\max} = 130$** for $d=5$ at $r=20$).
  3. **`[[164, 144, 5]]_2`** — beats live `[4, 6] -> 5` (`r = 20`, `m = 41, p = 4, k_0 = 10`, pure, **+34 qubits beyond prior world $n_{\max} = 130$** for $d=5$ at $r=20$).
  4. **`[[207, 185, 5]]_2`** — beats live `[4, 6] -> 5` (`r = 22`, `m = 23, p = 9, k_0 = 11`, pure, **+21 qubits beyond prior world $n_{\max} = 186$** for $d=5$ at $r=22$).
  5. **`[[210, 188, 5]]_2`** — beats live `[4, 6] -> 5` (`r = 22`, `m = 35, p = 6, k_0 = 11`, pure, **+24 qubits beyond prior world $n_{\max} = 186$** for $d=5$ at $r=22$).
  6. **`[[252, 228, 5]]_2`** — beats live `[4, 6] -> 5` (`r = 24`, `m = 63, p = 4, k_0 = 12`, pure, $N_{\log}(5) = 119{,}448$).
- **4 Additional Independently Discovered Primitive Family Codes** (explicitly separated as smaller-index members of the `m = 23` and `m = 35` families that can also be recovered via block-dropping / Rains puncture-code shortening from our own `[[207, 185, 5]]_2` and `[[210, 188, 5]]_2`):
  - `[[140, 118, 5]]_2` (`m = 35, p = 4`), `[[161, 139, 5]]_2` (`m = 23, p = 7`), `[[175, 153, 5]]_2` (`m = 35, p = 5`), `[[184, 162, 5]]_2` (`m = 23, p = 8`).
- **91 Live `codetables.de/QECC` Entries Strictly Improved** via 100% constructive, explicitly verified propagation rules (Subcode, Extension, Pure Puncturing, and Rains Puncture-Code Shortening with explicit coordinate sets).

Every code passed **zero-trust triple certification**:
1. Exact 128-bit integer Rust orbit-level MacWilliams transform during search;
2. Completely independent matrix-level pure-Python verifier ([verify_qecc_independent.py](file:///c:/SCIENCE/quantum_record/records/FINAL/verify_qecc_independent.py)) enumerating all $2^{r}$ binary symplectic stabilizers directly from `(H_X, H_Z)` with arbitrary-precision `int` Krawtchouk transforms, cross-checked by syndrome Meet-in-the-Middle (MITM) and mandatory negative tests (`--negative-test`);
3. Bit-for-bit polynomial-to-matrix audit (`h(x) g(x) = x^m - 1` and exact `(H_X, H_Z)` reconstruction) + runnable **Magma `.m` scripts** ([verify_6_primary_records.m](file:///c:/SCIENCE/quantum_record/records/FINAL/magma/verify_6_primary_records.m), [verify_all_10_records.m](file:///c:/SCIENCE/quantum_record/records/FINAL/magma/verify_all_10_records.m)) + live `codetables.de/QECC.php` confirmation and arXiv novelty audit.

---

## 2. Verified Primitive Qubit World-Record Tables

### Table 1: Six Mutually Independent Primary Primitive Qubit World Records

| Code `[[n, k, d]]_2` | Live `codetables.de` | `r = n - k` | `(m, p, k_0)` | `d_pure` | Min Row Wt | `N_log(d_Q)` | `dim(P(C))` | Frontier Impact | Independent Proof |
|---|---:|---:|---|---:|---:|---:|---:|---|---|
| **`[[69, 47, 6]]_2`** | `[5, 7]` | 22 | `(23, 3, 11)` | 6 | 42 | 20,562 | 3 | Beats Grassl QC `[[69,47,5]]` | `MacWilliams + MITM(<=5)` (`2.97s`) |
| **`[[155, 135, 5]]_2`** | `[4, 6]` | 20 | `(31, 5, 10)` | 5 | 102 | 165,912 | 55 | **+25 beyond world `n_max=130`** | `MacWilliams + MITM` (`7.04s`) |
| **`[[164, 144, 5]]_2`** | `[4, 6]` | 20 | `(41, 4, 10)` | 5 | 112 | 215,496 | 64 | **+34 beyond world `n_max=130`** | `MacWilliams + MITM` (`6.65s`) |
| **`[[207, 185, 5]]_2`** | `[4, 6]` | 22 | `(23, 9, 11)` | 5 | 150 | 175,398 | 86 | **+21 beyond world `n_max=186`** | `Matrix MacWilliams` (`2.44s`) |
| **`[[210, 188, 5]]_2`** | `[4, 6]` | 22 | `(35, 6, 11)` | 5 | 152 | 184,695 | 89 | **+24 beyond world `n_max=186`** | `Matrix MacWilliams` (`2.68s`) |
| **`[[252, 228, 5]]_2`** | `[4, 6]` | 24 | `(63, 4, 12)` | 5 | 174 | 119,448 | 113 | Primitive `r=24` QC record | `Matrix MacWilliams` (`12.41s`) |

### Table 2: Four Additional Independently Discovered Primitive Family Members (Transparently Separated)

| Code `[[n, k, d]]_2` | Live `codetables.de` | `r = n - k` | `(m, p, k_0)` | `d_pure` | Min Row Wt | `N_log(d_Q)` | `dim(P(C))` | Relation to Primary Set | Independent Proof |
|---|---:|---:|---|---:|---:|---:|---:|---|---|
| `[[140, 118, 5]]_2` | `[4, 6]` | 22 | `(35, 4, 11)` | 5 | 102 | 23,100 | 25 | Reachable via 2-block drop from `[[210,188,5]]` | `MacWilliams + MITM` (`7.46s`) |
| `[[161, 139, 5]]_2` | `[4, 6]` | 22 | `(23, 7, 11)` | 5 | 116 | 50,715 | 40 | Reachable via 2-block drop from `[[207,185,5]]` | `MacWilliams + MITM` (`8.58s`) |
| `[[175, 153, 5]]_2` | `[4, 6]` | 22 | `(35, 5, 11)` | 5 | 134 | 79,170 | 57 | Reachable via 1-block drop from `[[210,188,5]]` | `Matrix MacWilliams` (`7.23s`) |
| `[[184, 162, 5]]_2` | `[4, 6]` | 22 | `(23, 8, 11)` | 5 | 132 | 100,395 | 63 | Reachable via 1-block drop from `[[207,185,5]]` | `Matrix MacWilliams` (`6.73s`) |

---

## 3. Explicit Generator Polynomials for the 6 Primary Codes

All polynomials are over $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$, encoded as ascending-degree coefficient strings $c_0 c_1 \dots c_{\deg}$ using alphabet `{0, 1, w, W}` where `w` $= \omega$ and `W` $= \omega^2$. In every case $h(x) g(x) = x^m - 1$ over $\mathbb{F}_4$, $\gcd(h, h^*) = 1$, and the $[pm, k_0]_4$ Hermitian self-orthogonal code is generated by the $k_0$ cyclic shifts of $(g f_0, g f_1, \dots, g f_{p-1}) \bmod (x^m - 1)$.

1. **`[[69, 47, 6]]_2`** ($m=23, p=3, k_0=11$):
   - `h = 110001110101`
   - `g = 1111100100101`
   - `f_0 = 1`, `f_1 = 100ww1001`, `f_2 = 1WwW000w01`
2. **`[[155, 135, 5]]_2`** ($m=31, p=5, k_0=10$):
   - `h = 10101110011`
   - `g = 1010010010101101001111`
   - `f_0 = 1`, `f_1 = W11WwW1`, `f_2 = WW0wW1`, `f_3 = w0WW0w1`, `f_4 = 1110Ww01`
3. **`[[164, 144, 5]]_2`** ($m=41, p=4, k_0=10$):
   - `h = 10Ww010wW01`
   - `g = 10Www1w1wWw110W11W011wWw1w1wwW01`
   - `f_0 = 1`, `f_1 = 10wwW01`, `f_2 = www11Ww1`, `f_3 = w10w0101`
4. **`[[207, 185, 5]]_2`** ($m=23, p=9, k_0=11$):
   - `h = 110001110101`
   - `g = 1111100100101`
   - `f_0 = 1`, `f_1 = 101w1w011`, `f_2 = 1WWW1ww0W1`, `f_3 = Ww101WW11`, `f_4 = w1w0W1`, `f_5 = W0ww1www01`, `f_6 = 1WW0W0ww11`, `f_7 = wWw10w01`, `f_8 = W00ww1W11`
5. **`[[210, 188, 5]]_2`** ($m=35, p=6, k_0=11$):
   - `h = 1w1ww0w0w011`
   - `g = 1wwWw0wwWw10Ww1WW0w11W111`
   - `f_0 = 1`, `f_1 = ww10w0W01`, `f_2 = 111W101`, `f_3 = WWw0w1W01`, `f_4 = w10001W1`, `f_5 = w1W0WWW001`
6. **`[[252, 228, 5]]_2`** ($m=63, p=4, k_0=12$):
   - `h = 10W0wW1011wW1`
   - `g = 10W00W00w0wWww00W00w1W10010W111www111Ww01wWWWWww00W1`
   - `f_0 = 1`, `f_1 = w0wW1WW01`, `f_2 = w0WWww11`, `f_3 = 1ww1ww1ww1`

---

## 4. Honest Account of All Four Engines & Negative Results

To maintain complete scientific transparency, we also document the search tracks that did **not** improve live `codetables.de/QECC`:
- **Engine 3/4 (Sparse 2-Block CSS: GB, BB, and Non-Abelian 2BGA over 46 groups + 28 BB groups):** Screened 25.04 million CSS codes in Rust -> `0` improvements over non-CSS `codetables.de` bounds.
- **Engine 2A (Universal Canonical Symplectic Manifold Tabu Search, `symp-tabu`):** Calibrated 120/120 and rediscovered `[[11, 1, 5]]_2` from noise in `0.11s`, reached `best_E = 12..30` near-misses on `[[27,18,>=4]]`, `[[23,9,>=5]]`, `[[55,33,>=6]]`, `[[69,46,>=6]]`, but did not hit `E = 0`.
- **Engine 2B (Self-Dual Graph Codes `[[n, 0, d]]_2` with Exact 3-Basis Pauli BZ):** Rediscovered `[[20, 0, 8]]_2` in `0.03s`; exhaustively scanned 1-circulants `n = 31..41` and all $2^{24} = 16{,}777{,}216$ `Cayley(7x7)` (`n = 49`) graphs in `94.58s`, achieving `best_d = 13` (tying SOTA, proving no `d >= 14` exists in `Cayley(7x7)`).
- **Engine 1A (`herm-mw`) on `r = 12, 16, 18`:** Tested 32 optimal frontier targets up to 161M exact MacWilliams evaluations each; all `r = 12, 16, 18` targets remained tightly saturated at current `codetables.de` bounds.
- **Why Engine 1A (`herm-mw`) broke through at `r = 20, 22, 24`:** Evaluating the **exact** Shor–Laflamme / MacWilliams dual weight enumerator $A_j^\perp = 4^{-k_0}\sum_i A_i K_j(i; n, 4)$ from the precomputed orbit-weight matrix costs $O(4^{k_0}/(3m))$ independent of $n$ and $d_Q$, allowing up to $1.7 \times 10^7$ exact quantum distance evaluations in 20 seconds across 24 threads — directly conquering lengths $n \in [69, 252]$ where general minimum-weight solvers (BZ/MIP/ISD) become intractable.

---

## 5. Constructive Propagation Impact (`91` Live `codetables.de/QECC` Cells)

Every derived code in our propagation table ([propagation_table_91_cells.md](file:///c:/SCIENCE/quantum_record/records/FINAL/propagation_table_91_cells.md)) uses strictly valid, explicitly verified constructions:
- **Subcode:** `[[n, k, d]] -> [[n, k-b, >= d]]`
- **Extension:** `[[n, k, d]] -> [[n+a, k, >= d]]`
- **Pure Puncturing:** `[[n, k, d]] -> [[n-1, k+1, >= d-1]]` (all 10 codes are pure)
- **Constructive Rains Puncture-Code Shortening (Rains 1999):** Computing the exact binary puncture code $P(C) \subseteq \mathbb{F}_2^n$ via `gf2_nullspace`, verifying Hermitian self-orthogonality on $\operatorname{supp}(u)$ for explicit vectors $u \in P(C)$, and storing all 0-based `drop_indices` in [propagation_table_91_cells.json](file:///c:/SCIENCE/quantum_record/records/FINAL/propagation_table_91_cells.json).

Across our 6 primary codes (`dim(P(C))` $= 3, 55, 64, 86, 89, 113$) and 4 family codes, **91 live `codetables.de/QECC` entries** are strictly improved (`+1` in distance): 2 entries at `d = 6` (`n = 69, k = 46..47`) and 89 entries at `d = 5` spanning `n = 133..253, r = 20..27`.

---

## 6. Artifact Inventory

- **Magma Verification Scripts:** `c:/SCIENCE/quantum_record/records/FINAL/magma/` (`verify_6_primary_records.m`, `verify_all_10_records.m`, and 10 individual `q2_n*_k*_d*.m` files)
- **JSON Certificates & Stabilizer Matrices:** `c:/SCIENCE/quantum_record/records/FINAL/json/` and `records/FINAL/matrices/`
- **Independent Pure-Python Verifier & Full Log:** [verify_qecc_independent.py](file:///c:/SCIENCE/quantum_record/records/FINAL/verify_qecc_independent.py) and [verification_log.txt](file:///c:/SCIENCE/quantum_record/records/FINAL/verification_log.txt)
- **Constructive Propagation Table (91 cells):** [propagation_table_91_cells.json](file:///c:/SCIENCE/quantum_record/records/FINAL/propagation_table_91_cells.json), [propagation_table_91_cells.csv](file:///c:/SCIENCE/quantum_record/records/FINAL/propagation_table_91_cells.csv), [propagation_table_91_cells.md](file:///c:/SCIENCE/quantum_record/records/FINAL/propagation_table_91_cells.md)
- **arXiv Manuscript & Tarball:** [paper.tex](file:///c:/SCIENCE/quantum_record/arxiv_draft/paper.tex), [paper.pdf](file:///c:/SCIENCE/quantum_record/arxiv_draft/paper.pdf), [arxiv_submission.tar.gz](file:///c:/SCIENCE/quantum_record/arxiv_draft/arxiv_submission.tar.gz)
- **Submission Bundle:** `c:/SCIENCE/quantum_record/submission_bundle/` (`email_markus_grassl.txt`, `github_zenodo_README.md`, `error_correction_zoo_note.md`, `zenodo_release.zip`)
- **Cryptographic Checksums:** [SHA256SUMS.txt](file:///c:/SCIENCE/quantum_record/records/FINAL/SHA256SUMS.txt)
