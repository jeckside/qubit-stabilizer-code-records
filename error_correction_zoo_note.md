# Error Correction Zoo Submission Note: Record-Breaking Hermitian Quasi-Cyclic Qubit Stabilizer Codes

- **Proposed Entry / Update Target:** *Quasi-cyclic quantum codes* / *GF(4)-linear stabilizer codes* (Error Correction Zoo: `https://errorcorrectionzoo.org/`)
- **Author:** Eugene Volokitin (Saint Petersburg State University of Aerospace Instrumentation, SUAI; `volokitineugene@gmail.com`)
- **Date:** December 11, 2026

## Summary of Contribution
Using an exact 128-bit integer Shor–Laflamme / MacWilliams weight-enumerator oracle with cyclic orbit compression and multi-threaded Tabu Search over 1-generator Hermitian self-orthogonal quasi-cyclic $\mathbb{F}_4$-linear codes ($h(x) h^*(x) \mid x^m - 1$, $g(x) = (x^m - 1)/h(x)$, $f_0 = 1$), we construct six new mutually independent primitive qubit stabilizer codes strictly improving the best-known minimum distances in Grassl's `codetables.de/QECC` (December 2026):

- `[[69, 47, 6]]_2` (`m=23, p=3, k_0=11`, beating `[5, 7]`)
- `[[155, 135, 5]]_2` (`m=31, p=5, k_0=10`, beating `[4, 6]`, extending $r=20$ $n_{\max}=130$ by $+25$ qubits)
- `[[164, 144, 5]]_2` (`m=41, p=4, k_0=10`, beating `[4, 6]`, extending $r=20$ $n_{\max}=130$ by $+34$ qubits)
- `[[207, 185, 5]]_2` (`m=23, p=9, k_0=11`, beating `[4, 6]`, extending $r=22$ $n_{\max}=186$ by $+21$ qubits)
- `[[210, 188, 5]]_2` (`m=35, p=6, k_0=11`, beating `[4, 6]`, extending $r=22$ $n_{\max}=186$ by $+24$ qubits)
- `[[252, 228, 5]]_2` (`m=63, p=4, k_0=12`, beating `[4, 6]`)

Together with four smaller-index primitive family members (`[[140,118,5]]_2`, `[[161,139,5]]_2`, `[[175,153,5]]_2`, `[[184,162,5]]_2`) and constructive Rains puncture-code shortenings, subcodes, extensions, and pure puncturings, these constructions strictly improve **91** qubit parameter entries in `codetables.de/QECC`.

## Verification & Artifacts
All codes are pure, exactly verified by independent matrix-level enumeration of all $2^r$ binary symplectic stabilizers plus exact arbitrary-precision Krawtchouk MacWilliams transforms, cross-checked by syndrome meet-in-the-middle and negative tests, and accompanied by runnable Magma `.m` scripts and full SHA-256 checksums.
