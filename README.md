# Generator Matrices for 319 Improved Binary Linear Codes

This repository provides the generator matrix data for the paper *"Algebra-Structured Policy Evolution for Record-Breaking Binary Linear Codes"*.

`generator_matrices_319_codes.txt` contains generator matrices for 319 binary linear codes improving the lower bounds in [G2026]. Each entry has header `#### No. i  [n, k, >=d]_2  vs  [n, k, d_table]_2`, where `>=d` is our lower bound and `d_table` is the lower bound in [G2026].

We are continuously updating these records. Feel free to contact us for discussion at yanglimath@163.com.

## Parameters Also Improved in Related Literature

Same minimum distance also obtained:

| Entry | Parameters | [G2026] | Related Literature |
| :--- | :--- | :---: | :--- |
| `No. 102` | `[173, 30, >=56]_2` | `55` | `[173, 30, 56]_2` in [ZYMTTZAZWL2026] |
| `No. 306` | `[229, 49, >=61]_2` | `60` | `[229, 49, 61]_2` in [D2026] |
| `No. 307` | `[230, 48, >=63]_2` | `62` | `[230, 48, 63]_2` in [D2026] |
| `No. 308` | `[230, 49, >=62]_2` | `61` | `[230, 49, 62]_2` in [D2026] |
| `No. 310` | `[231, 48, >=64]_2` | `63` | `[231, 48, 64]_2` in [D2026] |
| `No. 311` | `[231, 49, >=63]_2` | `62` | `[231, 49, 63]_2` in [D2026] |
| `No. 314` | `[232, 49, >=64]_2` | `63` | `[232, 49, 64]_2` in [D2026] |

Further improved over related literature:

| Entry | Parameters | [G2026] | Related Literature |
| :--- | :--- | :---: | :--- |
| `No. 92` | `[172, 30, >=56]_2` | `54` | `[172, 30, 55]_2` in [ZYMTTZAZWL2026] |
| `No. 116` | `[174, 36, >=53]_2` | `50` | `[174, 36, 51]_2` in [D2026] |
| `No. 123` | `[175, 36, >=54]_2` | `51` | `[175, 36, 52]_2` in [D2026] |

## Update Log

- **2026-12-29**: Initial release of 319 binary linear codes improving the lower bounds in [G2026].

## References

- [D2026] S. Duplichan, *"A database of binary cyclic codes of length up to 256, and 778 improved binary linear codes,"* preprint, arXiv:2612.07889v2, 2026.
- [G2026] M. Grassl, *"Bounds on the minimum distance of linear codes and quantum codes,"* online database, http://www.codetables.de, accessed Dec. 27, 2026.
- [ZYMTTZAZWL2026] Z. Zhang, R. Yang, H. Ma, R. Tutunov, D. Tsaras, Z. Zhou, H. B. Ammar, Q. Zhang, J. Wang, and S. Li, *"Improved lower bounds on binary linear codes via graded Construction X, parity extensions, and shared-check puncturing,"* preprint, arXiv:2612.30175, 2026.
