# Generator Matrices for 408 Improved Binary Linear Codes

This repository provides the generator matrix data for the paper *"Algebra-Structured Policy Evolution for Record-Breaking Binary Linear Codes"*.

`generator_matrices_408_codes.txt` contains generator matrices for 408 binary linear codes improving the lower bounds in [G2026]. Each entry has header `#### No. i  [n, k, >=d]_2  vs  [n, k, d_table]_2`, where `>=d` is our lower bound and `d_table` is the lower bound in [G2026]. Verification files for `No. 339` (`[219, 63, 52]_2`), `No. 357` (`[234, 60, 60]_2`), `No. 403` (`[246, 62, 64]_2`), `No. 405` (`[246, 64, 60]_2`), and `No. 408` (`[247, 63, 64]_2`) are provided in `certificates/`.

We are continuously updating these records. We also note that some of these parameters have been independently obtained via different methods before or after the release of this repository, and more details will be provided in the next version. Feel free to contact us for discussion at yanglimath@163.com.

## Parameters Also Improved in Related Literature

Same minimum distance also obtained:

| Entry | Parameters | [G2026] | Related Literature |
| :--- | :--- | :---: | :--- |
| `No. 107` | `[173, 30, >=56]_2` | `55` | `[173, 30, 56]_2` in [ZYMTTZAZWL2026] |
| `No. 340` | `[229, 49, >=61]_2` | `60` | `[229, 49, 61]_2` in [D2026] |
| `No. 341` | `[230, 48, >=63]_2` | `62` | `[230, 48, 63]_2` in [D2026] |
| `No. 342` | `[230, 49, >=62]_2` | `61` | `[230, 49, 62]_2` in [D2026] |
| `No. 344` | `[231, 48, >=64]_2` | `63` | `[231, 48, 64]_2` in [D2026] |
| `No. 345` | `[231, 49, >=63]_2` | `62` | `[231, 49, 63]_2` in [D2026] |
| `No. 349` | `[232, 49, >=64]_2` | `63` | `[232, 49, 64]_2` in [D2026] |

Further improved over related literature:

| Entry | Parameters | [G2026] | Related Literature |
| :--- | :--- | :---: | :--- |
| `No. 97` | `[172, 30, >=56]_2` | `54` | `[172, 30, 55]_2` in [ZYMTTZAZWL2026] |
| `No. 121` | `[174, 36, >=53]_2` | `50` | `[174, 36, 51]_2` in [D2026] |
| `No. 128` | `[175, 36, >=54]_2` | `51` | `[175, 36, 52]_2` in [D2026] |

## Update Log

Entry numbers (`No. i`) refer to the current `generator_matrices_408_codes.txt` and are updated whenever new entries are inserted; each release snapshot remains permanently traceable via its commit link.

- **v1.2 (2027-01-01, 23:18 UTC+8)**: Added 43 improved binary linear codes (`No. 311`–`No. 339`, `No. 348`, `No. 352`, `No. 355`, `No. 357`, `No. 381`, `No. 388`, `No. 394`, `No. 399`–`No. 400`, `No. 404`–`No. 408`; commit [`8e33407`](https://github.com/yanglimath/Algebra-Structured-Policy-Evolution-for-Record-Breaking-Binary-Linear-Codes/commit/8e3340758faf2011f29b912ea0d7809919c8cb32)), bringing the total to 408 codes.
- **v1.1 (2026-12-31, 04:53 UTC+8)**: Added 46 improved binary linear codes (`No. 1`–`No. 5`, `No. 358`–`No. 380`, `No. 382`–`No. 387`, `No. 389`–`No. 393`, `No. 395`–`No. 398`, `No. 401`–`No. 403`; commit [`da70a62`](https://github.com/yanglimath/Algebra-Structured-Policy-Evolution-for-Record-Breaking-Binary-Linear-Codes/commit/da70a6220778e852d53eb60e325661e567187175)), bringing the total to 365 codes.
- **v1.0 (2026-12-29)**: Initial release of 319 improved binary linear codes (`No. 6`–`No. 310`, `No. 340`–`No. 347`, `No. 349`–`No. 351`, `No. 353`–`No. 354`, `No. 356`; commit [`c350aaa`](https://github.com/yanglimath/Algebra-Structured-Policy-Evolution-for-Record-Breaking-Binary-Linear-Codes/commit/c350aaa5c936bafd8a6447b3927875398ecca8a0)).

## References

- [D2026] S. Duplichan, *"A database of binary cyclic codes of length up to 256, and 778 improved binary linear codes,"* preprint, arXiv:2612.07889v2, 2026.
- [G2026] M. Grassl, *"Bounds on the minimum distance of linear codes and quantum codes,"* online database, http://www.codetables.de, accessed Dec. 27, 2026 (new `v1.1` entries verified Dec. 31, 2026; new `v1.2` entries verified Jan. 1, 2027).
- [ZYMTTZAZWL2026] Z. Zhang, R. Yang, H. Ma, R. Tutunov, D. Tsaras, Z. Zhou, H. B. Ammar, Q. Zhang, J. Wang, and S. Li, *"Improved lower bounds on binary linear codes via graded Construction X, parity extensions, and shared-check puncturing,"* preprint, arXiv:2612.30175, 2026.
