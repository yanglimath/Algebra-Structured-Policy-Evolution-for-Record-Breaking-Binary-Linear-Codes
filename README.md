# Generator Matrices for 365 Improved Binary Linear Codes

This repository provides the generator matrix data for the paper *"Algebra-Structured Policy Evolution for Record-Breaking Binary Linear Codes"*.

`generator_matrices_365_codes.txt` contains generator matrices for 365 binary linear codes improving the lower bounds in [G2026]. Each entry has header `#### No. i  [n, k, >=d]_2  vs  [n, k, d_table]_2`, where `>=d` is our lower bound and `d_table` is the lower bound in [G2026]. In particular, `No. 365` (`[246, 62, >=64]_2`) is certified with exact minimum distance `64` via the `Z_30`-reduced exhaustive CUDA certificate archived in `certificates/` (`cert_k62_36_z30_v2.cu` and `cert_K62_36_A100_Z30.log`), and entries `No. 325`–`No. 364` are derived from `No. 365` by subcode restriction, shortening, and puncturing.

We are continuously updating these records. We also note that some of these parameters have been independently obtained via different methods before or after the release of this repository, and more details will be provided in the next version. Feel free to contact us for discussion at yanglimath@163.com.

## Parameters Also Improved in Related Literature

Same minimum distance also obtained:

| Entry | Parameters | [G2026] | Related Literature |
| :--- | :--- | :---: | :--- |
| `No. 107` | `[173, 30, >=56]_2` | `55` | `[173, 30, 56]_2` in [ZYMTTZAZWL2026] |
| `No. 311` | `[229, 49, >=61]_2` | `60` | `[229, 49, 61]_2` in [D2026] |
| `No. 312` | `[230, 48, >=63]_2` | `62` | `[230, 48, 63]_2` in [D2026] |
| `No. 313` | `[230, 49, >=62]_2` | `61` | `[230, 49, 62]_2` in [D2026] |
| `No. 315` | `[231, 48, >=64]_2` | `63` | `[231, 48, 64]_2` in [D2026] |
| `No. 316` | `[231, 49, >=63]_2` | `62` | `[231, 49, 63]_2` in [D2026] |
| `No. 319` | `[232, 49, >=64]_2` | `63` | `[232, 49, 64]_2` in [D2026] |

Further improved over related literature:

| Entry | Parameters | [G2026] | Related Literature |
| :--- | :--- | :---: | :--- |
| `No. 97` | `[172, 30, >=56]_2` | `54` | `[172, 30, 55]_2` in [ZYMTTZAZWL2026] |
| `No. 121` | `[174, 36, >=53]_2` | `50` | `[174, 36, 51]_2` in [D2026] |
| `No. 128` | `[175, 36, >=54]_2` | `51` | `[175, 36, 52]_2` in [D2026] |

## Update Log

- **v1.1 (2026-12-31, 04:53 UTC+8)**: Added 46 improved binary linear codes (5 codes from `m = 51` and 41 codes derived from the A100-certified base code `No. 365` `[246, 62, 64]_2` via subcode, shortening, and puncturing; entries sorted by `(n, k)` in `generator_matrices_365_codes.txt`: `No. 1` `[102, 34, >=25]_2`, `No. 2` `[103, 34, >=26]_2`, `No. 3` `[105, 36, >=25]_2`, `No. 4` `[106, 36, >=26]_2`, `No. 5` `[107, 36, >=26]_2`, `No. 325` `[239, 56, >=63]_2`, `No. 326` `[239, 58, >=61]_2`, `No. 327` `[239, 60, >=59]_2`, `No. 328` `[240, 56, >=64]_2`, `No. 329` `[240, 57, >=63]_2`, `No. 330` `[240, 58, >=62]_2`, `No. 331` `[240, 59, >=61]_2`, `No. 332` `[240, 60, >=60]_2`, `No. 333` `[240, 61, >=59]_2`, `No. 334` `[241, 56, >=64]_2`, `No. 335` `[241, 57, >=64]_2`, `No. 336` `[241, 58, >=63]_2`, `No. 337` `[241, 59, >=62]_2`, `No. 338` `[241, 60, >=61]_2`, `No. 339` `[241, 61, >=60]_2`, `No. 340` `[241, 62, >=59]_2`, `No. 341` `[242, 56, >=64]_2`, `No. 342` `[242, 57, >=64]_2`, `No. 343` `[242, 58, >=64]_2`, `No. 344` `[242, 59, >=63]_2`, `No. 345` `[242, 60, >=62]_2`, `No. 346` `[242, 61, >=61]_2`, `No. 347` `[242, 62, >=60]_2`, `No. 348` `[243, 57, >=64]_2`, `No. 349` `[243, 58, >=64]_2`, `No. 350` `[243, 59, >=64]_2`, `No. 351` `[243, 60, >=63]_2`, `No. 352` `[243, 61, >=62]_2`, `No. 353` `[243, 62, >=61]_2`, `No. 354` `[244, 58, >=64]_2`, `No. 355` `[244, 59, >=64]_2`, `No. 356` `[244, 60, >=64]_2`, `No. 357` `[244, 61, >=63]_2`, `No. 358` `[244, 62, >=62]_2`, `No. 359` `[245, 59, >=64]_2`, `No. 360` `[245, 60, >=64]_2`, `No. 361` `[245, 61, >=64]_2`, `No. 362` `[245, 62, >=63]_2`, `No. 363` `[246, 60, >=64]_2`, `No. 364` `[246, 61, >=64]_2`, `No. 365` `[246, 62, >=64]_2`), bringing the total to 365 codes (`generator_matrices_365_codes.txt`). Added `certificates/` containing the `Z_30`-reduced exhaustive CUDA verifier and A100 certification log for `No. 365`.
- **v1.0 (2026-12-29)**: Initial release of 319 binary linear codes improving the lower bounds in [G2026] (`generator_matrices_319_codes.txt`).

## References

- [D2026] S. Duplichan, *"A database of binary cyclic codes of length up to 256, and 778 improved binary linear codes,"* preprint, arXiv:2612.07889v2, 2026.
- [G2026] M. Grassl, *"Bounds on the minimum distance of linear codes and quantum codes,"* online database, http://www.codetables.de, accessed Dec. 27, 2026 (new `v1.1` entries verified Dec. 31, 2026).
- [ZYMTTZAZWL2026] Z. Zhang, R. Yang, H. Ma, R. Tutunov, D. Tsaras, Z. Zhou, H. B. Ammar, Q. Zhang, J. Wang, and S. Li, *"Improved lower bounds on binary linear codes via graded Construction X, parity extensions, and shared-check puncturing,"* preprint, arXiv:2612.30175, 2026.
