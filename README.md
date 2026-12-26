# Maximal Tjurina line arrangements in the quadratic range

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 26 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

For every defect k = d − r ≥ 2, we prove the line-arrangement part of the Dimca–Sticlaru conjecture in all degrees d ≥ Ck² for an absolute C. The arrangements can be defined over the rationals.

[Sticlaru](https://arxiv.org/abs/2612.21035) proved the conjecture in all admissible degrees for k ≤ 40 and in additional ranges. The uniform quadratic bound here leaves intermediate degrees open in general.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

Run `python check.py` with Python 3 and NumPy to reproduce [the finite checks](checks.txt) of Jacobian ranks, cyclic interpolation and incidence conditions. The general theorems are proved in the paper.

## Problem and version links

[Dimca and Sticlaru, Conjecture 1.2](https://arxiv.org/pdf/1901.05915#page=3) · [Paper page](https://ghoulrabbit.github.io/maximal-tjurina-arrangements/) · [Version 1.0](https://github.com/GhoulRabbit/maximal-tjurina-arrangements/tree/v1.0) · [Citation](CITATION.cff)

For which degrees d and minimal Jacobian relation degrees r can a line arrangement attain the du Plessis–Wall upper bound on the total Tjurina number? Put k = d − r. For large k, sufficient degree thresholds are 2k² + O(k^{5/3}) for odd k and 7k²/2 + O(k^{5/3}) for even k. An independent construction gives an explicit bound for each k ≥ 5. Interpolation at ordinary double points allows all edges of a regular graph to be added at once.

平面上 d 条直线的雅可比关系最低次数为 r，令 k = d − r。对每个 k ≥ 2，我们在 d ≥ Ck² 的整个范围构造了达到 Tjurina 数上界的有理直线构型。此前全次数构造已覆盖 k ≤ 40。一般情形的中间区间仍有空缺。

Zirun Nie. Maximal Tjurina line arrangements in the quadratic range. Preprint, version 1.0, 26 December 2026. https://github.com/GhoulRabbit/maximal-tjurina-arrangements/tree/v1.0
