# Maximal Tjurina line arrangements in the quadratic range

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 26 December 2026

[Paper](paper.pdf) · [XeLaTeX source](paper.tex) · [First edition](https://github.com/GhoulRabbit/maximal-tjurina-arrangements/tree/v1.0) · [Checksums](SHA256SUMS)

## The two ranges

For k = d − r ≥ 2 we prove the Dimca–Sticlaru line-arrangement conjecture for 2k ≤ d ≤ 5k − 4 and for d ≥ Ck². With the known small k cases this settles all degrees through 201.

[Version 1](https://github.com/GhoulRabbit/maximal-tjurina-arrangements/tree/v1.0) proved the quadratic range by adding the edges of regular graphs on ordinary double points. Version 2 proves a second range at the other end of the problem. It extends the interval of [Sticlaru, Theorem C](https://arxiv.org/abs/2612.21035) from 4k − 6 to 5k − 4. Some intermediate degrees remain open for k beyond 40.

## Integer verification of Proposition 2.1

Run `python third_hub.py` with Python 3.10 or later and assertions enabled. No external libraries are required. [The output](third_hub.txt) records a direct check through n = 95 and the finite affine inequalities for every n ≥ 96. Section 2 explains why the 86,400 residue classes cover the whole parameter range. To obtain an intercept c with finite excess j on y = 3x + c, use `python third_hub.py n j` with n = k − 2 and 0 ≤ j ≤ n.

## Further checks

Run `python check.py` with Python 3 and NumPy to reproduce [the examples](checks.txt) of Jacobian ranks, cyclic interpolation and incidence conditions in the first edition. Compile paper.tex with XeLaTeX until the references stabilize, using Times New Roman and TeX Gyre Termes Math. This edition contains no Lean formalization.

## Problem and version links

[Dimca and Sticlaru, Conjecture 1.2](https://arxiv.org/pdf/1901.05915#page=3) · [Paper page](https://ghoulrabbit.github.io/maximal-tjurina-arrangements/) · [Version 2.0](https://github.com/GhoulRabbit/maximal-tjurina-arrangements/tree/v2.0) · [Citation](CITATION.cff)

For which degrees d and minimal Jacobian relation degrees r can a line arrangement attain the du Plessis–Wall upper bound on the total Tjurina number? For large k, sufficient thresholds in the upper range are 2k² + O(k^{5/3}) for odd k and 7k²/2 + O(k^{5/3}) for even k. Interpolation on the branches allows an entire regular graph to be added at once. At the other end a third direction on a modified grid extends the interval starting at 2k, with a finite integer certificate valid for all k. The arrangements are rational.

平面上 d 条直线的雅可比关系最低次数为 r，令 k = d − r。第 2 版将从 2k 起的连续范围延伸到 5k − 4，连同 k ≤ 40 的已知结论，覆盖了所有 d ≤ 201 的情形。首版已证明 d ≥ Ck² 时存在达到 Tjurina 数上界的有理直线构型。中间次数仍有空缺。

Zirun Nie. Maximal Tjurina line arrangements in the quadratic range. Preprint, version 2.0, 26 December 2026. https://github.com/GhoulRabbit/maximal-tjurina-arrangements/tree/v2.0
