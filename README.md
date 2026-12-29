# Input Dependence and Stability of Optimal Parallel Queries under a Bounded-Support Criterion

**Hualei Li** · Structure First B.4 · Paper I · Preprint v1.0.0

How much extra input dependence does parallelism cost? With 31 binary sources and a support budget of two, five successive answers cost 31 dependencies. Asking for all five at once costs 129. This paper determines the minimum for every batch schedule and measures how far a near-optimal table can be from an optimum.

**简介**　同样是五个问题，为什么一次问完比逐个提问多出 98 次输入依赖？本文给出满容量时任意分轮方式的最优成本，刻画单轮最优表，并研究成本略高于最优值时需要修改多少个表格位置。

[Read the PDF](paper/main.pdf) · [LaTeX](paper/main.tex) · [Audit and corrections 中文](docs/audit.md) · [Test log](checks.txt) · [File manifest](SHA256SUMS)

## Results

For support budget $K\ge2$, put $r=\lfloor\log_2(K+1)\rfloor$ and $g=r(2^q-1)$. A bit costs the number of source coordinates sufficient to determine it given its history and the receiver string. Costs add along the worst path. For batch sizes $p_i$ summing to $q$, with $t_i$ bits still to come after batch $i$, the minimum is

$$r\sum_i 2^{t_i}\big((p_i-1)2^{p_i}+1\big).$$

In one batch, equality means the ignored sets are nested with sizes $r(2^{q-i}-1)$ after reordering. With cost excess $\Delta$, three distances measure different aspects of stability.

| Distance to an optimal table | Bound | Scope |
| --- | --- | --- |
| Sum of absolute differences in sorted lengths | $3\Delta$ | Sharp |
| Smallest possible maximum row error | $2\Delta$ | Sharp |
| Smallest possible total number of changed entries | $(43/13)\Delta$ | Universal upper bound |

For two explicit 15-source schemes the ignored lengths are both 3, 3, 2, 0. The length distance is 5 in each, yet the total edit distances are **7 and 5**. See Section 5 and Appendix B. Appendix C proves the total-edit bound and identifies regimes with coefficient three, including $\Delta\le23r+2$. Whether three always suffices is open.

## Verification map

- [Batch schedules and finite test driver](run_checks.py) checks all 16 compositions of five and all 128 seven-source inputs.
- [Matrix checks](verification/B4_6) cover the completion model. [Explicit examples](verification/B4_13/B4_12/B4_11/B4_9) compare formulas, flips and matrices. [Parametric construction](verification/B4_13/B4_12/B4_11/B4_10) checks grouped truth tables.
- [Residual graph checks](verification/B4_13/B4_12) and [exact arithmetic](verification/B4_13) test intermediate estimates. The 28 nonnegative rational combinations in [weights.json](verification/B4_13/weights.json) are checked exactly. To regenerate multipliers in a separate copy, run `python -B verification/B4_13/arithmetic.py --generate`. Different solvers may return different valid multipliers.
- [Independent verification](verification/independent.py) uses only the standard library. It checks the identities on a basis, searches finite degree and repair cases, and recomputes the small examples. The proofs of the structural reductions are in the paper.

## Reproduce

From the repository root, use Python 3.10 or later with assertions enabled. The complete suite uses NumPy and SciPy. The reference run used Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0.

```sh
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
python3 -B run_checks.py
make paper
```

The driver recomputes the checks and compares archived outputs line by line. [checks.txt](checks.txt) records the top-level run. The manifest lists every other tracked file. Verify it before recompiling. The Makefile runs pdfLaTeX three times with a fixed timestamp. Use a TeX installation with Latin Modern, AMS, geometry, booktabs, microtype and hyperref. The bibliography is inline. PDF bytes can vary across TeX installations.

## Related work and citation

[Gerbner and Vizer](https://doi.org/10.1016/j.dam.2019.11.016) study round-limited combinatorial search. [Assadi, Chakrabarty and Khanna](https://doi.org/10.4230/LIPIcs.ESA.2021.7) study single element recovery under linear and OR queries. Here a class may certify a small set of nonzero patterns, and the quantity minimized is input dependence at fixed transcript length. The editing problem also relates to [nested matrices](https://doi.org/10.3390/a10030074) and [chain editing](https://arxiv.org/abs/2101.02476), here with prescribed target sizes. No priority claim is made.

Hualei Li (2026). *Input Dependence and Stability of Optimal Parallel Queries under a Bounded-Support Criterion*. Structure First B.4, preprint v1.0.0. See [CITATION.cff](CITATION.cff).

No DOI has been assigned. The [metadata worksheet](docs/zenodo.json) describes a paper preprint. The publication date and license await author approval. The manuscript includes an AI assistance statement. The technical audit does not constitute peer review.
