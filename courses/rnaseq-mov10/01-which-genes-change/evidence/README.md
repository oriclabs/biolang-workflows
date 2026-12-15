# Why the numbers differ

Measured on 15 December 2026 with DESeq2 1.50.2, PyDESeq2 0.7.0 and the 1.10 test build of BioLang.

`likelihood.py` asks, for every gene where two programs estimate a different variation (dispersion),
which value fits the counts better. All three programs maximise the same Cox-Reid adjusted likelihood.

| Compared with | Genes the same to 3 digits | Different | BioLang fits better | The other fits better |
|---|---|---|---|---|
| DESeq2 | 14,311 | 5,437 | 4,809 | 1 (by 0.000001) |
| PyDESeq2 | 19,588 | 160 | 24 | 130 |

The 130 genes are a rule, not a search: their counts vary no more than chance would make them, and
BioLang, like DESeq2, then uses the smallest dispersion.

For the likelihood ratio test, 1,500 genes were solved again with SciPy, with DESeq2's dispersions.
The median distance from that value is 7e-12 for BioLang and 0.007 for DESeq2, and 434 of DESeq2's
19,748 statistics are negative.
