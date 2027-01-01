# Riemann-Inspired Computational Genomics — Pilot 01 Results
Run 2026-12-31 by Muse for Broderick Crawford. Seed 2027.

Method: purine/pyrimidine encoding (A/G=+1, C/T=-1); prime-position mean vs (a) 5,000 random position subsets, (b) 200 dinucleotide-preserving shuffles (Eulerian trail). Spectral periodogram top period reported.

| Dataset | Length | GC | Prime mean | p vs random | p vs dinuc shuffle |
|---|---|---|---|---|---|
| Synthetic iid | 20,000 | 0.426 | -0.032 | 0.114 | 0.114 |
| Synthetic planted prime signal (positive control) | 20,000 | 0.431 | 0.666 | 0.0002 | 0.005 |
| hg38 chr17 TP53 region (17:7,668,402-7,687,550, Ensembl GRCh38) | 19,149 | 0.494 | -0.021 | 0.535 | 0.527 |

Interpretation: pipeline validated — it detects a planted prime-position signal and correctly returns null on iid synthetic data. First real genomic region (TP53) shows no prime-position effect. This is expected under the null and is a useful baseline, not a failure. Next: multiple regions/chromosomes, alternative encodings, windowed analysis, matched controls before any tumor dataset work.

Files: pilot01.py, pilot01_results.json, tp53.fa
Boundary: exploratory methods research; no claim DNA follows RH; no clinical implications.

**DOI:** [10.5281/zenodo.25857327](https://doi.org/10.5281/zenodo.25857327)
