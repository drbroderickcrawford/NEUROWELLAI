# Riemann-Inspired Computational Genomics — Summary
Broderick Crawford, PhD. Pilots 01-03, Dec 31 2026.

Question: Do prime-indexed / spectral features reveal reproducible genomic structure beyond nucleotide composition and dinucleotide organization? (Exploratory; no assumption DNA follows RH.)

- Pilot 01: pipeline validated. Planted prime signal detected (p=0.0002); iid synthetic null (p=0.114); hg38 TP53 region null (p=0.54).
- Pilot 02: 10 cancer genes, forward/revcomp, GC controls. No signal after BH. SUPERSEDED: JSON-wrapper contamination prepended 5 spurious bases (20,005 vs 20,000), shifting prime coordinates.
- Pilot 03 (clean rerun): exact 20,000-base windows, zero ambiguous, 3 encodings + spectral + autocorrelation, 300 dinucleotide shuffles, BH across all 400 tests. Prime features: 1/200 survives (isolated TERT revcomp offset, q=0.049) = noise profile. Spectral: 0/80 survive. Autocorrelation: 80/120 survive (conventional local structure destroyed by shuffling).

Conclusion: no reproducible prime-indexed or spectral structure beyond composition/dinucleotide organization in this panel. Negative result, rigorously established. Next only if justified: independent regions/datasets, coding vs noncoding stratification, before any tumor classification.

**DOI:** [10.5281/zenodo.25857327](https://doi.org/10.5281/zenodo.25857327)
