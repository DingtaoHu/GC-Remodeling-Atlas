# Selected methods and interpretation

Use [the input specification](INPUTS.md) to prepare data. All labels in the examples are prespecified. The analysis unit for composition and correlation is the specimen. If several specimens come from a single person, use a paired or clustered model appropriate to that design before making population-level claims.

## Epithelial composition and the HP-related index

* The four-state remodeling percentage divides the sum of four predefined states by all epithelial cells. The restricted percentage uses the same numerator and includes only the four states plus EMT/AP in the denominator. The six-state percentage adds two states to the numerator and uses all epithelial cells in the denominator. See [the label lists](../gcatlas/composition.py).
* For HP16, divide each gene count by the cell's full library size, multiply by 10,000 and take log(1 + x). Average the 16 normalized values in each cell. For each specimen, retain the median of those means, the six-state percentage and the median normalized LGALS3BP level. Standardize each feature across the supplied primary tumors with population standard deviation plus 1e−9. Average the three z-scores with equal weights. LGALS3BP also belongs to the 16-gene set.
* Sum STIME III, IV and V counts and divide by the total count across all five assigned modules. The two-sided Spearman test uses complete specimens. Its P value is nominal. The composite index is cohort-relative. Determine infection status independently.
* The 16-gene calculation requires transcriptome-wide library sizes. Do not apply it directly to targeted Xenium counts.

## Profile similarity and the four quadrants

[compare_profiles](../gcatlas/cnv.py) compares an eligible primary profile g with each metastatic profile m. At least 30 epithelial cells are required per specimen by default. Positions with absolute residuals above 0.03 are altered. Shared positions must be altered in both profiles and have the same sign.

1. Rescale each of the Pearson and cosine similarities from [−1, 1] to [0, 1]. The raw Pearson term is set to zero if either profile is constant.
2. Divide the shared count by the size of the altered union for Jaccard similarity and by the number of altered positions in m for coverage. An empty denominator yields zero for that term.
3. Project g onto m with coefficient a = (g · m) / (m · m). Alignment is 1 − min(‖g − a m‖ / ‖g‖, 1).
4. Combine the rescaled Pearson, rescaled cosine, Jaccard, coverage and alignment terms with weights 0.30, 0.15, 0.25, 0.20 and 0.10. Multiply the result by 0.5 for a < 0 or by 0.8 for a > 1.5.
5. For each metastasis, keep at most the first eight primaries scoring at least half the best score. Sort ties by primary ID. Normalize score² / log₂(rank + 2) over retained links, starting at rank one. Other weights are zero.
6. Average each primary's share across metastases, weighting by their epithelial cell counts. Multiply by 100. Eligible primaries with zero contribution remain in the analysis.

Split remodeling at its median and contribution at the 67th percentile of strictly positive values. Ties belong to the high side. Q1 through Q4 correspond to high/low, high/high, low/low and low/high, in remodeling/contribution order. This descriptive similarity measure depends on cohort composition. Links can span individuals and cannot establish ancestry or predict a patient's metastatic risk.

## Myeloid sensitivity analysis

The five-state fraction uses all myeloid cells in a specimen as the denominator. Compare Q4 with Q1 at a minimum of 1, 20, 50 or 100 myeloid cells, preserving the original quadrants. Report group sizes, means, the Q4 minus Q1 difference in percentage points and a two-sided asymptotic Mann–Whitney P value with continuity correction. A test requires at least three specimens per group. The Benjamini–Hochberg adjustment in this release covers only estimable tests among these four thresholds. The study used a wider family of 17 comparisons, so adjusted values have different interpretations.

## Spatial enrichment on one grid

[spatial_test](../gcatlas/spatial.py) starts with one endothelial, one myeloid and one epithelial score map on the same lattice. The intended worked example uses EC_RNASE1, Mph_SPP1 and Met_C2_LYZ. See [Xenium provenance](XENIUM.md).

* Use centered square windows with an integer half-width in grid steps. At a step of 8 µm and half-width of 64 µm, the window contains 17 × 17 potential centers. Require a tissue center, at least 10 measured positions and at least 15% coverage. Only tissue positions enter means.
* Convert the three local means separately to within-section ranks with a 501-point quantile grid. Take the geometric mean of the endothelial and myeloid ranks. For the joint test, average this score over up to 80,000 eligible centers.
* Hotspots start at the 99th percentile of the joint score with each component at least 0.80. The algorithm progressively relaxes these criteria until it finds 100 or more centers. The thresholds used are returned. Keep those centers fixed and average the epithelial ranks there.
* Shift the myeloid map for the joint test and shift only the epithelial map for the conditional test. Translations wrap around the bounding rectangle. The local windows themselves never wrap. Missing tissue is excluded. Retain shifts with at least 100 overlapping centers for the joint test or 50 for the conditional test. Inspect coverage, duplicate shifts and the small-grid offset flag.
* Report observed divided by mean null and a one-sided Monte Carlo P value of (1 + number of null statistics at least as large as observed) / (1 + valid draws). The default requests 500 random draws. An empty null yields missing inference. Check that enough distinct translations were feasible.

These are exploratory within-section comparisons. The example omits pair screening, multi-scale selection and the study-wide correction. Correct any larger screening family explicitly. Spatial dependence, edge effects and the tissue mask can affect the null. Adjacent signals do not demonstrate coexpression, physical contact, or replication across patients.
