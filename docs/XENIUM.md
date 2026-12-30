# Public gastric tumor Xenium section

The study used **Gastric Patient 1, Tumor** from the public iSCALE benchmark. The underlying dataset is archived under [10.5281/zenodo.15164980](https://doi.org/10.5281/zenodo.15164980).

| Item | Meaning |
| --- | --- |
| 10x Genomics Xenium Human Multi-Tissue and Cancer Gene Panel V1 | 377 genes targeted in the assay |
| 214 shared genes | Features shared with the single-cell reference for the study's 11-state classification evaluation |
| 8 µm | Side length of a square bin in the aggregated expression data |

The analysis code referenced the tumor folder `human_gastric_Tumor_patient1` and the relative path below.

```text
MotherImage/cnts-truth-agg/radius0008-stride01-square/
```

The analysis read `cnts.tsv` (binned transcript counts) and `locs.tsv` (coordinates) and checked for `radius.txt`. The path describes the processed benchmark layout. The source archive may use a different layout. Ground-truth aggregates are distinct from model predictions and simulated daughter captures.

## Source articles

1. [Coleman et al., MISO](https://doi.org/10.1038/s41592-024-02574-2). See Fig. 3a for the gastric tissue and Methods for the original panel.
2. [iSCALE gastric cancer benchmark](https://doi.org/10.1038/s41592-025-02770-8). See Fig. 2a, Data availability and the [authors' repository](https://github.com/amesch441/iSCALE).

## Using another section

Prepare three spatially aligned score maps from an independently annotated reference, then build [grid.csv](INPUTS.md). Check the measured genes against your reference for each new assay. Keep physical spacing, masks and coordinate orientation consistent across all three maps. Do not pass the count matrix directly to the spatial test. This release starts downstream of mapping. The synthetic demo contains no measured Xenium data.
