# Gastric cancer | epithelial remodeling and myeloid heterogeneity

Selected Python methods for **A single-cell and spatial atlas of *Helicobacter pylori*–associated epithelial remodeling and myeloid heterogeneity in primary and metastatic gastric cancer**.

Run the example with synthetic data, then replace individual tables with your own annotated data. The functions start from cell-state counts, selected raw gene counts, aligned specimen-level copy-number residuals or spatial score maps. Each analysis can be used separately. No network access, GPU, Jupyter server or external dataset is required to run the demo after installation.

| Figure | Question | Entry point |
| --- | --- | --- |
| 3 | What fraction of a specimen's epithelial cells occupy the four remodeling states? | [summarize](gcatlas/composition.py) |
| 4 | Which primary tumor profiles resemble the metastatic profiles in this cohort? | [compare_profiles and quadrants](gcatlas/cnv.py) |
| 6 | How does the composite epithelial index relate to preassigned STIME III–V abundance? | [hp16 and stime_fraction](gcatlas/composition.py) |
| 8 | Does a five-state myeloid contrast persist when a higher minimum cell count is required? | [sensitivity](gcatlas/composition.py) |
| 9 | Is an epithelial score enriched near regions jointly high for endothelial and macrophage scores? | [spatial_test](gcatlas/spatial.py) |

## Quick start

From the repository root on macOS or Linux, use Python 3.11 or 3.12 and a new virtual environment.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python run.py --demo --out ../gastric-demo
```

The example creates `inputs/` containing five CSV templates and `results/` containing summary tables, figures and a final `run.json`. Use a fresh path on each run. An interrupted run can leave partial outputs. Only a completed run writes the manifest. The example uses 30 simulated primary tumors, 8 simulated metastases and one artificial spatial section. Its values and trends are unrelated to the study results.

[Quickstart.ipynb](Quickstart.ipynb) gives an optional interactive walkthrough for an existing Jupyter kernel with these dependencies. The CLI works without Jupyter. Tested with Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and Matplotlib 3.10.8. See [tested package versions](requirements-tested.txt).

## Apply the methods to your data

1. Start with [input columns and worked examples](docs/INPUTS.md). Only include the CSVs relevant to your analysis in a separate input folder. Keep research data and analysis outputs **outside the repository**.
2. Use unique, de-identified specimen keys. Do not pool multiple patients or unrelated sections. Ensure the same gene definitions, bin order, count denominators and coordinate units throughout.
3. Run these examples after substituting your folders.

```bash
.venv/bin/python run.py --input ../my-cohort --out ../cohort-results
.venv/bin/python run.py --input ../my-section --out ../section-results --step 8 --radius 64 --shifts 500 --seed 2026
```

The first command can use just `states.csv` or just `profiles.csv`. When both are present, the code combines eligible primary tumors. The second can use just `grid.csv`. Use `--no-plots` for tables only. See [assumptions and limits](docs/METHODS.md) before interpreting an output.

## Example visualizations

Both examples were generated with the synthetic inputs. See [plots.py](gcatlas/plots.py) for the PDF, SVG and PNG export code. The labels and axes remain editable in vector outputs. The dense spatial score layers are rasterized.

![Simulated distributions across primary tumors and myeloid states](docs/composition-demo.png)

![Simulated spatial score maps with fixed hotspot outlines](docs/spatial-demo.png)

## Scope and provenance

This is a portable adaptation of selected analyses. It omits raw sequencing, annotation, copy-number inference, spatial label transfer, exhaustive candidate screening, immunotherapy and survival pipelines, and most publication figures. It does not reconstruct the complete manuscript. No patient records, raw images, expression matrices or unpublished numerical results are included.

The public gastric tumor Xenium example in the study used the [iSCALE benchmark](https://github.com/amesch441/iSCALE) (Gastric Patient 1, Tumor). See the [underlying Xenium record](https://doi.org/10.5281/zenodo.15164980). [Panel, sample and processing details](docs/XENIUM.md) distinguish assay targets from features used in reference classification. The demo does not download this dataset. Users of public data should cite the original data providers and follow their access terms.

If using these methods, cite the study and identify the repository tag or commit used. For research use only.
