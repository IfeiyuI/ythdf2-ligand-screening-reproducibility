# Deep learning-guided screening of YTHDF2 ligands

Reproducibility files for **Deep learning-guided screening and computational assessment of candidate YTHDF2 ligands predict paralog preferences and substituent effects**.

![Overview of the screening and validation workflow](figures/manuscript/figure_1.png)

The repository provides tabular results, selected molecular structures, figure source data, method settings, and analysis scripts for the study's reported screening, docking, molecular-dynamics, and free-energy results. Source data are organized by analysis and accompanied by a file-level SHA-256 manifest.

## Study at a glance

- A model-guided docking workflow screened an initial stratified sample and two subsequent batches from a ZINC22-derived library.
- Structural matching identified seven candidate-control pairs, represented by 13 distinct compounds.
- Docking, molecular dynamics, and binding free-energy calculations compared selected ligands across YTHDF paralogs.
- The conclusions are computational predictions and motivate experimental validation.

## Repository contents

| Path | Contents |
| --- | --- |
| `data/source_data/` | Tabular source data, selected structures, analysis code, parameter records, and checksums |
| `figures/manuscript/` | Main-text figures extracted from the manuscript document |
| `figures/supplementary/` | Supplementary figures extracted from the supporting-information document |
| `docs/data_dictionary.md` | Data groups, identifiers, units, and interpretation notes |
| `environment/README.md` | Software versions and environment notes |

## Figures

![Main-text figure 5](figures/manuscript/figure_5.png)

Figure images are included for convenient viewing. Numeric panels should be interpreted from the tabular source data and figure captions in the supporting information.

## Source-data guide

Start with [data/source_data/README.md](data/source_data/README.md) for the figure-to-file map and notes on archived inputs. Key study tables include Parents.tsv, Pairs.tsv, Screening.tsv, Structural_breakdown.tsv, ABFE.tsv, and RBFE.tsv. Additional files are grouped under Library/, Model/, Screening/, GNINA/, MD/, PCA_FEL/, Free_energy/, Identity/, and Properties/.

The source-data manifest at data/source_data/file_index.tsv lists each packaged file, its size, and SHA-256 digest. data/source_data/Checksums.json provides a machine-readable digest map.

## Reproducing analyses

The archived tables are the primary reproducibility record. Several scripts reproduce selected summaries from the included inputs:

```bash
python data/source_data/replay.py
python data/source_data/MD/contact_summary.py
python data/source_data/Model/metrics.py
```

These scripts require the scientific Python environment described in environment/README.md, with RDKit required for structural replay. Some archived scripts retain assumptions about the original data layout. Full reruns of model training, docking, molecular dynamics, and free-energy calculations require upstream library shards, software, and simulation inputs that are not included here. Analysis notes identify those limits and point to the archived results used in the manuscript.

## Data scope

The repository includes study-specific results and selected structures. It does not redistribute the full ZINC or Enamine screening libraries, third-party executables, complete molecular-dynamics trajectories, or complete simulation systems. Upstream library versions and screening counts are documented in the source data. External assay data are attributed to their published source in the source-data README and references.

## Citation

Please cite the associated article and the specific data files used. A DOI and a versioned archive citation can be added when the manuscript and repository release receive persistent identifiers.

## License

No license has been assigned in this release. Please contact the corresponding author for reuse permissions.

