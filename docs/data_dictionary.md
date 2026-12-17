# Data dictionary

This guide describes principal identifiers and data groups in data/source_data/.

## Identifiers

| Field | Meaning |
| --- | --- |
| parent_id | Study archive identifier for a parent compound |
| state_id | Identifier for a prepared chemical state or database record |
| name | Study name assigned to a compound |
| pair | Matched-pair identifier connecting a candidate and its control |
| family | YTHDF paralog label used in the analysis |
| time_ns | Molecular-dynamics time in nanoseconds |
| lambda or lambda_value | Alchemical coupling parameter, as recorded in the relevant table |

Column names vary by file. Use each table's header as the authoritative definition and retain the file's stated units.

## Main files

| File | Description |
| --- | --- |
| Parents.tsv | The 13 distinct compounds, structures, roles, and simulation coverage |
| Pairs.tsv | The seven matched pairs and the direction of each substituent change |
| Pair_screen.tsv | Candidate pair inputs and retention flags for the structural filter |
| Structural_breakdown.tsv | Cumulative parent and pair counts through the structural filter |
| Screening.tsv | Screening-stage counts and results |
| ABFE.tsv | Absolute binding free-energy summary values and intervals |
| RBFE.tsv | Relative binding free-energy contrasts and intervals |
| file_index.tsv | Relative file paths, byte sizes, and SHA-256 hashes |

## Subdirectories

- Library/ contains preparation-manifest summaries, archive accounting, failure categories, and property distributions.
- Model/ contains prediction tables, data splits, retrospective selection outputs, and model-comparison summaries.
- Screening/ contains structural-filter, state-selection, docking-pose, and candidate-selection tables.
- GNINA/ contains selected pose inputs, score outputs, run settings, and figure data.
- MD/ contains per-frame metrics, contact summaries, and interval summaries derived from single production trajectories per system.
- PCA_FEL/ contains aligned coordinates, projections, and free-energy landscape inputs or outputs.
- Free_energy/ contains window-level and adjacent-window diagnostics for ABFE and RBFE calculations.
- Identity/ contains selected protein-ligand structures and atom-mapping records.
- Properties/ contains calculated molecular-property data.

## Interpretation

Docking scores, predicted molecular properties, molecular-dynamics summaries, and free-energy estimates are computational results. The reported trajectory summaries describe the analyzed runs and do not estimate independent-trajectory variability. See the source-data README and manuscript methods for analysis-specific qualifications.

