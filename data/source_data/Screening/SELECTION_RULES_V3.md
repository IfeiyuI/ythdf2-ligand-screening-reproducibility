# YTHDF family redesign screening rules, version 3

This version records the completed parent-panel, matched-pair, core, and structure-retrieval stages. It replaces the exploratory I82 similarity-threshold branch with an exact substructure rule. Previous 8-candidate and exploratory 14-molecule sets remain historical holdouts and do not seed, rank, or resolve ties in this new chain.

## Stage 0: frozen upstream parent panel

- Input is the archived-workflow `routeA_final_parent_panel_24640.tsv.gz` panel, verified against its frozen source hash. The unit is one deduplicated parent. The 63,206 score-qualified rows are chemical states and are not the parent denominator.
- Preserve all parent, representative-state, tier, QV, and source-property fields. Invalid or missing structures remain visible in the stage-flow table.

## Stage 1: identity and historical holdout

- Parse each recorded parent SMILES with RDKit 2024.03.2 and retain canonical isomeric SMILES, formal charge, heavy-atom count, and Bemis–Murcko scaffold.
- All 24,640 parent SMILES parsed. The 23 historical decision-panel and exploration IDs are retained in the denominator but excluded from new matched-pair construction.

## Stage 2: broad compound-handling window

Eligibility requires molecular weight 150–500 Da, RDKit cLogP −1 to 5, TPSA 20–140 Å², H-bond donors ≤5, acceptors ≤10, rotatable bonds ≤10, absolute formal charge ≤1, source QED ≥0.35, source SA ≤6.0, and source ESOL estimate ≥−5.5.

These are broad triage bounds. QED, SA, and ESOL are model estimates, not measured solubility, permeability, toxicity, or synthetic success. No permeability or toxicity prediction is used as a hard gate. All 24,640 parents pass this window, so it does not create an artificial reduction in the candidate count.

## Stage 3: matched-pair eligibility

Both members must be non-held-out Stage 2 passers with the same non-empty Bemis–Murcko scaffold, Morgan radius-2 2048-bit Tanimoto ≥0.65, no more than three heavy atoms of difference, and an element/order-aware MCS covering at least 80% of the smaller parent. Every qualifying pair is retained without quotas or score ranking.

The result is 4,054 pair edges involving 5,406 unique parents. The remaining 19,211 eligible non-held-out parents have no qualifying partner under this fixed rule. The 23 historical holdouts are reported separately. A matched pair is an interpretable chemical comparison and is not itself evidence of causal activity or family selectivity.

## Stage 4: exact I82-core mechanism cohort

- Use the experimentally observed 7YXE I82 ligand as a structural reference. The fixed query is its exact nine-heavy-atom fused bicyclic heterocycle, taken from the saved 7YXE ligand structure and canonicalized once with RDKit 2024.03.2.
- Keep every Stage 3 pair for which both members contain that exact core. Do not use a post hoc Morgan-similarity cutoff to this reference.
- This yields 54 non-held-out core-bearing parents in the panel, of which 7 qualifying matched-pair edges contain the core on both sides and involve 13 unique parents. RA07170 participates in two edges and is counted once as a parent.

This cohort holds the m6A-recognition core constant and varies peripheral substituents. It supports structure-guided hypotheses about pocket accommodation, polar contacts, and water-network perturbation. The present pair annotations describe small peripheral volume or substitution changes. Specific hydrogen-bond or water-network mechanisms remain hypotheses until changed-atom mapping and receptor-state calculations test them.

The static contact map of the observed I82 pose found identical residue identities at all eight mapped contact positions across DF1, DF2, and DF3. The RNA-bound structures retain close I82 contacts at the mapped Tyr418-, Asp422-, Cys433-, and Asp528-equivalent sites. The DF3 open alternate structure places mapped Trp486/Trp491 equivalents 16.902/11.253 Å from the fixed I82 crystal pose and clashes with that pose at the Tyr418/Cys433 equivalents. This points to receptor-conformation-dependent accommodation as the current structural hypothesis. It does not demonstrate ligand preference.

## Stage 5: existing 3D input retrieval and identity QC

- Reuse the already-generated SDF records in `E:\zinc22_cartblanche\routeA\a3_selected_sdf\round3` and `round1`. Extract the exact requested `state_id` record without generating or minimizing new conformers.
- Require one SDF record, an exact `state_id` tag, a prepared SMILES identical to the frozen canonical parent SMILES, matching formal charge and heavy-atom count, valid atom/bond records, and finite coordinates.
- All 13 parents have an existing record and pass these basic identity/coordinate checks. Archive path, record number, source SHA-256, extracted-record SHA-256, and QC outcomes are retained.

These records were recovered from the existing local Route A selected-SDF collections, which provide the needed candidates without re-scanning the multi-gigabyte source tar files. The source and extracted-record hashes preserve their provenance.

- For Meeko compatibility, 11 source SDF records had one extra blank line before the standard counts line. Remove only that leading blank line in a separate prepared-input copy. The atom block and all coordinates remain byte-identical. Preserve both original and normalized files with hashes.
- Convert each normalized SDF with Meeko 0.7.1 from the NSCC `zincprep` environment. Require matching heavy-atom count, net partial charge within 0.02 e of the source formal charge, a valid torsion tree, and matching remote/local SHA-256. All 13 PDBQT records pass.

## Stage 6: family-state pose challenge, not yet run

The 13-parent cohort proceeds to a common-condition pose screen using the saved RNA-bound and alternate structures for DF1, DF2, and DF3, with the 7YXE crystal ligand as a pose reference. Record all receptor-state outcomes and replicate failures. Use pose plausibility, key-contact geometry, strain, and severe clash checks as technical triage. Freeze their numerical thresholds before inspecting new scores.

The legacy archived-workflow family score panel is not transferred as evidence for these new compounds. Docking supports pose plausibility only. It does not establish affinity, enrichment, family selectivity, or a causal mechanism. MD, free-energy calculations, mutation tests, and experiments remain later validation gates. The shortlist count after Stage 6 is not yet available.

## Reproducibility boundary

RDKit chemistry and pair enumeration ran in the 3090 RDKit 2024.03.2 environment. The Stage 3 pair list and parent disposition table preserve all passing and failing records. Stage 5 used extracted historical SDF conformers. No new docking, MD, GPU, or free-energy calculation is included in the completed stages recorded here.

