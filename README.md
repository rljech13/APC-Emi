# APC/C–Emi2 in the sexual progenitors of hybrid parthenogenetic Darevskia

Sequence comparison and structural mapping for the revised manuscript. Quantitative structural screens compare **D. valentini** and **D. r. nairensis**. **D. mixta** contributes to sequence comparisons only; its Emi2 Ala590 variant was not structurally modelled.

## Reproduce the revision analyses

Use the versioned source snapshot (Git tag `revision-data-20261201`), rather than assuming the default branch contains the revision files.

```bash
python3 -m venv .venv-revision
.venv-revision/bin/pip install -r revision_analysis/requirements.txt
.venv-revision/bin/python revision_analysis/reproduce.py
```

This checks source hashes and reproduces thresholds, the four-pairing table (Table S1), the confidence plot (Figure S5), overlap sensitivity, Figure 2 and the Figure S2 sampling audit. No prediction or simulation is launched. The publication-analysis environment is separate from the historical simulation environment.

```bash
# Retrieve the selected public raw data; verify every asset SHA-256.
.venv-revision/bin/python revision_analysis/fetch_data.py
.venv-revision/bin/python revision_analysis/reproduce.py --with-controls
# MD endpoint analysis additionally requires OpenMM; no GPU production is run.
.venv-revision/bin/pip install openmm==8.6.1
.venv-revision/bin/python revision_experiment/analyze_md_results.py --work revision_data/md/work --out revision_analysis/md_reproduced_reports
```

Versioned public URLs and hashes are in `revision_analysis/data_assets.json`. Downloads retain 39 original AlphaFold Server control archives (18 earlier APC10 and 21 new Zn/APC16 jobs) with their output-terms notices, plus selected MD inputs, coordinates, trajectories, states and numeric time series. Historical S1/S2b/S3 full PAE matrices were not recovered; their saved coordinates and summary-confidence files remain available. The package does not independently validate gene reconstruction from primary reads.

## File map

| Path | Contents |
|---|---|
| `Fasta/`, `AF3_results_S1/`, `AF3_results_S2b/`, `AF3_results_S3/` | Original sequence inputs, saved coordinates and summary confidences |
| `revision_analysis/inputs/audited_model_data.json` | Per-model measurements and exact source hashes |
| `revision_analysis/audit_models.py` | Coordinate/confidence audit from saved originals |
| `revision_analysis/threshold_sensitivity/` | Seven thresholds and model membership |
| `revision_analysis/pairing_results/` | Table S1, confidence points, Figure S5 |
| `revision_analysis/figure2_revision/`, `figureS1_revision/` | Revised figures, numeric plot data and captions |
| `revision_analysis/figureS2_sampling/` | Explicit Figure S2 membership and complete-profile reconciliation |
| `revision_experiment/` | Executed short MD protocol/code; Table S2 and Figure S3 |
| `revision_analysis/apc10_scaffold/` | Six earlier human reconstruction controls, Table S3 and Figure S4 |
| `revision_analysis/pending_controls/` | Completed Zn/APC16 controls, inputs, registered criteria, Table S4 (Zn) and Table S5 (APC16) |
| `revision_analysis/provenance/` | Original/distributed hashes and reproduction checks |

## Sampling and distances

S1 and S2b each contain four pairings × three input seeds × five correlated diffusion samples: 60 predictions per screen. Selection uses Emi2–Cdc20 chain-pair ipTM ≥0.50 in S1 (45 models) and Emi2–Anapc11 chain-pair ipTM ≥0.50 in S2b (50 models). The same S2b subset supplies both partner-distance summaries. Recovery frequencies are not binding probabilities or affinities; prediction samples are not biological replicates.

S3 has **60 stored files but 30 unique coordinate sets** from six unique sequence/seed inputs. Parental labels for the identical Anapc1 fragment duplicate inputs/outputs; none passes the filter. These duplicates supply no extra independent replication.

Table S1 and Figure 2c use all selected models. The retained Figure S2 uses **sample 0 from each selected sequence-pair/seed job**: nine S1 and ten S2b representatives. All 454 Cdc20 and 548 Anapc2 source values are numerically reproduced within 0.000006 Å; the historical producer execution log was not recovered. The three labelled representative medians are 35.69/42.29/58.57 Å, versus 37.43/44.18/62.01 Å across all models; respective single-model minima are 29.30/36.13/51.45 Å. Representative profiles must not be labelled full-ensemble summaries.

A residue-to-partner distance uses the residue and the whole partner. A residue-pair distance uses two specified residues. Unless marked side-chain-only, all non-hydrogen atoms are included. Figure S2 transforms distance as exp[−d/(4.5 Å)], suppresses values below 0.04 and applies a five-residue mean. Red marker heights are schematic. **Contact calls use raw model distances, not smoothed curve height.**

## Completed experiments and scope

MD: **16 × 2 ns = 32 ns**, two parental starting conformations × four sequence combinations × two velocity seeds (1101,2202). Constructs contain Emi2 535–560 and Cdc20 117–454; V590M, ZBR, Anapc10 and the complete APC/C are absent. The retained window is 0.4–2.0 ns, 161 frames per trajectory. RMSD is relative to each prepared start after Cdc20 fitting. Transient Ile549 contacts in MD are distinct from the static-model observations. The executed XML is `amber14/tip3pfb.xml` (**TIP3P-FB**); the legacy `water_model: tip3p` label is retained in the frozen config to preserve its checksum. XML files determine the force field.

The 90 completed APC10 controls are six human APC/C–Hsl1 conditions × three seeds × five samples, with templates enabled. APC1 improves approximate APC10 placement in the short-peptide condition (median pose RMSD 71.71 →4.63 Å), but only 1/15 models passes all strict criteria and no condition passes the repeatability gate. Human reconstruction controls do not replace native Emi2 comparisons.

The assessed static geometries do not show direct contacts between the examined parental variable sites. This does not establish equal affinity, inhibitory activity or a complete assembly. Original S2b structures have **no explicit Zn**; native Anapc10/Anapc1 interfaces remain unresolved. FoldX was an unexecuted optional branch and supplies no results. The completed current-server Zn and APC16 controls are reported separately below.

Original execution hashes and portable distribution hashes are distinguished. Code changes provide repository-relative paths and public inputs. Historical environments are not reconstructed from newly installed packages. Manuscript wording proposals remain proposals; comments/suggestions are not automatically accepted. AlphaFold Server outputs retain the terms in their archives; no new licence over third-party outputs is asserted.

## Explicit-Zn and conditional APC16 controls

The new series contains 21 jobs × five samples = 105 models. For Zn, seeds 1–3 compare current-server VV Zn0 against matched VV Zn5 (15 models each), a human EMI1/APC2/APC11 Zn5 reconstruction (15), and the three remaining native Zn5 pairings (45). Templates are enabled. The frozen criteria and conditional extension rule are in `revision_analysis/pending_controls/pre_submission_protocol.json`. Historical no-Zn S2b outputs are retained separately.

All 60 native Zn5 models show the five intended metal sites under the registered 1.5–3.0 Å donor-distance criteria. The human joint pose/metal reconstruction gate passes in two seeds (5/5, 0/5, 5/5); all failures remain in the analysis. Residue-590 side-chain distance to APC11 is 7.09–7.63 Å across the four Zn5 pairings. The minimum distance between the examined variable sites on Emi2 and APC2 is 33.72 Å. Residue 549 contacts APC2 in 1/60 and APC11 in 3/60 models at 4 Å. These occasional contacts involve other partner positions and must not be hidden by generalising the original no-Zn contact statement to the new series. Per-model pLDDT, PAE, all donor identities/distances and both whole-residue and side-chain distances are provided.

H4 adds APC16 to the earlier H3 composition. Across 15 models, median APC10-core pose RMSD is 4.39 Å, D-box pose RMSD 0.67 Å, and contact recovery 2/8. No model passes the unchanged joint criterion; no seed passes the repeatability gate. The registered stop rule ends scaffold expansion. These controls supply a bounded technical result, without treating failed reconstruction as biological absence of binding. Table S3/Figure S4 retain the original 90 controls; Table S5 reports H4 separately.
