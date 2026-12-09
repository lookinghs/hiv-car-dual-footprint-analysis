# HIV CAR dual-epitope conservation and escape analysis

**Scope.** This repository supports analysis of a dual-Env-epitope CAR strategy. The CAR extracellular recognition domains are m36.4 (CD4-induced / co-receptor binding site) and mD1.22 (CD4 binding site); their sequences were taken from Supplemental Table S2 of the associated study. Viral sites are numbered according to HXB2 gp160. Note that a recognition domain is the **CAR sequence**, not the viral epitope: the viral footprint is defined by the HXB2 gp160 contact residues listed in `config.json`. All sequence data come from public databases; no ethical approval was required.

**Important boundary.** `data/dms_fitness.csv` and `data/ddg_table.csv` are **synthetic test data**. They exist only to verify that the scripts run and that the output fields are correct, and must not be used for any biological inference or reported as results. The synthetic alignment `data/example_alignment.faa` used by `run_all.sh` is generated locally by `scripts/make_example_data.py` and is not shipped in the repository.

---

## 1. Data layers

| Layer | Source | Use | Entry point |
|---|---|---|---|
| Primary | LANL manually curated / filtered gp160 protein alignment (2025 Web/Filtered ENV) | Entropy, coverage, glycosylation, consensus sequence | https://www.hiv.lanl.gov/content/sequence/NEWALIGN/align.html |
| Supplementary | GenBank (E-utilities) | Additional Chinese isolates, year and province coverage | `scripts/01_fetch_genbank.py` |
| Structural templates | PDB 8GPI / 8GPJ / 5FYK / 5UM8 / 2NY1 | Subtype Env and CD4 D1 modelling | RCSB PDB |
| Functional evidence | Deep mutational scanning (DMS) fitness data from Haddox et al. 2016, Supplementary Table S11 (`data/ppat.1006114.s011.txt`) | Escape-cost calibration | DOI 10.1371/journal.ppat.1006114 |

Common LANL tools (all reachable from `https://www.hiv.lanl.gov/content/index`): Sequence Search, Sequence Locator, Gene Cutter, Hypermut, RIP/jpHMM, ElimDupes, Analyze Align, Entropy, N-Glycosite, VESPA, Glycan Shield Mapping, Variable Region Characteristics.

## 2. Repository layout

```
config.json                    all thresholds, epitope sites, recognition domains, template list
scripts/
  make_example_data.py         generate synthetic test data
  prepare_lanl.py              convert LANL headers to pipeline format; recode * / # as X
  common.py                    shared helpers
  01_fetch_genbank.py          GenBank search (requires --email; supports --dry-run)
  02_prepare_alignment.py      quality control and deduplication
  03_epitope_metrics.py        entropy / frequency / coverage / Fisher + BH
  04_glycosylation.py          PNGS gain/loss, loop charge
  05_escape_score.py           escape barrier scoring
  06_structural_prep.py        ColabFold / AlphaFold3 inputs and template list
  07_structural_contacts.py    CD4 D1 and 17b gp120 contacts from PDB 2NY1 (structural proxy)
  08_prepare_dms.py            convert Haddox 2016 Table S11 preferences to mutation costs
  09_make_figures.py           generate four SVG figures from result tables
  10_sensitivity.py            China/East Asia subset, threshold sensitivity,
                               Fisher effect sizes and confidence intervals
  11_entropy_summary.py        cross-subtype entropy summary
  run_all.sh                   one-command run on synthetic example data
  run_real.sh                  end-to-end run on real data
data/                          synthetic test data + metadata (large raw alignments are not shipped)
outputs/                       all result tables (figures regenerated here by 09_make_figures.py)
manuscript_en/figures/         figure files used in the manuscript
```

## 3. Running

```bash
# Synthetic example, offline, a few seconds
scripts/run_all.sh

# Real data: replace data/example_alignment.faa with the LANL filtered alignment
python3 scripts/02_prepare_alignment.py --input /path/to/filtered_ENV.faa \
  --output outputs/clean_alignment.faa --report outputs/qc_report.csv
python3 scripts/03_epitope_metrics.py --input outputs/clean_alignment.faa
python3 scripts/04_glycosylation.py  --input outputs/clean_alignment.faa
python3 scripts/05_escape_score.py --dms /path/to/dms.csv --ddg /path/to/ddg.csv
python3 scripts/06_structural_prep.py

# Supplementary GenBank search (print the query first)
python3 scripts/01_fetch_genbank.py --email you@example.org --per-subtype 150 --dry-run

# Real-data end-to-end reproduction
scripts/run_real.sh
```

Only the Python 3.9+ standard library is required; Fisher's exact test and BH correction are implemented internally, so scipy is not needed.

## 4. Input format

Gapped protein FASTA. The first record must be a gapless HXB2 reference; its residue indices define HXB2 coordinates.

```
>HXB2_REF|SYNTHETIC|NA|NA|NA
MAGW... (gapless; length must cover all epitope sites)
>B|AB123456|2020|China|P0001
MAGW... (same length as other sequences; gaps as -)
```

Field order: `>SUBTYPE|ACCESSION|YEAR|COUNTRY|PATIENT_ID`. Patient IDs are used for one-sequence-per-person deduplication. Permitted subtypes: `B / C / CRF01_AE / CRF07_BC / CRF08_BC`.

**External steps that must be completed before formal analysis** (the scripts do not replace them): codon-based alignment and translation in Gene Cutter; coordinate normalization to HXB2 in Sequence Locator; removal of hypermutated sequences in Hypermut; removal of recombinant sequences in RIP/jpHMM; redundancy removal in ElimDupes. Omitting these steps allows sequencing errors and recombination signals to contaminate the entropy estimates.

## 5. Output fields

| File | Key field | Meaning |
|---|---|---|
| `epitope/entropy_by_subtype.csv` | `shannon_entropy_bits` | H = −Σp·log₂p, per site and subtype; gaps excluded from the denominator, `gap_fraction` reported separately |
| `epitope/key_residue_frequencies.csv` | `frequency` | Amino-acid frequencies at key sites; shared input to coverage and escape scoring |
| `epitope/coverage_by_subtype.csv` | `reference_match_rate` | Proportion of sequences matching **all** key residues of an epitope to the HXB2 reference; `consensus_match_rate` is the proportion matching the subtype consensus |
| `epitope/dual_epitope_completeness.csv` | `dual_completeness_rate` | Proportion of sequences with both epitopes intact; the direct indicator of the dual-target barrier |
| `epitope/fisher_subtype_comparisons.csv` | `p_value`, `q_value_bh` | Pairwise subtype comparisons of completeness, with BH correction |
| `glycosylation/*.csv` | `pngs_gained_near_epitope`, `pngs_lost_near_epitope` | N-X-S/T (X≠P) gains/losses relative to the reference, restricted to epitope windows ±10 aa and hotspot sites |
| `escape/escape_rank.csv` | `barrier_score`, `evidence_tier` | Score = −log₁₀(freq+ε) + w·DMS cost + w·\|ΔΔG\|; evidence-strength tier is flagged |
| `structural/af3_jobs.json` | `templates` | Env templates and caveats for each subtype |

## 6. Criteria and thresholds

- **At least 100 non-redundant gp160 sequences per subtype** are recommended, with sampling years and regions balanced; with fewer than 30 sequences, report descriptively and do not test subtypes for significance.
- **Key residues take precedence over whole-epitope identity**: antibody breadth is driven mainly by contact residues, so epitope-wide identity alone is not sufficient.
- **Escape-barrier tiers**: low natural frequency + high DMS fitness cost + destabilizing ΔΔG → high barrier; frequency-only evidence is labelled `frequency_only` and must not support a conclusion on its own.
- **The mD1.22 contact set is an approximation of the CD4 footprint** (`is_approximation: true` in `config.json`); a formal paper should replace it with a measured contact set from CATNAP before rerunning.
- **Numbering pitfall**: mD1.22 A55V is named according to CD4 D1 domain numbering and cannot be read as position 55 of the Table S2 string; align to PDB 2NY1 when modelling. 8GPI/8GPJ contain 8ANC195, whose chain must be removed before docking.

## 7. Limitations

The scripts provide a **sequence-level prediction of recognition barriers** and do not include CAR-T killing, viral rebound or in vivo selection pressure; they cannot replace cell-based or animal/human validation. Subtype labels in GenBank metadata may be wrong: the formal analysis uses the LANL filtered alignment as the primary source, with GenBank as a supplement and manual spot checks.

---

## 8. Real-data run (completed 2026-11-27)

All result tables and figures are included in this repository, so every number in the manuscript can be checked without rerunning anything. To reproduce the analysis from scratch:

**Data availability of inputs.** The large source alignments are not shipped in this repository (they exceed practical Git size limits) and must be downloaded from the Los Alamos HIV Sequence Database. Obtain the 2025 filtered ENV protein alignment from https://www.hiv.lanl.gov/content/sequence/NEWALIGN/align.html (Web/Filtered, ENV protein, 2025) and save it as `data/lanl/HIV1_FLT_2025_env_PRO.fasta`. The downstream files `data/lanl/real_alignment.faa` and `outputs/real/clean_alignment.faa` are then regenerated automatically. The DMS source table `data/ppat.1006114.s011.txt` (Haddox et al. 2016, Supplementary Table S11) is included.

With the input alignment in place, run `scripts/run_real.sh` for the full pipeline. Input data and results:

- LANL 2025 filtered ENV protein alignment: `data/lanl/HIV1_FLT_2025_env_PRO.fasta` (8,442 sequences; accessed 2026-11-27; download required, see above)
- Converted data: `data/lanl/real_alignment.faa` (5,846 sequences) and `dataset_metadata.csv`
- After QC: `outputs/real/clean_alignment.faa` (5,838 sequences), `outputs/real/qc_report.csv`
- Main results: `outputs/real/epitope/`, `outputs/real/glycosylation/`, `outputs/real/escape/`, `outputs/real/structural/`
- Manuscript figures (submission version, with n labels and error bars): `manuscript_en/figures/fig1_entropy_submission.svg`, `fig2_coverage_submission.svg`, `fig3_glycosylation_submission.svg`, `fig4_escape_submission.svg` (regenerated by `scripts/12_make_submission_figures.py`; PDF/PNG 300 dpi/SVG)

Difference between the real run and the synthetic example: in `config.json`, `dms_cost_file` points to `data/real_dms_fitness.csv`, while `ddg_file` points to a non-existent file and therefore contributes no structural ΔΔG. The synthetic `data/dms_fitness.csv` and `data/ddg_table.csv` remain solely for flow validation by `run_all.sh`; `run_all.sh` first generates `data/example_alignment.faa` with `scripts/make_example_data.py`.

## 9. Sensitivity and supplementary analyses

Run `python3 scripts/10_sensitivity.py` to generate:

- `outputs/real/china_subset.faa`: 596 CN/TW/HK-derived sequences (plus HXB2_REF)
- `outputs/real/supplement/china_key_sites.csv`: key-site frequencies and entropy in the China/East Asia subset
- `outputs/real/supplement/china_match_count_distribution.csv`: per-sequence matched-site counts
- `outputs/real/supplement/china_threshold_sensitivity.csv` and `china_dual_threshold_sensitivity.csv`: exact/90%/70%/50% concordance rates with Wilson 95% CI
- `outputs/real/supplement/fisher_effect_sizes.csv`: OR, RD, 95% CI and BH q values for 20 subtype comparisons
- `outputs/real/fisher_effect_sizes.csv`: full Fisher effect-size table used for the figures

DMS pseudocount sensitivity: rerunning `08_prepare_dms.py --epsilon 1e-4/1e-8` and `05_escape_score.py` gave a Spearman ρ of 1.000 across 839 ranked scores; cost tables are in `outputs/real/supplement/dms_eps1e-4.csv` and `dms_eps1e-8.csv`, and rescored tables in `outputs/real/supplement/escape_eps1e-4/escape_rank.csv` and `escape_eps1e-8/escape_rank.csv`. Reference verification records are in `reference_check.json` (14 DOIs verified via Crossref or EuropePMC).

## 10. How to cite

If you use the scripts, result tables or figures in this repository, please cite the archived code release:

> Liu X, Wang H. (2026). HIV CAR dual-footprint analysis: submission-ready code, data and figures (v2.2). Zenodo. https://doi.org/10.5281/zenodo.24992863

If you use the cleaned alignment or per-sequence accession list, please also cite the version-2 data archive:

> Liu X, Ruan G, Cong Y, Wang H. (2026). Cleaned gp160 alignment and per-sequence accession list for a dual-target HIV-1 CAR cross-subtype in-silico analysis. Zenodo. https://doi.org/10.5281/zenodo.24738206

All five Zenodo records belong to the same deposition series (concept DOI https://doi.org/10.5281/zenodo.24711014): version 1 (https://doi.org/10.5281/zenodo.24711015) is the original code-only GitHub archive of tag `v1.0` (commit `bbdb1fea44406778f190f645f9a92beb9aff4421`); version 2 (https://doi.org/10.5281/zenodo.24738206) adds the cleaned data archive; version 3 (https://doi.org/10.5281/zenodo.24961506) is the submission-ready snapshot of commit `254504e7408f6b2124af205a1771756c54d4632e` (tag `v2.0`), containing the corrected structural-contact outputs, the figure-generation script, the submission figures and the formatted manuscripts; version 4 (https://doi.org/10.5281/zenodo.24992500) is v2.1, which revises only the author list (Xinchao Liu and Huanling Wang) and corresponding-author details, and adds the wet-lab protocol; version 5 (https://doi.org/10.5281/zenodo.24992863) is v2.2, which updates the archived manuscript files so that they cite this version's DOI, making the GitHub and Zenodo copies identical. The analysis content is unchanged across v2.0, v2.1 and v2.2. Once the associated manuscript is published, please cite the journal article instead.

## 11. License and reuse

This project is licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0), <https://creativecommons.org/licenses/by/4.0/>. The scripts, configuration and derived result tables are provided to support academic reproduction of the analyses reported in the associated manuscript. You may share and adapt the material for any purpose, including commercial use, provided you give appropriate credit, provide a link to the license and indicate whether changes were made. All Zenodo depositions in this series carry the same CC BY 4.0 license.
