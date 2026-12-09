DATA ARCHIVE PACKAGE
HIV-1 dual-footprint CAR in-silico analysis — cleaned alignment and accession list

Associated manuscript
  "Exploratory in-silico assessment of conservation, N-glycosylation variation,
   and genetic accessibility of the CD4i and CD4-binding-site footprints of a
   dual-target HIV-1 CAR across five subtypes"
  Authors: Xinchao Liu, Huanling Wang
  (manuscript author list updated 2026-12-09; Guiren Ruan and Yang Cong removed)
  Code: https://github.com/lookinghs/hiv-car-dual-footprint-analysis (tag v1.0)
  Zenodo archive v1 (code): https://doi.org/10.5281/zenodo.24711015
  Zenodo archive v2 (this data package): https://doi.org/10.5281/zenodo.24738206

Files in this package
  1. cleaned_alignment_5838seq_plus_HXB2ref.faa
     Quality-controlled gp160 protein alignment in FASTA format.
     5,839 records = 5,838 analysis sequences + 1 HXB2 reference (first record).
     Coordinates are HXB2 gp160 amino-acid numbering; gaps in HXB2 are retained.
     Header format: subtype|accession|year|country|patient_ID
  2. per_sequence_accession_list.csv
     One row per alignment record (5,839 rows).
     Columns: sequence_id, subtype, accession, year, country, patient_id,
     record_type (analysis_sequence / reference), included_in_analysis (yes/no).
     5,838 rows marked yes, 1 HXB2 reference marked no.
  3. china_origin_subset_596seq_plus_ref.faa
     China-origin subset (CN/TW/HK country codes), 596 sequences + HXB2 reference.
  4. qc_report_full.csv
     Full QC decision log: 5,845 selected sequences, per-record keep/drop decision
     and reason, length, gap fraction, unknown fraction.

Derivation (reproducibility)
  Source: LANL HIV Sequence Database 2025 filtered WEB ENV protein alignment
  (HIV1_FLT_2025_env_PRO.fasta), downloaded via POST to
  https://www.hiv.lanl.gov/content/sequence/NEWALIGN/align.html with
  ALIGN_TYPE=FLT, SUBORGANISM=HIV1, PRE_USER=predefined, REGION=ENV,
  GENO_SUB=ALLM, BASETYPE=PRO, YEAR=2025, FORMAT=fasta.
  Subtypes selected: B, C, CRF01_AE, CRF07_BC, CRF08_BC (n = 5,845).
  QC (scripts/02_prepare_alignment.py): non-gap length >= 400 aa; gap fraction
  <= 90%; X fraction <= 5%; no illegal amino acids; identical sequences removed;
  one sequence per patient identifier retained. Result: 5,838 sequences.
  Scripts: https://github.com/lookinghs/hiv-car-dual-footprint-analysis/tree/main/scripts

Published Zenodo deposition metadata (version 2; published 2026-12-02)
  DOI: https://doi.org/10.5281/zenodo.24738206
  File: data_archive_for_zenodo.tar.gz (1,805,576 bytes)
  MD5: 3d0e55b9c08b48daf7554591cb1c00e7 (matches Zenodo record)
  This is a new version of record 10.5281/zenodo.24711015 (v1, code archive).

  Title: Cleaned gp160 alignment and per-sequence accession list for
         "Exploratory in-silico assessment of conservation, N-glycosylation
         variation, and genetic accessibility of the CD4i and CD4-binding-site
         footprints of a dual-target HIV-1 CAR across five subtypes"
  Creators: Liu Xinchao; Ruan Guiren; Cong Yang; Wang Huanling
  NOTE (2026-12-09): the four names above are the creators recorded in the
  ALREADY-PUBLISHED Zenodo v2 deposition (DOI 24738206). Published Zenodo
  metadata cannot be changed in place; the two removed manuscript authors
  remain listed here because this is the verbatim record metadata. To change
  them, a new Zenodo version would have to be created (requires a token).
  Description: Quality-controlled HIV-1 gp160 protein alignment (5,838 viral
         sequences plus HXB2 reference) and per-sequence accession list from
         the 2025 LANL filtered ENV alignment, supporting cross-subtype
         conservation, glycosylation and genetic-accessibility analysis of a
         dual-target CAR targeting m36.4 and mD1.22.
  Related identifier: IsVersionOf 10.5281/zenodo.24711015
  License: CC BY 4.0

How to upload
  Option A — web: https://zenodo.org → log in → "New upload" (or new version of
  record 10.5281/zenodo.24711015) → drag the four files above → fill metadata →
  Publish. Record the new DOI/version.
  Option B — API (requires a Zenodo personal access token with deposit:write):
      export ZENODO_TOKEN="your_token_here"
      python3 upload_to_zenodo.py            # create new deposition
      python3 upload_to_zenodo.py --record 24711015   # new version of existing record
  The script uploads files, validates checksums, and prints the deposition URL;
  publishing is left as an explicit final step (edit the script or use the web UI).

Data availability statement for the manuscript (Virology Journal format)
  "The cleaned gp160 alignment, per-sequence accession list, China-origin subset
   and QC report generated and/or analysed during the current study are available
   in the Zenodo repository at https://doi.org/10.5281/zenodo.24738206 (version 2)."
  Reference list entry:
  Liu X, Ruan G, Cong Y, Wang H. Cleaned gp160 alignment and per-sequence
  accession list for a dual-target HIV-1 CAR cross-subtype in-silico analysis.
  Zenodo. 2026. https://doi.org/10.5281/zenodo.24738206.

SHA256 checksums: see SHA256SUMS_archive.txt in this directory.
