STATISTICAL REPRODUCIBILITY PACKAGE — README
============================================

Manuscript: "DEFT-RNA: Separating Structural Feasibility from Ensemble Quality
in RNA Inverse Folding"
Author: Alvaro Rubio-Largo, University of Extremadura, Caceres, Spain


1. DESCRIPTION
--------------
This package regenerates the confirmatory analysis of the manuscript (E2) and
the descriptive MFE-success differences (E1) from a numerical table of
evaluated runs. It contains:

  evaluated_runs.tsv           One row per executed run of the pre-specified
                               design: 96 targets x 20 configurations x 3
                               runs = 5,760 rows.
  confirmatory_statistics.py   The confirmatory analysis script.
  SHA256SUMS                   SHA-256 of the other three files.
  README.txt                   This file.

The table holds identifiers and recorded metrics only. It contains no
sequences, no structures and no software of the evaluated methods. Running
the script executes no design method and no folding program; it only
recomputes the statistics from the recorded values.


2. THE TABLE
------------
Tab-separated, UTF-8, LF line endings, one header row. Columns:

  panel                        Always P-EXT.
  target_id                    Target identifier (pext-v7.<Rfam family>).
  method_id                    Configuration identifier, as archived.
  seed_index                   Run 1, 2 or 3 of the configuration on the target.
  planned_seeds                Always 3.
  run_status                   VALID_OUTPUT (a design was returned) or
                               NO_OUTPUT (no design was returned).
  length_stratum               50-99, 100-199 or 200-500 (nt).
  target_evaluability_status   EVALUABLE for every design; empty without
                               output.
  log10_target_probability     log10 P(target | design) under the common
                               ViennaRNA 2.7.2 evaluation; empty without
                               output.
  mfe_exact_structure          True if the MFE structure of the design is the
                               target, False otherwise; empty without output.

Counts: 5,258 designs (4,080 MFE-exact) and 502 runs without output. The
identifiers colcg-rna and colcg-rna-diversify-nopolish denote DEFT-RNA with
and without refinement (development name CoLCG-RNA), and plume-rna denotes
the internal control PLUME-RNA. The other identifiers are the comparators.

The values were extracted, without modification, from the archived per-run
records of the campaign; no method was re-run and no design was re-evaluated
to build the table. For the 567 designs of the two DEFT-RNA configurations
that were re-evaluated after the campaign (Supplementary Section S10), the
table holds the values recorded during the campaign, which are the values
the confirmatory analysis used.

Row order matters. The E1 bootstrap visits the targets in the order of their
first appearance in the table. The rows are sorted by target_id, method_id
and seed_index; keep this order to obtain the archived intervals exactly.
The E2 results do not depend on the row order.


3. REQUIREMENTS
---------------
Python 3.12, standard library only. Tested with Python 3.12.3 and 3.12.16 on
Linux. No installation step and no network access are needed.


4. HOW TO RUN
-------------
From the folder that contains this file:

  python3 confirmatory_statistics.py evaluated_runs.tsv --out results --confirmatory

The option --confirmatory makes the script stop unless the table has exactly
96 P-EXT targets and the comparison family has exactly 18 comparators. The
bootstrap uses 10,000 resamples and the fixed seed 20261126 (defaults). The
run takes a few seconds on a desktop computer.


5. EXPECTED OUTPUT
------------------
The script prints a short JSON summary and writes four files to results/:

  ensemble_sign_tests.csv    E2 per comparator: W/T/L/U, theta with exact
                             95% CI, raw and Holm-adjusted p (family of 18),
                             sensitivities, finite pairs, median
                             delta log10 P with its 95% bootstrap CI.
  mfe_bootstrap.csv          E1 per comparator: difference in percentage
                             points with its stratified bootstrap 95% CI.
  paired_analysis.csv        Per-target ordinal states for every
                             target-comparator pair (1,728 rows).
  figures_data_manifest.json SHA-256 of the three CSV files and of the inputs;
                             it records local paths and therefore differs
                             between computers.

The three CSV files are identical, byte for byte, to these files of the
supplementary data:

  results/ensemble_sign_tests.csv = e2_sign_tests_archived.csv
    b20a62d0ed7a10e28ddd518d477a35fffc33b1a10f986aad694d1ba73bc4f1f0
  results/mfe_bootstrap.csv       = e1_bootstrap_archived.csv
    ca2ab87ebf5acfc67f89c987ab7420d73943caa3fadc2b1018b1bf3c02fa2e8a
  results/paired_analysis.csv     = paired_analysis_per_target_archived.csv
    0d810714cd1a9002bc4fa0bf755ca50717b9438cc8eb4a163085b8fdb8912173

The script writes CSV files with CRLF line endings, as in the archived files.
To check: sha256sum results/*.csv (Linux) or shasum -a 256 results/*.csv
(macOS).

The 18 comparators include PLUME-RNA. The main text presents the other 17
with the Holm-adjusted p-values of this family of 18 (Table II); PLUME-RNA
is reported in Supplementary Tables S5 and S12.


6. NOTES ON THE SCRIPT
----------------------
The script keeps the method identifiers and the Spanish conclusion labels of
the archived output (for example VENTAJA_CON_MAGNITUD_APRECIABLE, advantage
with appreciable magnitude). The Holm family is fixed in the code: every
configuration except colcg-rna and its configurations without refinement.
Two comments in the script were edited after the analysis was run; its code
is unchanged.


7. CONTACT
----------
Alvaro Rubio-Largo
Department of Computers and Telematics Systems Engineering
University of Extremadura, Escuela Politecnica, 10003 Caceres, Spain
arl@unex.es
ORCID 0000-0003-2999-4304
