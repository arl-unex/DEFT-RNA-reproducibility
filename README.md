# DEFT-RNA — statistical reproducibility

This repository accompanies *DEFT-RNA: Separating Structural Feasibility from Ensemble Quality in RNA Inverse Folding*, by Álvaro Rubio-Largo (Universidad de Extremadura).

It provides the numerical table of 5,760 evaluated runs and the statistical analysis script used to regenerate the confirmatory results. It does not contain the design engine, raw molecular records or target structures. The statistical analysis, not the experimental campaign, is reproducible with these files.

## Files

- `evaluated_runs.tsv`: recorded numerical metrics and identifiers.
- `confirmatory_statistics.py`: statistical analysis (Python 3.12, standard library only).
- `README.txt`: column definitions, usage, expected output hashes and limitations.
- `SHA256SUMS`: checksums of the supplied files.

From the repository root:

```sh
sha256sum -c SHA256SUMS
python3 confirmatory_statistics.py evaluated_runs.tsv --out results --confirmatory
```

Compare the three generated CSV files with the expected SHA-256 values in [README.txt](README.txt). Preserve the row order of the input table.

## Licences

- Analysis code: BSD 3-Clause ([LICENSE](LICENSE)).
- Numerical results and documentation: CC BY 4.0 ([LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt)).

Author contact: arl@unex.es · ORCID [0000-0003-2999-4304](https://orcid.org/0000-0003-2999-4304).
