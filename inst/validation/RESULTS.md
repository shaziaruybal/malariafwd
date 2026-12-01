# Validation results

The validation scripts in this directory, run on malariafwd 0.1.0 at commit a20d2f9 on 2026-12-01 02:40 UTC.
Every script passed.

| | version |
|---|---|
| R | 4.5.2 |
| SLiM | 5.2 |
| Python | 3.13 |
| tskit | 1.0.4 |
| numpy | 2.5.5 |
| platform | aarch64-apple-darwin20 |

| script | result | minutes |
|---|---|---|
| `audit_events_and_ibd.R` | 123 passed, 0 failed | 0.1 |
| `check_parameters.R` | 38 passed, 0 failed | 1.3 |
| `calibrate_nu.R` | 3 passed, 0 failed | 11.8 |
| `audit_arg_recombination.R` | 4 passed, 0 failed | 0.1 |
| `audit_arg_junctions.R` | 6 passed, 0 failed | 0.1 |

`dev/validation-results.R`, in the package's source repository, writes this file.
