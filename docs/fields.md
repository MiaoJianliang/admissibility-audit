# Context layer: the sixteen metadata fields

| Group | Field | Type | Example | Used by |
|---|---|---|---|---|
| Identity | `symbol` | string | NR1H4 | checks 1 |
| | `annotation_release` | string | GENCODE 44 | checks 1 |
| | `species` | enum | human / mouse | checks 1 |
| Coverage | `n_cohorts` (k) | integer | 3 | checks 2 |
| | `panel_member` | boolean | TRUE | reporting |
| Cohort identity | `gse` | string | GSE193136 | checks 3 |
| | `gsm` | string | GSM5793xxx | checks 3 |
| | `bioproject` | string | PRJNAxxxxxx | checks 3 |
| | `pmid` | string | 36309699 | checks 3 |
| Rules | `merge_rule` | enum | signed Stouffer | checks 4 |
| | `permutation_fpr` | float | 0.048 | checks 4 |
| Direction | `direction` | string | +++ | checks 5 |
| | `effect` | float | 0.84 | checks 5 |
| Phenotype | `phenotype` | enum | DOR / POI / ageing | module routing |
| | `tissue` | enum | granulosa / blood / ovary | module routing |
| | `n_case`, `n_ctrl` | integer | 12 / 6 | reporting |

Fields that cannot be filled are left empty and marked unavailable. An empty field is a state
the agent acts on: when sample identity is missing, check 3 returns "cannot audit" and the
claim is recorded as indeterminate rather than silently passing.
