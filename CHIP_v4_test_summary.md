# CHIP analysis summary

- Total comparisons: **98**
- CHIP candidates passing criteria: **12**
- Failed near-miss genes (full-run filter): **0**
- Literature CHIP overlaps: **12 / 12**

## Test Run Overview (All Tested Genes)

One best row per gene ranked by closeness to passing; `is_chip_candidate=True` means it passes all CHIP criteria.

| gene_symbol   | transcript_id   | comparison_severity   | ab_arm   | is_chip_candidate   |      ks_p_ab |    mood_p_ab |     ks_p_age |   mood_p_age |   bonferroni_threshold |   age_ratio_case_vs_syn |   p_over_threshold_max |   age_ratio_gap_vs_1p1 |    p_component |   age_component |   distance_to_pass |
|:--------------|:----------------|:----------------------|:---------|:--------------------|-------------:|-------------:|-------------:|-------------:|-----------------------:|------------------------:|-----------------------:|-----------------------:|---------------:|----------------:|-------------------:|
| TET2          | NM_001127208.3  | lof                   | raw      | True                | 0            | 1.05319e-205 | 1.17958e-162 | 2.08185e-141 |             0.00147059 |                1.2      |           1.41566e-138 |             0.1        |   1.41566e-138 |       0         |       1.41566e-138 |
| DNMT3A        | NM_022552.5     | lof                   | adj      | False               | 0            | 7.51106e-172 | 9.06688e-59  | 1.20794e-60  |             0.00147059 |                1.09091  |           6.16548e-56  |            -0.00909091 |   6.16548e-56  |       0.0454545 |       0.0454545    |
| ASXL1         | NM_015338.6     | lof                   | adj      | False               | 6.47423e-154 | 1.48739e-37  | 6.04856e-19  | 5.84506e-20  |             0.00147059 |                1.09091  |           4.11302e-16  |            -0.00909091 |   4.11302e-16  |       0.0454545 |       0.0454545    |
| PPM1D         | NM_003620.4     | lof                   | adj      | False               | 1.62302e-82  | 5.90446e-22  | 1.59212e-13  | 3.95562e-15  |             0.00147059 |                1.09091  |           1.08264e-10  |            -0.00909091 |   1.08264e-10  |       0.0454545 |       0.0454545    |
| SF3B1         | NM_012433.4     | missense_sens         | adj      | False               | 3.20406e-45  | 6.9943e-13   | 4.69883e-08  | 6.15376e-09  |             0.0015625  |                1.09091  |           3.00725e-05  |            -0.00909091 |   3.00725e-05  |       0.0454545 |       0.0454846    |
| JAK2          | NM_004972.4     | missense_high         | raw      | False               | 1.61945e-197 | 3.09872e-23  | 0.00045445   | 4.00279e-05  |             0.0015625  |                1        |           0.290848     |            -0.1        |   0.290848     |       0.5       |       0.790848     |
| TP53          | NM_000546.6     | missense_high         | adj      | False               | 1.40267e-13  | 0.00905317   | 0.0325976    | 0.00468467   |             0.0015625  |                1.09091  |          20.8625       |            -0.00909091 |  20.8625       |       0.0454545 |      20.9079       |
| SRSF2         | NM_001195427.2  | missense_high         | adj      | False               | 0.168294     | 0.160575     | 0.517987     | 0.839333     |             0.0015625  |                0.863636 |         537.173        |            -0.236364   | 537.173        |       1.18182   |     538.355        |
| LOC107987044  | XM_017015394.2  | lof                   | adj      | False               | 5.819e-12    | 5.17442e-06  | 0.9846       | 0.678231     |             0.00147059 |                1        |         669.528        |            -0.1        | 669.528        |       0.5       |     670.028        |

## PASS Results

### Candidate Table

| gene_symbol   | comparison_severity   | ab_arm   |      ks_p_ab |    mood_p_ab |     ks_p_age |   mood_p_age |   med_ab_case |   med_ab_syn |   med_age_case |   med_age_syn |   age_ratio_case_vs_syn |   p_component |   age_component |   distance_to_pass |   bonferroni_threshold | is_literature_chip_gene   |
|:--------------|:----------------------|:---------|-------------:|-------------:|-------------:|-------------:|--------------:|-------------:|---------------:|--------------:|------------------------:|--------------:|----------------:|-------------------:|-----------------------:|:--------------------------|
| TET2          | lof                   | adj      | 0            | 3.02004e-115 | 1.17958e-162 | 2.08185e-141 |          0.25 |         0.45 |             60 |            50 |                     1.2 |  2.05363e-112 |               0 |       2.05363e-112 |             0.00147059 | True                      |
| TET2          | lof                   | adj      | 0            | 3.02004e-115 | 1.17958e-162 | 2.08185e-141 |          0.25 |         0.45 |             60 |            50 |                     1.2 |  2.05363e-112 |               0 |       2.05363e-112 |             0.00147059 | True                      |
| TET2          | lof                   | raw      | 0            | 1.05319e-205 | 1.17958e-162 | 2.08185e-141 |          0.2  |         0.45 |             60 |            50 |                     1.2 |  1.41566e-138 |               0 |       1.41566e-138 |             0.00147059 | True                      |
| TET2          | lof                   | raw      | 0            | 1.05319e-205 | 1.17958e-162 | 2.08185e-141 |          0.2  |         0.45 |             60 |            50 |                     1.2 |  1.41566e-138 |               0 |       1.41566e-138 |             0.00147059 | True                      |
| TET2          | missense_high         | adj      | 2.64958e-31  | 2.67975e-08  | 3.50193e-15  | 1.03535e-10  |          0.3  |         0.45 |             60 |            50 |                     1.2 |  1.71504e-05  |               0 |       1.71504e-05  |             0.0015625  | True                      |
| TET2          | missense_high         | adj      | 2.64958e-31  | 2.67975e-08  | 3.50193e-15  | 1.03535e-10  |          0.3  |         0.45 |             60 |            50 |                     1.2 |  1.71504e-05  |               0 |       1.71504e-05  |             0.0015625  | True                      |
| TET2          | missense_high         | raw      | 1.10522e-93  | 3.43707e-18  | 3.50193e-15  | 1.03535e-10  |          0.2  |         0.45 |             60 |            50 |                     1.2 |  6.62623e-08  |               0 |       6.62623e-08  |             0.0015625  | True                      |
| TET2          | missense_high         | raw      | 1.10522e-93  | 3.43707e-18  | 3.50193e-15  | 1.03535e-10  |          0.2  |         0.45 |             60 |            50 |                     1.2 |  6.62623e-08  |               0 |       6.62623e-08  |             0.0015625  | True                      |
| TET2          | missense_sens         | adj      | 1.19838e-116 | 1.66721e-22  | 5.82778e-35  | 3.41052e-31  |          0.3  |         0.45 |             60 |            50 |                     1.2 |  1.06701e-19  |               0 |       1.06701e-19  |             0.0015625  | True                      |
| TET2          | missense_sens         | adj      | 1.19838e-116 | 1.66721e-22  | 5.82778e-35  | 3.41052e-31  |          0.3  |         0.45 |             60 |            50 |                     1.2 |  1.06701e-19  |               0 |       1.06701e-19  |             0.0015625  | True                      |
| TET2          | missense_sens         | raw      | 0            | 1.02083e-49  | 5.82778e-35  | 3.41052e-31  |          0.2  |         0.45 |             60 |            50 |                     1.2 |  2.18273e-28  |               0 |       2.18273e-28  |             0.0015625  | True                      |
| TET2          | missense_sens         | raw      | 0            | 1.02083e-49  | 5.82778e-35  | 3.41052e-31  |          0.2  |         0.45 |             60 |            50 |                     1.2 |  2.18273e-28  |               0 |       2.18273e-28  |             0.0015625  | True                      |

## PASS Plots

### TET2 (NM_001127208.3) - lof [raw]
- AB median case/syn: 0.200 / 0.450
- Age median case/syn: 60.0 / 50.0
- CHIP criteria pass: True | Closeness score: 1.41566e-138 (p_component=1.41566e-138, age_component=0)
- KS p (AB/Age): 0.000e+00 / 1.180e-162
- Mood p (AB/Age): 1.053e-205 / 2.082e-141

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/pass/TET2_NM_001127208.3_raw_lof_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/pass/TET2_NM_001127208.3_raw_lof_overlay.png)

## FAIL Plots

### DNMT3A (NM_022552.5) - lof [adj]
- AB median case/syn: 0.250 / 0.450
- Age median case/syn: 60.0 / 55.0
- CHIP criteria pass: False | Closeness score: 0.0454545 (p_component=6.16548e-56, age_component=0.0454545)
- KS p (AB/Age): 0.000e+00 / 9.067e-59
- Mood p (AB/Age): 7.511e-172 / 1.208e-60

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/DNMT3A_NM_022552.5_adj_lof_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/DNMT3A_NM_022552.5_adj_lof_overlay.png)

### ASXL1 (NM_015338.6) - lof [adj]
- AB median case/syn: 0.300 / 0.450
- Age median case/syn: 60.0 / 55.0
- CHIP criteria pass: False | Closeness score: 0.0454545 (p_component=4.11302e-16, age_component=0.0454545)
- KS p (AB/Age): 6.474e-154 / 6.049e-19
- Mood p (AB/Age): 1.487e-37 / 5.845e-20

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/ASXL1_NM_015338.6_adj_lof_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/ASXL1_NM_015338.6_adj_lof_overlay.png)

### PPM1D (NM_003620.4) - lof [adj]
- AB median case/syn: 0.300 / 0.450
- Age median case/syn: 60.0 / 55.0
- CHIP criteria pass: False | Closeness score: 0.0454545 (p_component=1.08264e-10, age_component=0.0454545)
- KS p (AB/Age): 1.623e-82 / 1.592e-13
- Mood p (AB/Age): 5.904e-22 / 3.956e-15

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/PPM1D_NM_003620.4_adj_lof_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/PPM1D_NM_003620.4_adj_lof_overlay.png)

### SF3B1 (NM_012433.4) - missense_sens [adj]
- AB median case/syn: 0.300 / 0.450
- Age median case/syn: 60.0 / 55.0
- CHIP criteria pass: False | Closeness score: 0.0454846 (p_component=3.00725e-05, age_component=0.0454545)
- KS p (AB/Age): 3.204e-45 / 4.699e-08
- Mood p (AB/Age): 6.994e-13 / 6.154e-09

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/SF3B1_NM_012433.4_adj_missense_sens_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/SF3B1_NM_012433.4_adj_missense_sens_overlay.png)

### JAK2 (NM_004972.4) - missense_high [raw]
- AB median case/syn: 0.350 / 0.450
- Age median case/syn: 55.0 / 55.0
- CHIP criteria pass: False | Closeness score: 0.790848 (p_component=0.290848, age_component=0.5)
- KS p (AB/Age): 1.619e-197 / 4.544e-04
- Mood p (AB/Age): 3.099e-23 / 4.003e-05

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/JAK2_NM_004972.4_raw_missense_high_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/JAK2_NM_004972.4_raw_missense_high_overlay.png)

### TP53 (NM_000546.6) - missense_high [adj]
- AB median case/syn: 0.450 / 0.450
- Age median case/syn: 60.0 / 55.0
- CHIP criteria pass: False | Closeness score: 20.9079 (p_component=20.8625, age_component=0.0454545)
- KS p (AB/Age): 1.403e-13 / 3.260e-02
- Mood p (AB/Age): 9.053e-03 / 4.685e-03

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/TP53_NM_000546.6_adj_missense_high_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/TP53_NM_000546.6_adj_missense_high_overlay.png)

### SRSF2 (NM_001195427.2) - missense_high [adj]
- AB median case/syn: 0.325 / 0.450
- Age median case/syn: 47.5 / 55.0
- CHIP criteria pass: False | Closeness score: 538.355 (p_component=537.173, age_component=1.18182)
- KS p (AB/Age): 1.683e-01 / 5.180e-01
- Mood p (AB/Age): 1.606e-01 / 8.393e-01

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/SRSF2_NM_001195427.2_adj_missense_high_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/SRSF2_NM_001195427.2_adj_missense_high_overlay.png)

### LOC107987044 (XM_017015394.2) - lof [adj]
- AB median case/syn: 0.450 / 0.500
- Age median case/syn: 50.0 / 50.0
- CHIP criteria pass: False | Closeness score: 670.028 (p_component=669.528, age_component=0.5)
- KS p (AB/Age): 5.819e-12 / 9.846e-01
- Mood p (AB/Age): 5.174e-06 / 6.782e-01

![supp-grid](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/LOC107987044_XM_017015394.2_adj_lof_grid.png)

![overlay](/Users/rpanchal/Desktop/Constraint/chip_analysis/plots_test_summary/fail/LOC107987044_XM_017015394.2_adj_lof_overlay.png)
