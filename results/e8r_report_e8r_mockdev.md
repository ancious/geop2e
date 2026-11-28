# e8r re-acquisition report — source `e8r_mockdev.json`

# ⚠ SMOKE / DEVELOPMENT-DATA REPORT — NOT TEST RESULTS ⚠

- this source ran on DEVELOPMENT scans with --allow-mock; every table below is smoke-validation only

- statistical unit: part -> acquisition -> computational trial (nested)
- expected trials per acquisition: 1

## 1. Per acquisition

| P/acq | ref p2m med | unpert med (cal arm) | arm success k/n (pooled p2m med mm) |
|---|---|---|---|
| P2_acq0_dev | 0.120 | 0.300 | icp_p2p 0/1 (0.122); icp_p2plane 0/1 (0.122); gicp 0/1 (0.121); trimmed_icp 0/1 (0.122); geop2e_e8 0/1 (0.489); geop2e_all 0/1 (0.124); geop2e_cal_oracle 0/1 (0.124) |

## 2. Per part (test acquisitions vs e8e development)

| P | #test acqs | arm | test success (per acq, total) | dev success/n | dev pooled med |
|---|---|---|---|---|---|
| P2 | 1 | icp_p2p | 0/1 (tot 0/1) | 2/10 | 0.122 |
| P2 | 1 | icp_p2plane | 0/1 (tot 0/1) | 2/10 | 0.122 |
| P2 | 1 | gicp | 0/1 (tot 0/1) | 2/10 | 0.121 |
| P2 | 1 | trimmed_icp | 0/1 (tot 0/1) | 2/10 | 0.122 |
| P2 | 1 | geop2e_e8 | 0/1 (tot 0/1) | 0/10 | 0.489 |
| P2 | 1 | geop2e_all | 0/1 (tot 0/1) | 2/10 | 0.124 |
| P2 | 1 | geop2e_cal_oracle | 0/1 (tot 0/1) | 2/10 | 0.124 |

## 3. Pooled (all test acquisitions)

| arm | trial-level success | COMPLETE acquisitions (1/1) | Wilson 95% CI (unit=complete acquisition) |
|---|---|---|---|
| icp_p2p | 0/1 | 0/1 | [0.000, 0.793] |
| icp_p2plane | 0/1 | 0/1 | [0.000, 0.793] |
| gicp | 0/1 | 0/1 | [0.000, 0.793] |
| trimmed_icp | 0/1 | 0/1 | [0.000, 0.793] |
| geop2e_e8 | 0/1 | 0/1 | [0.000, 0.793] |
| geop2e_all | 0/1 | 0/1 | [0.000, 0.793] |
| geop2e_cal_oracle | 0/1 | 0/1 | [0.000, 0.793] |

_Nested structure: trial-level counts overstate independent evidence; the acquisition-level Wilson CI (complete acquisitions only) is the honest summary. Dev-vs-test pairing holds per trial index (same per-part seeds)._