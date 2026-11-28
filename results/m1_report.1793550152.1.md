# M1 sensitivity readout (pre-frozen criterion)
cohort: arm physical: run_id=17934685894002798 shards=6 inputs=450 | arm synthetic: run_id=17934685894002798 shards=3 inputs=2700

- paired endpoints on the SAME eligible intersection; McNemar Holm-adjusted within block; cluster bootstrap CI (part/design clusters); CP95 upper bound on loss (verdict gate, not a Wilson-overlap heuristic)
- verdict: supports stability requires delta >= -5pp AND paired median p50 within tolerance AND CP95 loss upper <= 5pp


## arm = physical — single-acquisition development profiles (physical scans)


### crop30 / profile `calib` — default: 61/150 valid (Wilson [0.331,0.487]), med 0.3787 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.2340) | supports stability |
| dh0.5 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3764) | supports stability |
| dh0.5_mu0.1 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3785) | supports stability |
| dh0.5_mu10.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3786) | supports stability |
| dh2.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3784) | supports stability |
| dh2.0_mu0.1 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3784) | supports stability |
| dh2.0_mu10.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3785) | supports stability |
| dh4.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3784) | supports stability |
| mu0.01 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3788) | supports stability |
| mu0.1 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3788) | supports stability |
| mu10.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3787) | supports stability |
| mu100.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3785) | supports stability |
| r0.5 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3788) | supports stability |
| r0.5_th0.5 | 60/150 | -0.7 ([-2.0,+0.0]) | 1/0 | 1.000 | 0.031 | +0.0001 (v-med 0.3923) | supports stability |
| r0.5_th2.0 | 60/150 | -0.7 ([-2.0,+0.0]) | 1/0 | 1.000 | 0.031 | -0.0004 (v-med 0.2734) | supports stability |
| r0.75 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3706) | supports stability |
| r1.5 | 59/150 | -1.3 ([-4.0,+0.0]) | 2/0 | 1.000 | 0.041 | +0.0000 (v-med 0.3756) | supports stability |
| r2.0 | 30/150 | -20.7 ([-51.3,+0.0]) | 31/0 | 0.000 | 0.269 | +0.0241 (v-med 1.9249) | sensitive |
| r2.0_th0.5 | 24/150 | -24.7 ([-55.3,+0.0]) | 37/0 | 0.000 | 0.311 | +0.1472 (v-med 1.9815) | sensitive |
| r2.0_th2.0 | 31/150 | -20.0 ([-48.0,+0.0]) | 30/0 | 0.000 | 0.261 | +0.0129 (v-med 2.0061) | sensitive |
| th0.5 | 61/150 | +0.0 ([-2.0,+2.0]) | 1/1 | 1.000 | 0.031 | +0.0007 (v-med 0.4325) | supports stability |
| th0.75 | 62/150 | +0.7 ([+0.0,+2.0]) | 0/1 | 1.000 | 0.020 | +0.0001 (v-med 0.3811) | supports stability |
| th1.5 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.2774) | supports stability |
| th2.0 | 60/150 | -0.7 ([-2.0,+0.0]) | 1/0 | 1.000 | 0.031 | -0.0002 (v-med 0.2887) | supports stability |

### crop30 / profile `common_all` — default: 61/150 valid (Wilson [0.331,0.487]), med 0.3993 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.2714) | supports stability |
| dh0.5 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3993) | supports stability |
| dh0.5_mu0.1 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3993) | supports stability |
| dh0.5_mu10.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3993) | supports stability |
| dh2.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3993) | supports stability |
| dh2.0_mu0.1 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3993) | supports stability |
| dh2.0_mu10.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3993) | supports stability |
| dh4.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3993) | supports stability |
| mu0.01 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3993) | supports stability |
| mu0.1 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3993) | supports stability |
| mu10.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3993) | supports stability |
| mu100.0 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.3993) | supports stability |
| r0.5 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3993) | supports stability |
| r0.5_th0.5 | 60/150 | -0.7 ([-2.0,+0.0]) | 1/0 | 1.000 | 0.031 | +0.0003 (v-med 0.3821) | supports stability |
| r0.5_th2.0 | 60/150 | -0.7 ([-2.0,+0.0]) | 1/0 | 1.000 | 0.031 | -0.0022 (v-med 0.2734) | supports stability |
| r0.75 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.3795) | supports stability |
| r1.5 | 59/150 | -1.3 ([-4.0,+0.0]) | 2/0 | 1.000 | 0.041 | +0.0000 (v-med 0.3988) | supports stability |
| r2.0 | 38/150 | -15.3 ([-46.0,+0.0]) | 23/0 | 0.000 | 0.210 | +0.0005 (v-med 1.9850) | sensitive |
| r2.0_th0.5 | 38/150 | -15.3 ([-46.0,+0.0]) | 23/0 | 0.000 | 0.210 | +0.0425 (v-med 1.8998) | sensitive |
| r2.0_th2.0 | 40/150 | -14.0 ([-42.0,+0.0]) | 21/0 | 0.000 | 0.195 | +0.0001 (v-med 1.9251) | sensitive |
| th0.5 | 60/150 | -0.7 ([-2.0,+0.0]) | 1/0 | 1.000 | 0.031 | +0.0004 (v-med 0.4029) | supports stability |
| th0.75 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0001 (v-med 0.4009) | supports stability |
| th1.5 | 61/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0003 (v-med 0.2774) | supports stability |
| th2.0 | 60/150 | -0.7 ([-2.0,+0.0]) | 1/0 | 1.000 | 0.031 | -0.0005 (v-med 0.2886) | supports stability |

### crop50 / profile `calib` — default: 134/150 valid (Wilson [0.834,0.933]), med 0.1458 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1368) | supports stability |
| dh0.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1441) | supports stability |
| dh0.5_mu0.1 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1441) | supports stability |
| dh0.5_mu10.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1441) | supports stability |
| dh2.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1458) | supports stability |
| dh2.0_mu0.1 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1458) | supports stability |
| dh2.0_mu10.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1458) | supports stability |
| dh4.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1458) | supports stability |
| mu0.01 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1458) | supports stability |
| mu0.1 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1458) | supports stability |
| mu10.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1458) | supports stability |
| mu100.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1455) | supports stability |
| r0.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1430) | supports stability |
| r0.5_th0.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1453) | supports stability |
| r0.5_th2.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1369) | supports stability |
| r0.75 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1467) | supports stability |
| r1.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1466) | supports stability |
| r2.0 | 97/150 | -24.7 ([-52.7,+0.0]) | 37/0 | 0.000 | 0.311 | +0.0005 (v-med 0.1878) | sensitive |
| r2.0_th0.5 | 93/150 | -27.3 ([-59.3,+0.0]) | 41/0 | 0.000 | 0.340 | +0.0008 (v-med 0.1914) | sensitive |
| r2.0_th2.0 | 98/150 | -24.0 ([-50.7,+0.0]) | 36/0 | 0.000 | 0.304 | +0.0009 (v-med 0.1751) | sensitive |
| th0.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1476) | supports stability |
| th0.75 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1476) | supports stability |
| th1.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1369) | supports stability |
| th2.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1368) | supports stability |

### crop50 / profile `common_all` — default: 134/150 valid (Wilson [0.834,0.933]), med 0.1517 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1380) | supports stability |
| dh0.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1504) | supports stability |
| dh0.5_mu0.1 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1504) | supports stability |
| dh0.5_mu10.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1504) | supports stability |
| dh2.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1517) | supports stability |
| dh2.0_mu0.1 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1517) | supports stability |
| dh2.0_mu10.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1517) | supports stability |
| dh4.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1517) | supports stability |
| mu0.01 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1517) | supports stability |
| mu0.1 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1517) | supports stability |
| mu10.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1517) | supports stability |
| mu100.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1517) | supports stability |
| r0.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1492) | supports stability |
| r0.5_th0.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1511) | supports stability |
| r0.5_th2.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1382) | supports stability |
| r0.75 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1520) | supports stability |
| r1.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1521) | supports stability |
| r2.0 | 113/150 | -14.0 ([-42.0,+0.0]) | 21/0 | 0.000 | 0.195 | +0.0000 (v-med 0.1529) | sensitive |
| r2.0_th0.5 | 110/150 | -16.0 ([-48.0,+0.0]) | 24/0 | 0.000 | 0.218 | +0.0001 (v-med 0.1529) | sensitive |
| r2.0_th2.0 | 114/150 | -13.3 ([-40.0,+0.0]) | 20/0 | 0.000 | 0.188 | +0.0000 (v-med 0.1467) | sensitive |
| th0.5 | 133/150 | -0.7 ([-2.0,+0.0]) | 1/0 | 1.000 | 0.031 | +0.0000 (v-med 0.1522) | supports stability |
| th0.75 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1522) | supports stability |
| th1.5 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1384) | supports stability |
| th2.0 | 134/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1381) | supports stability |

### intact / profile `calib` — default: 150/150 valid (Wilson [0.975,1.000]), med 0.1410 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1410) | supports stability |
| dh0.5 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| dh0.5_mu0.1 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1410) | supports stability |
| dh0.5_mu10.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| dh2.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| dh2.0_mu0.1 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1410) | supports stability |
| dh2.0_mu10.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| dh4.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| mu0.01 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1410) | supports stability |
| mu0.1 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1410) | supports stability |
| mu10.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| mu100.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1410) | supports stability |
| r0.5 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| r0.5_th0.5 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| r0.5_th2.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0001 (v-med 0.1411) | supports stability |
| r0.75 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| r1.5 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1409) | supports stability |
| r2.0 | 122/150 | -18.7 ([-56.0,+0.0]) | 28/0 | 0.000 | 0.247 | +0.0000 (v-med 0.1454) | sensitive |
| r2.0_th0.5 | 120/150 | -20.0 ([-60.0,+0.0]) | 30/0 | 0.000 | 0.261 | +0.0000 (v-med 0.1474) | sensitive |
| r2.0_th2.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| th0.5 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0001 (v-med 0.1447) | supports stability |
| th0.75 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1448) | supports stability |
| th1.5 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |
| th2.0 | 150/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1410) | supports stability |

### intact / profile `common_all` — default: 148/150 valid (Wilson [0.953,0.996]), med 0.1474 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 146/150 | -1.3 ([-4.0,+0.0]) | 2/0 | 1.000 | 0.041 | -0.0000 (v-med 0.1474) | supports stability |
| dh0.5 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1474) | supports stability |
| dh0.5_mu0.1 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1474) | supports stability |
| dh0.5_mu10.0 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1474) | supports stability |
| dh2.0 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1474) | supports stability |
| dh2.0_mu0.1 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1474) | supports stability |
| dh2.0_mu10.0 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1474) | supports stability |
| dh4.0 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1474) | supports stability |
| mu0.01 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1474) | supports stability |
| mu0.1 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | -0.0000 (v-med 0.1474) | supports stability |
| mu10.0 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1474) | supports stability |
| mu100.0 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1474) | supports stability |
| r0.5 | 148/150 | +0.0 ([+0.0,+0.0]) | 2/2 | 1.000 | 0.041 | +0.0000 (v-med 0.1475) | supports stability |
| r0.5_th0.5 | 150/150 | +1.3 ([+0.0,+4.0]) | 0/2 | 1.000 | 0.020 | +0.0000 (v-med 0.1476) | supports stability |
| r0.5_th2.0 | 150/150 | +1.3 ([+0.0,+4.0]) | 0/2 | 1.000 | 0.020 | +0.0000 (v-med 0.1471) | supports stability |
| r0.75 | 146/150 | -1.3 ([-4.0,+0.0]) | 2/0 | 1.000 | 0.041 | +0.0000 (v-med 0.1475) | supports stability |
| r1.5 | 150/150 | +1.3 ([+0.0,+4.0]) | 0/2 | 1.000 | 0.020 | -0.0000 (v-med 0.1473) | supports stability |
| r2.0 | 122/150 | -17.3 ([-56.0,+4.0]) | 28/2 | 0.000 | 0.247 | -0.0000 (v-med 0.1471) | sensitive |
| r2.0_th0.5 | 120/150 | -18.7 ([-60.0,+4.0]) | 30/2 | 0.000 | 0.261 | -0.0001 (v-med 0.1472) | sensitive |
| r2.0_th2.0 | 150/150 | +1.3 ([+0.0,+4.0]) | 0/2 | 1.000 | 0.020 | -0.0002 (v-med 0.1468) | supports stability |
| th0.5 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1476) | supports stability |
| th0.75 | 148/150 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.020 | +0.0000 (v-med 0.1474) | supports stability |
| th1.5 | 150/150 | +1.3 ([+0.0,+4.0]) | 0/2 | 1.000 | 0.020 | -0.0000 (v-med 0.1474) | supports stability |
| th2.0 | 150/150 | +1.3 ([+0.0,+4.0]) | 0/2 | 1.000 | 0.020 | -0.0000 (v-med 0.1470) | supports stability |

## arm = synthetic — Fusion360 synthetic gallery


### crop50_noise / profile `prod_e8` — default: 85/900 valid (Wilson [0.077,0.115]), med 0.1296 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 91/900 | +0.7 ([-0.1,+1.7]) | 2/8 | 1.000 | 0.007 | -0.0000 (v-med 0.1250) | supports stability |
| dh0.5 | 87/900 | +0.2 ([-0.2,+0.7]) | 1/3 | 1.000 | 0.005 | -0.0000 (v-med 0.1288) | supports stability |
| dh0.5_mu0.1 | 88/900 | +0.3 ([-0.1,+0.8]) | 1/4 | 1.000 | 0.005 | -0.0000 (v-med 0.1287) | supports stability |
| dh0.5_mu10.0 | 87/900 | +0.2 ([-0.2,+0.7]) | 1/3 | 1.000 | 0.005 | -0.0000 (v-med 0.1289) | supports stability |
| dh2.0 | 85/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | -0.0000 (v-med 0.1305) | supports stability |
| dh2.0_mu0.1 | 85/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | -0.0000 (v-med 0.1305) | supports stability |
| dh2.0_mu10.0 | 85/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.1305) | supports stability |
| dh4.0 | 85/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | -0.0000 (v-med 0.1305) | supports stability |
| mu0.01 | 85/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | -0.0000 (v-med 0.1295) | supports stability |
| mu0.1 | 85/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | -0.0000 (v-med 0.1296) | supports stability |
| mu10.0 | 85/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.1296) | supports stability |
| mu100.0 | 85/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.1296) | supports stability |
| r0.5 | 102/900 | +1.9 ([+0.1,+4.3]) | 3/20 | 0.011 | 0.009 | -0.0001 (v-med 0.1231) | supports stability |
| r0.5_th0.5 | 100/900 | +1.7 ([-0.2,+4.1]) | 8/23 | 0.224 | 0.016 | -0.0001 (v-med 0.1232) | supports stability |
| r0.5_th2.0 | 113/900 | +3.1 ([+0.9,+5.7]) | 6/34 | 0.000 | 0.013 | -0.0003 (v-med 0.1218) | supports stability |
| r0.75 | 90/900 | +0.6 ([+0.1,+1.2]) | 1/6 | 1.000 | 0.005 | -0.0000 (v-med 0.1254) | supports stability |
| r1.5 | 80/900 | -0.6 ([-1.3,+0.0]) | 5/0 | 1.000 | 0.012 | +0.0000 (v-med 0.1321) | supports stability |
| r2.0 | 76/900 | -1.0 ([-1.9,-0.2]) | 10/1 | 0.234 | 0.019 | +0.0001 (v-med 0.1380) | supports stability |
| r2.0_th0.5 | 69/900 | -1.8 ([-3.4,-0.3]) | 22/6 | 0.082 | 0.035 | +0.0003 (v-med 0.1378) | supports stability |
| r2.0_th2.0 | 80/900 | -0.6 ([-2.1,+1.1]) | 14/9 | 1.000 | 0.024 | +0.0001 (v-med 0.1361) | supports stability |
| th0.5 | 81/900 | -0.4 ([-1.4,+0.4]) | 14/10 | 1.000 | 0.024 | +0.0000 (v-med 0.1301) | supports stability |
| th0.75 | 88/900 | +0.3 ([-0.4,+1.2]) | 6/9 | 1.000 | 0.013 | +0.0000 (v-med 0.1295) | supports stability |
| th1.5 | 83/900 | -0.2 ([-1.3,+0.7]) | 9/7 | 1.000 | 0.017 | -0.0000 (v-med 0.1302) | supports stability |
| th2.0 | 92/900 | +0.8 ([-0.1,+1.6]) | 7/14 | 1.000 | 0.015 | -0.0001 (v-med 0.1279) | supports stability |

### full / profile `prod_e8` — default: 412/900 valid (Wilson [0.425,0.490]), med 0.0431 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 419/900 | +0.8 ([-0.4,+2.2]) | 4/11 | 1.000 | 0.010 | -0.0000 (v-med 0.0382) | supports stability |
| dh0.5 | 413/900 | +0.1 ([-0.6,+0.7]) | 2/3 | 1.000 | 0.007 | -0.0000 (v-med 0.0390) | supports stability |
| dh0.5_mu0.1 | 414/900 | +0.2 ([-0.4,+0.8]) | 2/4 | 1.000 | 0.007 | -0.0000 (v-med 0.0389) | supports stability |
| dh0.5_mu10.0 | 414/900 | +0.2 ([-0.2,+0.7]) | 1/3 | 1.000 | 0.005 | -0.0000 (v-med 0.0390) | supports stability |
| dh2.0 | 411/900 | -0.1 ([-0.3,+0.0]) | 1/0 | 1.000 | 0.005 | +0.0000 (v-med 0.0434) | supports stability |
| dh2.0_mu0.1 | 412/900 | +0.0 ([-0.3,+0.3]) | 1/1 | 1.000 | 0.005 | +0.0000 (v-med 0.0433) | supports stability |
| dh2.0_mu10.0 | 411/900 | -0.1 ([-0.3,+0.0]) | 1/0 | 1.000 | 0.005 | +0.0000 (v-med 0.0434) | supports stability |
| dh4.0 | 411/900 | -0.1 ([-0.3,+0.0]) | 1/0 | 1.000 | 0.005 | +0.0000 (v-med 0.0434) | supports stability |
| mu0.01 | 412/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.0432) | supports stability |
| mu0.1 | 412/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.0432) | supports stability |
| mu10.0 | 412/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | -0.0000 (v-med 0.0432) | supports stability |
| mu100.0 | 412/900 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | -0.0000 (v-med 0.0432) | supports stability |
| r0.5 | 447/900 | +3.9 ([+0.0,+9.0]) | 6/41 | 0.000 | 0.013 | +0.0000 (v-med 0.0304) | supports stability |
| r0.5_th0.5 | 436/900 | +2.7 ([-1.3,+7.8]) | 20/44 | 0.074 | 0.032 | -0.0000 (v-med 0.0317) | supports stability |
| r0.5_th2.0 | 457/900 | +5.0 ([+0.9,+9.8]) | 8/53 | 0.000 | 0.016 | -0.0000 (v-med 0.0296) | supports stability |
| r0.75 | 425/900 | +1.4 ([-0.3,+4.1]) | 3/16 | 0.084 | 0.009 | +0.0000 (v-med 0.0371) | supports stability |
| r1.5 | 406/900 | -0.7 ([-1.8,+0.2]) | 8/2 | 1.000 | 0.016 | +0.0000 (v-med 0.0435) | supports stability |
| r2.0 | 397/900 | -1.7 ([-3.7,+0.0]) | 18/3 | 0.031 | 0.030 | +0.0000 (v-med 0.0514) | supports stability |
| r2.0_th0.5 | 377/900 | -3.9 ([-8.1,-0.3]) | 52/17 | 0.001 | 0.072 | +0.0000 (v-med 0.0497) | compatible, underpowered |
| r2.0_th2.0 | 409/900 | -0.3 ([-3.2,+1.9]) | 19/16 | 1.000 | 0.031 | +0.0000 (v-med 0.0433) | supports stability |
| th0.5 | 404/900 | -0.9 ([-3.4,+1.4]) | 28/20 | 1.000 | 0.042 | -0.0000 (v-med 0.0434) | supports stability |
| th0.75 | 410/900 | -0.2 ([-1.9,+1.4]) | 19/17 | 1.000 | 0.031 | -0.0000 (v-med 0.0431) | supports stability |
| th1.5 | 423/900 | +1.2 ([-0.3,+3.4]) | 7/18 | 0.779 | 0.015 | +0.0000 (v-med 0.0385) | supports stability |
| th2.0 | 423/900 | +1.2 ([-1.0,+3.6]) | 10/21 | 1.000 | 0.019 | +0.0000 (v-med 0.0388) | supports stability |

### occl30 — 8 input(s) produced NO metric cells (all error/skipped): d16_occl30_t19, d16_occl30_t29, d21_occl30_t13, d21_occl30_t23, d21_occl30_t7, d25_occl30_t5 …

### occl30 / profile `prod_e8` — default: 69/892 valid (Wilson [0.062,0.097]), med 0.1136 mm, default-errors 0, input_errors 0, skipped 8

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 75/892 | +0.7 ([+0.1,+1.3]) | 0/6 | 0.531 | 0.003 | -0.0000 (v-med 0.1108) | supports stability |
| dh0.5 | 72/892 | +0.3 ([+0.0,+0.9]) | 0/3 | 1.000 | 0.003 | +0.0000 (v-med 0.1128) | supports stability |
| dh0.5_mu0.1 | 71/892 | +0.2 ([-0.2,+0.8]) | 1/3 | 1.000 | 0.005 | -0.0000 (v-med 0.1131) | supports stability |
| dh0.5_mu10.0 | 71/892 | +0.2 ([-0.2,+0.8]) | 1/3 | 1.000 | 0.005 | -0.0000 (v-med 0.1128) | supports stability |
| dh2.0 | 69/892 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.1133) | supports stability |
| dh2.0_mu0.1 | 69/892 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.1137) | supports stability |
| dh2.0_mu10.0 | 68/892 | -0.1 ([-0.3,+0.0]) | 1/0 | 1.000 | 0.005 | -0.0000 (v-med 0.1134) | supports stability |
| dh4.0 | 69/892 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.1133) | supports stability |
| mu0.01 | 69/892 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.1136) | supports stability |
| mu0.1 | 69/892 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.003 | +0.0000 (v-med 0.1136) | supports stability |
| mu10.0 | 68/892 | -0.1 ([-0.3,+0.0]) | 1/0 | 1.000 | 0.005 | -0.0000 (v-med 0.1134) | supports stability |
| mu100.0 | 68/892 | -0.1 ([-0.3,+0.0]) | 1/0 | 1.000 | 0.005 | -0.0000 (v-med 0.1133) | supports stability |
| r0.5 | 83/892 | +1.6 ([+0.5,+2.7]) | 1/15 | 0.011 | 0.005 | -0.0001 (v-med 0.1059) | supports stability |
| r0.5_th0.5 | 80/892 | +1.2 ([-0.1,+2.6]) | 3/14 | 0.242 | 0.009 | -0.0001 (v-med 0.1053) | supports stability |
| r0.5_th2.0 | 85/892 | +1.8 ([+0.3,+3.3]) | 4/20 | 0.032 | 0.010 | -0.0002 (v-med 0.1050) | supports stability |
| r0.75 | 71/892 | +0.2 ([-0.2,+0.7]) | 1/3 | 1.000 | 0.005 | +0.0000 (v-med 0.1101) | supports stability |
| r1.5 | 61/892 | -0.9 ([-1.8,-0.1]) | 10/2 | 0.617 | 0.019 | +0.0000 (v-med 0.1201) | supports stability |
| r2.0 | 52/892 | -1.9 ([-3.4,-0.8]) | 17/0 | 0.000 | 0.028 | +0.0000 (v-med 0.1275) | supports stability |
| r2.0_th0.5 | 49/892 | -2.2 ([-4.1,-0.8]) | 23/3 | 0.002 | 0.036 | +0.0002 (v-med 0.1324) | supports stability |
| r2.0_th2.0 | 54/892 | -1.7 ([-3.1,-0.3]) | 19/4 | 0.052 | 0.031 | +0.0001 (v-med 0.1273) | supports stability |
| th0.5 | 61/892 | -0.9 ([-1.8,-0.2]) | 9/1 | 0.387 | 0.018 | +0.0000 (v-med 0.1151) | supports stability |
| th0.75 | 69/892 | +0.0 ([-0.7,+0.7]) | 5/5 | 1.000 | 0.012 | +0.0000 (v-med 0.1135) | supports stability |
| th1.5 | 66/892 | -0.3 ([-1.0,+0.4]) | 7/4 | 1.000 | 0.015 | +0.0000 (v-med 0.1151) | supports stability |
| th2.0 | 70/892 | +0.1 ([-0.6,+0.9]) | 5/6 | 1.000 | 0.012 | +0.0000 (v-med 0.1142) | supports stability |

cohort provenance: {"physical": {"n_inputs": 450, "n_shards": 6, "run_id": 17934685894002798}, "synthetic": {"n_inputs": 2700, "n_shards": 3, "run_id": 17934685894002798}}
