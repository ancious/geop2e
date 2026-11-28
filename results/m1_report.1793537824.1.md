# M1 sensitivity readout (pre-frozen criterion)
cohort: arm physical: run_id=17934685894002798 shards=5 inputs=372 | arm synthetic: run_id=17934685894002798 shards=2 inputs=1800

- paired endpoints on the SAME eligible intersection; McNemar Holm-adjusted within block; cluster bootstrap CI (part/design clusters); CP95 upper bound on loss (verdict gate, not a Wilson-overlap heuristic)
- verdict: supports stability requires delta >= -5pp AND paired median p50 within tolerance AND CP95 loss upper <= 5pp


## arm = physical — single-acquisition development profiles (physical scans)


### crop30 / profile `calib` — default: 34/120 valid (Wilson [0.210,0.370]), med 1.0501 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.9637) | supports stability |
| dh0.5 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0374) | supports stability |
| dh0.5_mu0.1 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0374) | supports stability |
| dh0.5_mu10.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0374) | supports stability |
| dh2.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0268) | supports stability |
| dh2.0_mu0.1 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0268) | supports stability |
| dh2.0_mu10.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0268) | supports stability |
| dh4.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0268) | supports stability |
| mu0.01 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0501) | supports stability |
| mu0.1 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0501) | supports stability |
| mu10.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0502) | supports stability |
| mu100.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0502) | supports stability |
| r0.5 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0389) | supports stability |
| r0.5_th0.5 | 33/120 | -0.8 ([-2.5,+0.0]) | 1/0 | 1.000 | 0.039 | +0.0001 (v-med 1.0840) | supports stability |
| r0.5_th2.0 | 33/120 | -0.8 ([-2.5,+0.0]) | 1/0 | 1.000 | 0.039 | -0.0174 (v-med 1.0606) | supports stability |
| r0.75 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0577) | supports stability |
| r1.5 | 32/120 | -1.7 ([-5.0,+0.0]) | 2/0 | 1.000 | 0.052 | +0.0000 (v-med 1.0787) | compatible, underpowered |
| r2.0 | 11/120 | -19.2 ([-57.5,+0.0]) | 23/0 | 0.000 | 0.260 | +0.0590 (v-med 2.1961) | sensitive |
| r2.0_th0.5 | 11/120 | -19.2 ([-57.5,+0.0]) | 23/0 | 0.000 | 0.260 | +0.1903 (v-med 2.2362) | sensitive |
| r2.0_th2.0 | 13/120 | -17.5 ([-52.5,+0.0]) | 21/0 | 0.000 | 0.242 | +0.0161 (v-med 2.2173) | sensitive |
| th0.5 | 34/120 | +0.0 ([-2.5,+2.5]) | 1/1 | 1.000 | 0.039 | +0.0027 (v-med 1.0994) | supports stability |
| th0.75 | 35/120 | +0.8 ([+0.0,+2.5]) | 0/1 | 1.000 | 0.025 | +0.0001 (v-med 0.9987) | supports stability |
| th1.5 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0003 (v-med 1.0824) | supports stability |
| th2.0 | 33/120 | -0.8 ([-2.5,+0.0]) | 1/0 | 1.000 | 0.039 | -0.0016 (v-med 1.1020) | supports stability |

### crop30 / profile `common_all` — default: 34/120 valid (Wilson [0.210,0.370]), med 1.1208 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0972) | supports stability |
| dh0.5 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0989) | supports stability |
| dh0.5_mu0.1 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0989) | supports stability |
| dh0.5_mu10.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0983) | supports stability |
| dh2.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0847) | supports stability |
| dh2.0_mu0.1 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0847) | supports stability |
| dh2.0_mu10.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.0848) | supports stability |
| dh4.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.0847) | supports stability |
| mu0.01 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.1208) | supports stability |
| mu0.1 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.1208) | supports stability |
| mu10.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.1208) | supports stability |
| mu100.0 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 1.1208) | supports stability |
| r0.5 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.1129) | supports stability |
| r0.5_th0.5 | 33/120 | -0.8 ([-2.5,+0.0]) | 1/0 | 1.000 | 0.039 | +0.0006 (v-med 1.0541) | supports stability |
| r0.5_th2.0 | 33/120 | -0.8 ([-2.5,+0.0]) | 1/0 | 1.000 | 0.039 | -0.0193 (v-med 1.0606) | supports stability |
| r0.75 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 1.1186) | supports stability |
| r1.5 | 32/120 | -1.7 ([-5.0,+0.0]) | 2/0 | 1.000 | 0.052 | +0.0000 (v-med 1.2237) | compatible, underpowered |
| r2.0 | 11/120 | -19.2 ([-57.5,+0.0]) | 23/0 | 0.000 | 0.260 | +0.0142 (v-med 2.2345) | sensitive |
| r2.0_th0.5 | 11/120 | -19.2 ([-57.5,+0.0]) | 23/0 | 0.000 | 0.260 | +0.2199 (v-med 2.2345) | sensitive |
| r2.0_th2.0 | 13/120 | -17.5 ([-52.5,+0.0]) | 21/0 | 0.000 | 0.242 | +0.0024 (v-med 2.1761) | sensitive |
| th0.5 | 33/120 | -0.8 ([-2.5,+0.0]) | 1/0 | 1.000 | 0.039 | +0.0027 (v-med 1.0208) | supports stability |
| th0.75 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0002 (v-med 1.0634) | supports stability |
| th1.5 | 34/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0015 (v-med 1.0911) | supports stability |
| th2.0 | 33/120 | -0.8 ([-2.5,+0.0]) | 1/0 | 1.000 | 0.039 | -0.0041 (v-med 1.1020) | supports stability |

### crop50 / profile `calib` — default: 104/120 valid (Wilson [0.794,0.916]), med 0.1804 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1359) | supports stability |
| dh0.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1751) | supports stability |
| dh0.5_mu0.1 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1751) | supports stability |
| dh0.5_mu10.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1751) | supports stability |
| dh2.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1804) | supports stability |
| dh2.0_mu0.1 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1804) | supports stability |
| dh2.0_mu10.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1804) | supports stability |
| dh4.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1804) | supports stability |
| mu0.01 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1804) | supports stability |
| mu0.1 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1804) | supports stability |
| mu10.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1804) | supports stability |
| mu100.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1790) | supports stability |
| r0.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1744) | supports stability |
| r0.5_th0.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1772) | supports stability |
| r0.5_th2.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1358) | supports stability |
| r0.75 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1857) | supports stability |
| r1.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1857) | supports stability |
| r2.0 | 83/120 | -17.5 ([-52.5,+0.0]) | 21/0 | 0.000 | 0.242 | +0.0005 (v-med 0.1863) | sensitive |
| r2.0_th0.5 | 80/120 | -20.0 ([-60.0,+0.0]) | 24/0 | 0.000 | 0.270 | +0.0007 (v-med 0.1890) | sensitive |
| r2.0_th2.0 | 84/120 | -16.7 ([-50.0,+0.0]) | 20/0 | 0.000 | 0.233 | +0.0009 (v-med 0.1732) | sensitive |
| th0.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1878) | supports stability |
| th0.75 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1878) | supports stability |
| th1.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1360) | supports stability |
| th2.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1358) | supports stability |

### crop50 / profile `common_all` — default: 104/120 valid (Wilson [0.794,0.916]), med 0.1853 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1355) | supports stability |
| dh0.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1765) | supports stability |
| dh0.5_mu0.1 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1765) | supports stability |
| dh0.5_mu10.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1765) | supports stability |
| dh2.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1853) | supports stability |
| dh2.0_mu0.1 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1853) | supports stability |
| dh2.0_mu10.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1853) | supports stability |
| dh4.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1853) | supports stability |
| mu0.01 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1853) | supports stability |
| mu0.1 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1853) | supports stability |
| mu10.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1853) | supports stability |
| mu100.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1853) | supports stability |
| r0.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1743) | supports stability |
| r0.5_th0.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1765) | supports stability |
| r0.5_th2.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1356) | supports stability |
| r0.75 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1889) | supports stability |
| r1.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1889) | supports stability |
| r2.0 | 83/120 | -17.5 ([-52.5,+0.0]) | 21/0 | 0.000 | 0.242 | +0.0000 (v-med 0.1889) | sensitive |
| r2.0_th0.5 | 80/120 | -20.0 ([-60.0,+0.0]) | 24/0 | 0.000 | 0.270 | +0.0004 (v-med 0.1862) | sensitive |
| r2.0_th2.0 | 84/120 | -16.7 ([-50.0,+0.0]) | 20/0 | 0.000 | 0.233 | +0.0001 (v-med 0.1476) | sensitive |
| th0.5 | 103/120 | -0.8 ([-2.5,+0.0]) | 1/0 | 1.000 | 0.039 | -0.0000 (v-med 0.1877) | supports stability |
| th0.75 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | +0.0000 (v-med 0.1889) | supports stability |
| th1.5 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1358) | supports stability |
| th2.0 | 104/120 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.025 | -0.0000 (v-med 0.1357) | supports stability |

### intact / profile `calib` — default: 132/132 valid (Wilson [0.972,1.000]), med 0.1448 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1329) | supports stability |
| dh0.5 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1448) | supports stability |
| dh0.5_mu0.1 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1448) | supports stability |
| dh0.5_mu10.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1448) | supports stability |
| dh2.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1448) | supports stability |
| dh2.0_mu0.1 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1448) | supports stability |
| dh2.0_mu10.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1448) | supports stability |
| dh4.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1448) | supports stability |
| mu0.01 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1448) | supports stability |
| mu0.1 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1448) | supports stability |
| mu10.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1448) | supports stability |
| mu100.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1448) | supports stability |
| r0.5 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1448) | supports stability |
| r0.5_th0.5 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1451) | supports stability |
| r0.5_th2.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0001 (v-med 0.1330) | supports stability |
| r0.75 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1453) | supports stability |
| r1.5 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1448) | supports stability |
| r2.0 | 104/132 | -21.2 ([-63.6,+0.0]) | 28/0 | 0.000 | 0.279 | +0.0000 (v-med 0.1501) | sensitive |
| r2.0_th0.5 | 102/132 | -22.7 ([-68.2,+0.0]) | 30/0 | 0.000 | 0.295 | +0.0000 (v-med 0.1480) | sensitive |
| r2.0_th2.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0002 (v-med 0.1410) | supports stability |
| th0.5 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0001 (v-med 0.1454) | supports stability |
| th0.75 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0001 (v-med 0.1454) | supports stability |
| th1.5 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1448) | supports stability |
| th2.0 | 132/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1330) | supports stability |

### intact / profile `common_all` — default: 130/132 valid (Wilson [0.946,0.996]), med 0.1481 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 128/132 | -1.5 ([-4.5,+0.0]) | 2/0 | 1.000 | 0.047 | -0.0000 (v-med 0.1342) | supports stability |
| dh0.5 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1481) | supports stability |
| dh0.5_mu0.1 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1481) | supports stability |
| dh0.5_mu10.0 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1481) | supports stability |
| dh2.0 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1481) | supports stability |
| dh2.0_mu0.1 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1481) | supports stability |
| dh2.0_mu10.0 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1481) | supports stability |
| dh4.0 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1481) | supports stability |
| mu0.01 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1481) | supports stability |
| mu0.1 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1481) | supports stability |
| mu10.0 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1481) | supports stability |
| mu100.0 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | +0.0000 (v-med 0.1481) | supports stability |
| r0.5 | 130/132 | +0.0 ([+0.0,+0.0]) | 2/2 | 1.000 | 0.047 | +0.0000 (v-med 0.1479) | supports stability |
| r0.5_th0.5 | 132/132 | +1.5 ([+0.0,+4.5]) | 0/2 | 1.000 | 0.022 | +0.0000 (v-med 0.1466) | supports stability |
| r0.5_th2.0 | 132/132 | +1.5 ([+0.0,+4.5]) | 0/2 | 1.000 | 0.022 | -0.0001 (v-med 0.1337) | supports stability |
| r0.75 | 128/132 | -1.5 ([-4.5,+0.0]) | 2/0 | 1.000 | 0.047 | +0.0000 (v-med 0.1491) | supports stability |
| r1.5 | 132/132 | +1.5 ([+0.0,+4.5]) | 0/2 | 1.000 | 0.022 | -0.0000 (v-med 0.1473) | supports stability |
| r2.0 | 104/132 | -19.7 ([-63.6,+4.2]) | 28/2 | 0.000 | 0.279 | -0.0000 (v-med 0.1480) | sensitive |
| r2.0_th0.5 | 102/132 | -21.2 ([-68.2,+4.2]) | 30/2 | 0.000 | 0.295 | -0.0000 (v-med 0.1472) | sensitive |
| r2.0_th2.0 | 132/132 | +1.5 ([+0.0,+4.5]) | 0/2 | 1.000 | 0.022 | -0.0002 (v-med 0.1335) | supports stability |
| th0.5 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0001 (v-med 0.1476) | supports stability |
| th0.75 | 130/132 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.022 | -0.0000 (v-med 0.1474) | supports stability |
| th1.5 | 132/132 | +1.5 ([+0.0,+4.5]) | 0/2 | 1.000 | 0.022 | -0.0001 (v-med 0.1476) | supports stability |
| th2.0 | 132/132 | +1.5 ([+0.0,+4.5]) | 0/2 | 1.000 | 0.022 | -0.0001 (v-med 0.1336) | supports stability |

## arm = synthetic — Fusion360 synthetic gallery


### crop50_noise / profile `prod_e8` — default: 75/600 valid (Wilson [0.101,0.154]), med 0.1392 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 78/600 | +0.5 ([-0.5,+1.8]) | 2/5 | 1.000 | 0.010 | -0.0000 (v-med 0.1329) | supports stability |
| dh0.5 | 76/600 | +0.2 ([-0.3,+0.8]) | 1/2 | 1.000 | 0.008 | -0.0000 (v-med 0.1371) | supports stability |
| dh0.5_mu0.1 | 76/600 | +0.2 ([-0.3,+0.8]) | 1/2 | 1.000 | 0.008 | -0.0000 (v-med 0.1368) | supports stability |
| dh0.5_mu10.0 | 76/600 | +0.2 ([-0.3,+0.8]) | 1/2 | 1.000 | 0.008 | -0.0000 (v-med 0.1371) | supports stability |
| dh2.0 | 75/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1392) | supports stability |
| dh2.0_mu0.1 | 75/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1392) | supports stability |
| dh2.0_mu10.0 | 75/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1392) | supports stability |
| dh4.0 | 75/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1392) | supports stability |
| mu0.01 | 75/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | -0.0000 (v-med 0.1387) | supports stability |
| mu0.1 | 75/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | -0.0000 (v-med 0.1390) | supports stability |
| mu10.0 | 75/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1391) | supports stability |
| mu100.0 | 75/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | -0.0000 (v-med 0.1388) | supports stability |
| r0.5 | 89/600 | +2.3 ([-0.2,+6.0]) | 3/17 | 0.059 | 0.013 | -0.0001 (v-med 0.1290) | supports stability |
| r0.5_th0.5 | 87/600 | +2.0 ([-0.7,+5.7]) | 7/19 | 0.608 | 0.022 | -0.0001 (v-med 0.1302) | supports stability |
| r0.5_th2.0 | 98/600 | +3.8 ([+0.8,+7.5]) | 4/27 | 0.001 | 0.015 | -0.0004 (v-med 0.1269) | supports stability |
| r0.75 | 78/600 | +0.5 ([+0.0,+1.3]) | 1/4 | 1.000 | 0.008 | -0.0000 (v-med 0.1330) | supports stability |
| r1.5 | 71/600 | -0.7 ([-1.8,+0.0]) | 4/0 | 1.000 | 0.015 | +0.0000 (v-med 0.1420) | supports stability |
| r2.0 | 67/600 | -1.3 ([-2.7,-0.3]) | 9/1 | 0.473 | 0.026 | +0.0001 (v-med 0.1495) | supports stability |
| r2.0_th0.5 | 65/600 | -1.7 ([-3.3,+0.0]) | 15/5 | 0.828 | 0.038 | +0.0007 (v-med 0.1496) | supports stability |
| r2.0_th2.0 | 69/600 | -1.0 ([-2.8,+1.2]) | 12/6 | 1.000 | 0.032 | +0.0001 (v-med 0.1494) | supports stability |
| th0.5 | 72/600 | -0.5 ([-1.7,+0.8]) | 11/8 | 1.000 | 0.030 | +0.0001 (v-med 0.1388) | supports stability |
| th0.75 | 79/600 | +0.7 ([-0.2,+2.0]) | 4/8 | 1.000 | 0.015 | +0.0000 (v-med 0.1378) | supports stability |
| th1.5 | 73/600 | -0.3 ([-1.7,+1.0]) | 8/6 | 1.000 | 0.024 | -0.0001 (v-med 0.1379) | supports stability |
| th2.0 | 80/600 | +0.8 ([+0.2,+1.7]) | 4/9 | 1.000 | 0.015 | -0.0001 (v-med 0.1372) | supports stability |

### full / profile `prod_e8` — default: 338/600 valid (Wilson [0.523,0.602]), med 0.0244 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 341/600 | +0.5 ([-0.8,+2.0]) | 3/6 | 1.000 | 0.013 | -0.0000 (v-med 0.0244) | supports stability |
| dh0.5 | 338/600 | +0.0 ([-0.8,+0.7]) | 2/2 | 1.000 | 0.010 | -0.0000 (v-med 0.0244) | supports stability |
| dh0.5_mu0.1 | 339/600 | +0.2 ([-0.7,+1.0]) | 2/3 | 1.000 | 0.010 | -0.0000 (v-med 0.0244) | supports stability |
| dh0.5_mu10.0 | 339/600 | +0.2 ([-0.3,+0.7]) | 1/2 | 1.000 | 0.008 | -0.0000 (v-med 0.0244) | supports stability |
| dh2.0 | 338/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.0244) | supports stability |
| dh2.0_mu0.1 | 339/600 | +0.2 ([+0.0,+0.5]) | 0/1 | 1.000 | 0.005 | +0.0000 (v-med 0.0244) | supports stability |
| dh2.0_mu10.0 | 338/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.0244) | supports stability |
| dh4.0 | 338/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.0244) | supports stability |
| mu0.01 | 338/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.0244) | supports stability |
| mu0.1 | 338/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.0244) | supports stability |
| mu10.0 | 338/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | -0.0000 (v-med 0.0244) | supports stability |
| mu100.0 | 338/600 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | -0.0000 (v-med 0.0244) | supports stability |
| r0.5 | 356/600 | +3.0 ([-0.8,+7.7]) | 5/23 | 0.020 | 0.017 | -0.0000 (v-med 0.0243) | supports stability |
| r0.5_th0.5 | 348/600 | +1.7 ([-2.8,+6.8]) | 17/27 | 1.000 | 0.042 | -0.0000 (v-med 0.0242) | supports stability |
| r0.5_th2.0 | 363/600 | +4.2 ([+0.0,+9.2]) | 8/33 | 0.003 | 0.024 | -0.0000 (v-med 0.0243) | supports stability |
| r0.75 | 349/600 | +1.8 ([-0.8,+6.0]) | 3/14 | 0.267 | 0.013 | +0.0000 (v-med 0.0244) | supports stability |
| r1.5 | 340/600 | +0.3 ([+0.0,+0.8]) | 0/2 | 1.000 | 0.005 | +0.0000 (v-med 0.0245) | supports stability |
| r2.0 | 334/600 | -0.7 ([-2.3,+0.8]) | 7/3 | 1.000 | 0.022 | +0.0000 (v-med 0.0247) | supports stability |
| r2.0_th0.5 | 312/600 | -4.3 ([-8.0,-1.2]) | 35/9 | 0.003 | 0.077 | +0.0000 (v-med 0.0256) | compatible, underpowered |
| r2.0_th2.0 | 331/600 | -1.2 ([-5.7,+2.0]) | 16/9 | 1.000 | 0.040 | +0.0000 (v-med 0.0247) | supports stability |
| th0.5 | 327/600 | -1.8 ([-5.0,+0.5]) | 22/11 | 1.000 | 0.052 | +0.0000 (v-med 0.0248) | compatible, underpowered |
| th0.75 | 335/600 | -0.5 ([-2.8,+1.5]) | 14/11 | 1.000 | 0.036 | +0.0000 (v-med 0.0246) | supports stability |
| th1.5 | 348/600 | +1.7 ([-0.7,+4.7]) | 6/16 | 1.000 | 0.020 | +0.0000 (v-med 0.0244) | supports stability |
| th2.0 | 345/600 | +1.2 ([-2.2,+4.7]) | 9/16 | 1.000 | 0.026 | -0.0000 (v-med 0.0246) | supports stability |

### occl30 — 2 input(s) produced NO metric cells (all error/skipped): d16_occl30_t19, d16_occl30_t29

### occl30 / profile `prod_e8` — default: 53/598 valid (Wilson [0.068,0.114]), med 0.1281 mm, default-errors 0, input_errors 0, skipped 2

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 58/598 | +0.8 ([+0.0,+1.8]) | 0/5 | 1.000 | 0.005 | -0.0000 (v-med 0.1200) | supports stability |
| dh0.5 | 55/598 | +0.3 ([+0.0,+1.0]) | 0/2 | 1.000 | 0.005 | -0.0000 (v-med 0.1244) | supports stability |
| dh0.5_mu0.1 | 54/598 | +0.2 ([-0.5,+1.0]) | 1/2 | 1.000 | 0.008 | -0.0000 (v-med 0.1244) | supports stability |
| dh0.5_mu10.0 | 54/598 | +0.2 ([-0.5,+1.0]) | 1/2 | 1.000 | 0.008 | -0.0000 (v-med 0.1244) | supports stability |
| dh2.0 | 53/598 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1275) | supports stability |
| dh2.0_mu0.1 | 53/598 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1275) | supports stability |
| dh2.0_mu10.0 | 52/598 | -0.2 ([-0.5,+0.0]) | 1/0 | 1.000 | 0.008 | -0.0000 (v-med 0.1275) | supports stability |
| dh4.0 | 53/598 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1275) | supports stability |
| mu0.01 | 53/598 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1281) | supports stability |
| mu0.1 | 53/598 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.005 | +0.0000 (v-med 0.1281) | supports stability |
| mu10.0 | 52/598 | -0.2 ([-0.5,+0.0]) | 1/0 | 1.000 | 0.008 | -0.0000 (v-med 0.1275) | supports stability |
| mu100.0 | 52/598 | -0.2 ([-0.5,+0.0]) | 1/0 | 1.000 | 0.008 | -0.0000 (v-med 0.1275) | supports stability |
| r0.5 | 62/598 | +1.5 ([+0.3,+2.8]) | 1/10 | 0.246 | 0.008 | -0.0001 (v-med 0.1133) | supports stability |
| r0.5_th0.5 | 58/598 | +0.8 ([-0.5,+2.3]) | 3/8 | 1.000 | 0.013 | -0.0002 (v-med 0.1136) | supports stability |
| r0.5_th2.0 | 67/598 | +2.3 ([+0.3,+4.3]) | 2/16 | 0.029 | 0.010 | -0.0004 (v-med 0.1130) | supports stability |
| r0.75 | 53/598 | +0.0 ([-0.5,+0.5]) | 1/1 | 1.000 | 0.008 | +0.0000 (v-med 0.1192) | supports stability |
| r1.5 | 49/598 | -0.7 ([-1.5,+0.2]) | 5/1 | 1.000 | 0.017 | +0.0000 (v-med 0.1358) | supports stability |
| r2.0 | 42/598 | -1.8 ([-3.7,-0.3]) | 11/0 | 0.022 | 0.030 | +0.0000 (v-med 0.1408) | supports stability |
| r2.0_th0.5 | 36/598 | -2.8 ([-5.4,-0.7]) | 18/1 | 0.002 | 0.044 | +0.0006 (v-med 0.1415) | supports stability |
| r2.0_th2.0 | 42/598 | -1.8 ([-3.9,+0.0]) | 14/3 | 0.255 | 0.036 | +0.0001 (v-med 0.1406) | supports stability |
| th0.5 | 47/598 | -1.0 ([-2.0,-0.2]) | 7/1 | 1.000 | 0.022 | +0.0000 (v-med 0.1290) | supports stability |
| th0.75 | 51/598 | -0.3 ([-1.0,+0.3]) | 4/2 | 1.000 | 0.015 | +0.0000 (v-med 0.1264) | supports stability |
| th1.5 | 52/598 | -0.2 ([-1.2,+0.8]) | 4/3 | 1.000 | 0.015 | -0.0000 (v-med 0.1258) | supports stability |
| th2.0 | 56/598 | +0.5 ([-0.5,+1.7]) | 2/5 | 1.000 | 0.010 | -0.0000 (v-med 0.1247) | supports stability |

cohort provenance: {"physical": {"n_inputs": 372, "n_shards": 5, "run_id": 17934685894002798}, "synthetic": {"n_inputs": 1800, "n_shards": 2, "run_id": 17934685894002798}}
