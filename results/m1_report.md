# M1 sensitivity readout (pre-frozen criterion)
cohort: arm physical: run_id=17934685894002798 shards=2 inputs=180 | arm synthetic: run_id=17934667033975007 shards=1 inputs=6

- paired endpoints on the SAME eligible intersection; McNemar Holm-adjusted within block; cluster bootstrap CI (part/design clusters); CP95 upper bound on loss (verdict gate, not a Wilson-overlap heuristic)
- verdict: supports stability requires delta >= -5pp AND paired median p50 within tolerance AND CP95 loss upper <= 5pp


## arm = physical — single-acquisition development profiles (physical scans)


### crop30 / profile `calib` — default: 26/60 valid (Wilson [0.316,0.559]), med 0.4343 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.3044) | supports stability |
| dh0.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4218) | supports stability |
| dh0.5_mu0.1 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4341) | supports stability |
| dh0.5_mu10.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.4342) | supports stability |
| dh2.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4341) | supports stability |
| dh2.0_mu0.1 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4341) | supports stability |
| dh2.0_mu10.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4341) | supports stability |
| dh4.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4341) | supports stability |
| mu0.01 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.4343) | supports stability |
| mu0.1 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.4343) | supports stability |
| mu10.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.4343) | supports stability |
| mu100.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4342) | supports stability |
| r0.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4340) | supports stability |
| r0.5_th0.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0018 (v-med 0.4375) | supports stability |
| r0.5_th2.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.1149 (v-med 0.3128) | supports stability |
| r0.75 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4340) | supports stability |
| r1.5 | 24/60 | -3.3 ([-6.7,+0.0]) | 2/0 | 1.000 | 0.101 | +0.0000 (v-med 0.4375) | compatible, underpowered |
| r2.0 | 3/60 | -38.3 ([-76.7,+0.0]) | 23/0 | 0.000 | 0.498 | +0.9826 (v-med 3.0728) | sensitive |
| r2.0_th0.5 | 3/60 | -38.3 ([-76.7,+0.0]) | 23/0 | 0.000 | 0.498 | +1.0259 (v-med 3.0672) | sensitive |
| r2.0_th2.0 | 5/60 | -35.0 ([-70.0,+0.0]) | 21/0 | 0.000 | 0.464 | +0.1554 (v-med 3.0471) | sensitive |
| th0.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0033 (v-med 0.4485) | supports stability |
| th0.75 | 27/60 | +1.7 ([+0.0,+3.3]) | 0/1 | 1.000 | 0.049 | +0.0011 (v-med 0.4375) | supports stability |
| th1.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0038 (v-med 0.3310) | supports stability |
| th2.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.1069 (v-med 0.3134) | supports stability |

### crop30 / profile `common_all` — default: 26/60 valid (Wilson [0.316,0.559]), med 0.4451 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.3150) | supports stability |
| dh0.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4431) | supports stability |
| dh0.5_mu0.1 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.4432) | supports stability |
| dh0.5_mu10.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4430) | supports stability |
| dh2.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4444) | supports stability |
| dh2.0_mu0.1 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4444) | supports stability |
| dh2.0_mu10.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4444) | supports stability |
| dh4.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4444) | supports stability |
| mu0.01 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.4451) | supports stability |
| mu0.1 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4451) | supports stability |
| mu10.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.4451) | supports stability |
| mu100.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4451) | supports stability |
| r0.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.4447) | supports stability |
| r0.5_th0.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0033 (v-med 0.4415) | supports stability |
| r0.5_th2.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0301 (v-med 0.3128) | supports stability |
| r0.75 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.4447) | supports stability |
| r1.5 | 24/60 | -3.3 ([-6.7,+0.0]) | 2/0 | 1.000 | 0.101 | +0.0000 (v-med 0.8748) | compatible, underpowered |
| r2.0 | 3/60 | -38.3 ([-76.7,+0.0]) | 23/0 | 0.000 | 0.498 | +0.3069 (v-med 3.0582) | sensitive |
| r2.0_th0.5 | 3/60 | -38.3 ([-76.7,+0.0]) | 23/0 | 0.000 | 0.498 | +1.2833 (v-med 3.0961) | sensitive |
| r2.0_th2.0 | 5/60 | -35.0 ([-70.0,+0.0]) | 21/0 | 0.000 | 0.464 | +0.2067 (v-med 3.0294) | sensitive |
| th0.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0043 (v-med 0.4465) | supports stability |
| th0.75 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0011 (v-med 0.4462) | supports stability |
| th1.5 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0057 (v-med 0.3310) | supports stability |
| th2.0 | 26/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0177 (v-med 0.3135) | supports stability |

### crop50 / profile `calib` — default: 57/60 valid (Wilson [0.863,0.983]), med 0.2345 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.1751) | supports stability |
| dh0.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2204) | supports stability |
| dh0.5_mu0.1 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2204) | supports stability |
| dh0.5_mu10.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2204) | supports stability |
| dh2.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2345) | supports stability |
| dh2.0_mu0.1 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2345) | supports stability |
| dh2.0_mu10.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2345) | supports stability |
| dh4.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2345) | supports stability |
| mu0.01 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2345) | supports stability |
| mu0.1 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2345) | supports stability |
| mu10.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2345) | supports stability |
| mu100.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2281) | supports stability |
| r0.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2175) | supports stability |
| r0.5_th0.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0001 (v-med 0.2223) | supports stability |
| r0.5_th2.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.1751) | supports stability |
| r0.75 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2646) | supports stability |
| r1.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2646) | supports stability |
| r2.0 | 36/60 | -35.0 ([-70.0,+0.0]) | 21/0 | 0.000 | 0.464 | +0.0024 (v-med 0.2668) | sensitive |
| r2.0_th0.5 | 33/60 | -40.0 ([-80.0,+0.0]) | 24/0 | 0.000 | 0.514 | +0.0029 (v-med 0.3428) | sensitive |
| r2.0_th2.0 | 37/60 | -33.3 ([-66.7,+0.0]) | 20/0 | 0.000 | 0.446 | +0.0000 (v-med 0.2124) | sensitive |
| th0.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2801) | supports stability |
| th0.75 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2781) | supports stability |
| th1.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.1790) | supports stability |
| th2.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.1751) | supports stability |

### crop50 / profile `common_all` — default: 57/60 valid (Wilson [0.863,0.983]), med 0.2337 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.1743) | supports stability |
| dh0.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2210) | supports stability |
| dh0.5_mu0.1 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2210) | supports stability |
| dh0.5_mu10.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2210) | supports stability |
| dh2.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2337) | supports stability |
| dh2.0_mu0.1 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2337) | supports stability |
| dh2.0_mu10.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2337) | supports stability |
| dh4.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2337) | supports stability |
| mu0.01 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2337) | supports stability |
| mu0.1 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2337) | supports stability |
| mu10.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2337) | supports stability |
| mu100.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2337) | supports stability |
| r0.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2175) | supports stability |
| r0.5_th0.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0001 (v-med 0.2230) | supports stability |
| r0.5_th2.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0002 (v-med 0.1743) | supports stability |
| r0.75 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2575) | supports stability |
| r1.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2575) | supports stability |
| r2.0 | 36/60 | -35.0 ([-70.0,+0.0]) | 21/0 | 0.000 | 0.464 | +0.0000 (v-med 0.2575) | sensitive |
| r2.0_th0.5 | 33/60 | -40.0 ([-80.0,+0.0]) | 24/0 | 0.000 | 0.514 | +0.0041 (v-med 0.3432) | sensitive |
| r2.0_th2.0 | 37/60 | -33.3 ([-66.7,+0.0]) | 20/0 | 0.000 | 0.446 | +0.0000 (v-med 0.2125) | sensitive |
| th0.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2751) | supports stability |
| th0.75 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2731) | supports stability |
| th1.5 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.1789) | supports stability |
| th2.0 | 57/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0002 (v-med 0.1743) | supports stability |

### intact / profile `calib` — default: 60/60 valid (Wilson [0.940,1.000]), med 0.2479 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.1861) | supports stability |
| dh0.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2479) | supports stability |
| dh0.5_mu0.1 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2479) | supports stability |
| dh0.5_mu10.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2479) | supports stability |
| dh2.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2479) | supports stability |
| dh2.0_mu0.1 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2479) | supports stability |
| dh2.0_mu10.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2479) | supports stability |
| dh4.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2479) | supports stability |
| mu0.01 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2479) | supports stability |
| mu0.1 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2479) | supports stability |
| mu10.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2479) | supports stability |
| mu100.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2479) | supports stability |
| r0.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2479) | supports stability |
| r0.5_th0.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.2477) | supports stability |
| r0.5_th2.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.1862) | supports stability |
| r0.75 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2479) | supports stability |
| r1.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2479) | supports stability |
| r2.0 | 32/60 | -46.7 ([-93.3,+0.0]) | 28/0 | 0.000 | 0.580 | -0.0001 (v-med 0.2478) | sensitive |
| r2.0_th0.5 | 30/60 | -50.0 ([-100.0,+0.0]) | 30/0 | 0.000 | 0.613 | +0.6002 (v-med 0.9113) | sensitive |
| r2.0_th2.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.1861) | supports stability |
| th0.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0003 (v-med 0.2759) | supports stability |
| th0.75 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.2737) | supports stability |
| th1.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2479) | supports stability |
| th2.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.1861) | supports stability |

### intact / profile `common_all` — default: 60/60 valid (Wilson [0.940,1.000]), med 0.2478 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| dh0.25 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.1861) | supports stability |
| dh0.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| dh0.5_mu0.1 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| dh0.5_mu10.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| dh2.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| dh2.0_mu0.1 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| dh2.0_mu10.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| dh4.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| mu0.01 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2478) | supports stability |
| mu0.1 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| mu10.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0000 (v-med 0.2478) | supports stability |
| mu100.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| r0.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| r0.5_th0.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| r0.5_th2.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0002 (v-med 0.1861) | supports stability |
| r0.75 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| r1.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2478) | supports stability |
| r2.0 | 32/60 | -46.7 ([-93.3,+0.0]) | 28/0 | 0.000 | 0.580 | +0.0000 (v-med 0.3110) | sensitive |
| r2.0_th0.5 | 30/60 | -50.0 ([-100.0,+0.0]) | 30/0 | 0.000 | 0.613 | +0.5494 (v-med 0.8601) | sensitive |
| r2.0_th2.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0002 (v-med 0.1861) | supports stability |
| th0.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2760) | supports stability |
| th0.75 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | +0.0000 (v-med 0.2737) | supports stability |
| th1.5 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0001 (v-med 0.2477) | supports stability |
| th2.0 | 60/60 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.049 | -0.0002 (v-med 0.1860) | supports stability |

## arm = synthetic — Fusion360 synthetic gallery


### crop50_noise / profile `prod_e8` — default: 1/2 valid (Wilson [0.095,0.905]), med 0.0591 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| r2.0 | 1/2 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.776 | -0.0001 (v-med 0.0591) | compatible, underpowered |

### full / profile `prod_e8` — default: 2/2 valid (Wilson [0.342,1.000]), med 0.0158 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| r2.0 | 2/2 | +0.0 ([+0.0,+0.0]) | 0/0 | 1.000 | 0.776 | -0.0000 (v-med 0.0158) | compatible, underpowered |

### occl30 / profile `prod_e8` — default: 1/2 valid (Wilson [0.095,0.905]), med 0.0284 mm, default-errors 0, input_errors 0, skipped 0

| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |
|---|---|---|---|---|---|---|---|
| r2.0 | 2/2 | +50.0 ([+50.0,+50.0]) | 0/1 | 1.000 | 0.776 | -0.0120 (v-med 0.0165) | compatible, underpowered |

cohort provenance: {"physical": {"n_inputs": 180, "n_shards": 2, "run_id": 17934685894002798}, "synthetic": {"n_inputs": 6, "n_shards": 1, "run_id": 17934667033975007}}
