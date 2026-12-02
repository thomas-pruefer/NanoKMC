# Measurement-window comparison across the full composition sweep

All entries use existing saved events. The original 1,024-hop comparison remains the primary result. Uncertainty is the leave-one-realization-out standard error of the pooled factor. See [methods](./METHODS.md).

## Matched published markers

The same 13 compositions per species are compared at every window. For each species, the entries give mean signed residual, mean absolute residual and number of estimates above the source marker. The signed residual is NanoKMC minus published correlation factor.

| Window (hops/vacancy) | A: signed / absolute / above | B: signed / absolute / above | V: signed / absolute / above | Median V SE (all 14 settings) |
|---:|---:|---:|---:|---:|
| 64 | +0.0462 / 0.0462 / 13/13 | +0.0617 / 0.0617 / 13/13 | +0.0116 / 0.0126 / 10/13 | 0.0069 |
| 256 | +0.0382 / 0.0382 / 13/13 | +0.0425 / 0.0425 / 13/13 | +0.0024 / 0.0127 / 7/13 | 0.0117 |
| 1,024 | +0.0303 / 0.0303 / 13/13 | +0.0258 / 0.0258 / 13/13 | -0.0032 / 0.0312 / 6/13 | 0.0307 |
| 4,096 | +0.0201 / 0.0213 / 11/13 | +0.0095 / 0.0102 / 11/13 | -0.0381 / 0.0717 / 4/13 | 0.0431 |
| 16,384 | +0.0139 / 0.0149 / 10/13 | +0.0025 / 0.0046 / 8/13 | -0.0138 / 0.1037 / 5/13 | 0.1084 |
| 32,768 | +0.0148 / 0.0194 / 8/13 | -0.0015 / 0.0052 / 5/13 | -0.0594 / 0.1052 / 7/13 | 0.1351 |

## All sampled mixtures

Each tracer and vacancy entry gives the estimates at 1,024; 16,384; and 32,768 successful hops per vacancy, in that order. Window counts across the six replicas are given in the same order. Only complete windows are used, so increasing the window can also discard a different terminal portion of the trajectory. The full values and standard errors at all six windows are in [factors.csv](./reference/main/factors.csv).

| Rate ratio | B site fraction | A factor | B factor | V factor | Complete windows |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.02 | 0.791 / 0.794 / 0.787 | 0.280 / 0.276 / 0.294 | 0.901 / 1.294 / 1.484 | 380 / 20 / 8 |
| 10 | 0.05 | 0.802 / 0.795 / 0.785 | 0.287 / 0.292 / 0.289 | 0.859 / 0.797 / 0.851 | 380 / 20 / 8 |
| 10 | 0.10 | 0.818 / 0.811 / 0.802 | 0.317 / 0.311 / 0.313 | 0.667 / 0.509 / 0.351 | 381 / 22 / 10 |
| 10 | 0.20 | 0.856 / 0.827 / 0.841 | 0.383 / 0.371 / 0.359 | 0.752 / 0.598 / 0.731 | 378 / 18 / 6 |
| 10 | 0.40 | 0.914 / 0.906 / 0.867 | 0.525 / 0.481 / 0.479 | 0.769 / 0.658 / 0.663 | 381 / 21 / 9 |
| 10 | 0.70 | 0.953 / 0.944 / 0.928 | 0.688 / 0.653 / 0.656 | 0.872 / 0.820 / 0.705 | 380 / 20 / 8 |
| 10 | 0.90 | 0.962 / 0.958 / 0.983 | 0.758 / 0.747 / 0.727 | 0.944 / 0.995 / 1.038 | 380 / 20 / 8 |
| 100 | 0.02 | 0.795 / 0.795 / 0.782 | 0.037 / 0.035 / 0.037 | 0.335 / 0.311 / 0.295 | 382 / 22 / 10 |
| 100 | 0.05 | 0.818 / 0.807 / 0.815 | 0.044 / 0.040 / 0.038 | 0.222 / 0.252 / 0.251 | 380 / 20 / 8 |
| 100 | 0.10 | 0.853 / 0.818 / 0.826 | 0.061 / 0.053 / 0.050 | 0.154 / 0.194 / 0.186 | 379 / 21 / 9 |
| 100 | 0.20 | 0.921 / 0.854 / 0.848 | 0.134 / 0.091 / 0.087 | 0.226 / 0.167 / 0.183 | 371 / 18 / 6 |
| 100 | 0.40 | 0.985 / 0.968 / 0.943 | 0.402 / 0.316 / 0.312 | 0.567 / 0.493 / 0.347 | 378 / 19 / 7 |
| 100 | 0.70 | 0.986 / 0.964 / 1.000 | 0.663 / 0.616 / 0.615 | 0.943 / 1.052 / 0.903 | 379 / 20 / 8 |
| 100 | 0.90 | 1.000 / 1.003 / 1.042 | 0.752 / 0.739 / 0.732 | 0.984 / 1.309 / 1.058 | 380 / 20 / 8 |

## How many jumps does a slow tracer make?

At each setting, divide total A hops by complete windows and the number of A atoms per replica. The last three columns count the fraction of all A identity-realizations that contribute at least 4, 16 or 64 of their own successful jumps anywhere in the retained trajectory. Identities with no eligible window remain in the denominator, even when a fixed-hop output row is absent.

| Rate ratio | B site fraction | Mean A hops/ID in 1,024 window | Mean A hops/ID in longest window | 4 own hops | 16 own hops | 64 own hops |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.02 | 1.739 | 55.490 | 100.0% | 100.0% | 100.0% |
| 10 | 0.05 | 1.414 | 45.212 | 100.0% | 100.0% | 99.4% |
| 10 | 0.10 | 1.078 | 34.437 | 100.0% | 100.0% | 70.5% |
| 10 | 0.20 | 0.730 | 23.336 | 100.0% | 100.0% | 1.8% |
| 10 | 0.40 | 0.447 | 14.300 | 100.0% | 98.9% | 0.0% |
| 10 | 0.70 | 0.283 | 9.086 | 100.0% | 71.6% | 0.0% |
| 10 | 0.90 | 0.223 | 7.120 | 100.0% | 35.0% | 0.0% |
| 100 | 0.02 | 0.683 | 21.796 | 100.0% | 100.0% | 1.2% |
| 100 | 0.05 | 0.341 | 10.850 | 100.0% | 87.8% | 0.0% |
| 100 | 0.10 | 0.188 | 5.984 | 99.3% | 18.3% | 0.0% |
| 100 | 0.20 | 0.101 | 3.253 | 84.4% | 0.1% | 0.0% |
| 100 | 0.40 | 0.052 | 1.632 | 42.0% | 0.0% | 0.0% |
| 100 | 0.70 | 0.030 | 0.944 | 12.5% | 0.0% | 0.0% |
| 100 | 0.90 | 0.024 | 0.732 | 7.1% | 0.0% | 0.0% |

The targeted ratio-100 follow-ups use a longest window of 262,144 global vacancy hops, with four independently seeded trajectories per composition.

| B site fraction | Mean A hops/ID in longest window | Complete windows | 4 own hops | 16 own hops | 64 own hops |
|---:|---:|---:|---:|---:|---:|
| 0.40 | 12.807 | 14 | 100.0% | 100.0% | 6.9% |
| 0.90 | 5.714 | 12 | 100.0% | 95.9% | 0.0% |

The table is regenerated by [window_review.py](./window_review.py) from the shipped main and long-window analysis tables.
