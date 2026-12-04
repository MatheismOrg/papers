Robustness of T156 (SA73, 4 December 2026, 12:42 to 12:43 PST). Not in the paper. PROTOCOL_T158.txt (SHA-256
e0adbf0cb1727fad..., before any number). robust158.py -> res158.json.
No second fixed-aperture gas sample with independent lensing is in hand (Mulroy 2019 and Smith 2016 give none).
CLASH calibration, 11 clusters (offset 1.606 dex):
  leave one out: XXL mean +0.066 to +0.130, rms 0.241 to 0.266
  bootstrap (4000): XXL mean -0.029 / +0.093 / +0.194 (2.5, 50, 97.5 percent); rms 0.232 / 0.250 / 0.303;
  T156's marks (1) and (2) both met in 50 percent of resamples.
Against the HSC lensing masses themselves (34 clusters): Spearman +0.166 (STASH -0.159, T96); median log(predicted /
lensing) -0.18 for the 9 with S/N at least 2 and -0.24 for the 5 with S/N at least 3 (bright detections are biased high).
Reading: T156's pass was narrow; with 11 calibrators the level is uncertain by about 0.06 dex. What holds robustly is the
ranking: gas inside 500 kpc orders clusters by mass (0.57 with the temperature masses, +0.17 with lensing), while
STASH's starlight route does not (0.29 and -0.16). The scatter about the median is similar (0.234 against 0.246).
