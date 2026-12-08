# PBDee — Experimental Peak-Acceleration Analysis

**A reproducible example of experimental data processing, quality checks, and regression with HC3 robust standard errors.**

PBDee is a patent-pending sporting accessory. This repository documents the sensor-analysis workflow behind a controlled ON/OFF test, using 100 recorded trials in each condition. This public repository contains the analysis code and methods overview. Raw sensor logs and trial-level datasets are not included.

## Research question

How does downstream peak acceleration differ with PBDee ON versus OFF, conditional on the upstream peak?

## Methods

- Parse paired three-axis accelerometer waveforms from raw text logs.
- Subtract the pre-event baseline and compute vector-magnitude peaks over the specified −2.5 to 20 millisecond window.
- Check trial counts, trigger position, fresh-sample counts, and I2C read errors.
- Estimate OLS: `log(lower peak) = intercept + b1 × log(upper peak) + b2 × PBDee_ON + error`.
- Use HC3 heteroskedasticity-robust standard errors and transform the condition coefficient with `100 × (exp(b2) − 1)`.

The reported adjusted reduction is approximately **13.4% under the tested conditions**. The reproduction output reports the estimate, confidence interval, and p-value.

## Reproduce

The analysis requires the original ON/OFF sensor logs, which are not included in this public repository. If you have authorized copies, place `PBDee_DRIBBLE_TRANSMISSION_V2_ON_raw.txt` and `PBDee_DRIBBLE_TRANSMISSION_V2_OFF_raw.txt` in the repository root. Using Python 3.10 or later:

```bash
python -m pip install -r requirements.txt
python pbdee_peak_analysis_reproduce.py
```

With the required inputs present, the script generates `PBDee_peak_trial_metrics_reproduced.csv` and prints the model estimate, confidence interval, and p-value. This code was checked against the original experimental files before publication; the public checkout alone cannot reproduce the estimate without those inputs.

## Scope

This is a test-specific mechanical measurement, not evidence of pain relief or injury prevention. Results depend on the apparatus, conditions, preprocessing, peak window, and model specification. Repeated trials from one setup do not establish generalization to all paddles, players, or sessions.
