# Beta event timing and temporal power dynamics

The analysis uses source-reconstructed beta (13–30 Hz) ROI time series and
the event inventory derived from the same valid trials. The swallowing
epoch contains 600 samples at 600 Hz, with the EMG peak at sample 241.

## Timing across frequency bands

`burst_marker_relative_timing.m` uses integer sample offsets relative
to the marker. At the four half-widths, each half consists of exactly
60, 120, 180 or 240 samples, with pre-marker offsets in [-W, 0) and
post-marker offsets in [0, W). The 24-endpoint family comprises 12
within-band effects and 12 direct band contrasts. The participant-level
sign-flip test uses 100,000 draws and seed 20260923. Confidence intervals
use 20,000 participant bootstrap resamples.

```matlab
Results = burst_marker_relative_timing(eventFile, ...
    'variableName','BurstMirrorPadded','outputRoot',outputRoot, ...
    'confirmRun',true);
```

## Beta power and Gaussian reference

```matlab
outputDir = burst_beta_power_timing(betaFiles,eventFile,outputRoot,true);
```

`betaFiles` is a string array of MAT-file paths, one per participant. Each
file contains the regional beta object `ROIPilot` with `subject`,
`bandLabel`, `band`, `conditions`, `roiLabels`, `roiData`, `time`
and `trialInventory`. The two condition arrays have dimensions ROI by
trial by sample, and the trial inventory provides condition and original
trial keys. The conditions are EMG2 (swallowing) and EMG3 (later reference).

`eventFile` contains the mirror-padded event object `BurstMirrorPadded`,
including `CorticalEvents`, `CorticalInventory`, `CorticalNormalization`
and `cfg.mirrorPadSamples`. The function checks the participant, ROI,
condition and trial support against the event inventory before computing
power or onset prevalence.

The 25-ms profiles and 0.3- and 0.4-s half-window summaries average ROI
estimates within participants and then average participants. Power is
relative to the full post-swallow reference epoch of the same participant
and ROI.

For each participant and ROI, the reference model combines centred
analytic beta trial signals using independent standard normal weights
divided by the square root of the number of trials, then restores the
empirical mean. This preserves the empirical temporal mean and
covariance in expectation. Two batches of 1,024 simulations are detected
using the same observed robust normalization and event eligibility rules.
The conditional participant bootstrap uses 20,000 resamples with fixed
model estimates. The random seed is 20261202.

The output contains the observed and model-estimated profiles, window
contrasts and quality-control summaries. The numerical estimates underlying
Figure 3 are equivalent to those in the manuscript Source Data. The
Source Data additionally contain audit columns for the earlier
floating-point window comparisons and cohort-specific reproduction checks.
