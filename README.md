# What can a field-modulated diffraction peak tell us?

A peak can move through a fixed angular window as an electric field cycles. How much of the apparent intensity modulation survives a correction for that motion? For 100 published powder scans of a layered ferroelectric, I fitted the shared background, peak scale and angular shift outside six reflection windows, then measured the modulation inside them again.

![Measured angle profile, repeatable cycle modulation, and sensitivity of six windows to shared profile corrections](docs/diffraction.png)

The window around the nominal **(524)** angle showed a repeatable modulation. Its harmonic amplitude was **0.875%** of mean window intensity before correction and **0.049%** after fitting shared profile changes outside the windows. The corresponding cross-cycle residuals were about **0.084%** and **0.015%**. The size of the inferred modulation depends on the correction. The source of the shared profile changes remains open.

## Reproduce the figures

```sh
python -m pip install -r requirements.txt
python study.py
```

The input is included and the analysis runs offline. It writes a JSON report and a figure to `output/`. To recreate the input from the [Figshare v1 deposit](https://doi.org/10.6084/m9.figshare.13607615.v1), download the original ZIP and run `python prepare_data.py /path/to/data.zip`.

## How the check works

1. Fit sine and cosine terms at the ten-frame field period, along with a constant and a linear drift. Fold odd and even cycles independently to check that the periodic signal repeats.
2. Build smooth background, peak-scale and angular-shift terms from the mean profile. Fit the common response outside the six nominal reflection windows and subtract its prediction inside them. Fit on alternate cycle halves in both directions as a check.
3. Compare the fractional harmonic amplitude before and after the correction. Inspect the angular profile itself before treating an integrated window as one resolved reflection. In this run the (524) window has no resolved local maximum at the nominal position under the stated prominence test.

This analysis covers one deposited run. It evaluates angular-window modulation and the sensitivity to a diagnostic correction. A reflection-specific switching amplitude or a unique domain pathway would require additional independently calibrated measurements. The original paper considers further experimental context.

## Data and credit

The 100 measurements are from Gabriel Clarke, Chris Ablitt, John Daniels, Stefano Checchia and Mark S. Senn, *Journal of Applied Crystallography* **54**, 533–540 (2021). The source deposit is CC BY 4.0. The included input assembles the original angle and intensity columns into a single array. The Fourier analysis, shared-profile comparison and figure are the contributions of this repository. [Paper](https://doi.org/10.1107/S1600576721001096) · [Versioned data](https://doi.org/10.6084/m9.figshare.13607615.v1) · [License](https://creativecommons.org/licenses/by/4.0/)

## Software license

The repository owner's original software and documentation are licensed under the [PolyForm Noncommercial License 1.0.0](LICENSE). Use of that material outside the permitted purposes requires separate permission from the owner.

The diffraction measurements in `data/field-run.npz` retain the source deposit's CC BY 4.0 license.
