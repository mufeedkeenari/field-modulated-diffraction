"""Estimate field-period harmonics and check their sensitivity to shared profile changes."""

import numpy as np
from scipy.ndimage import grey_opening
from scipy.signal import find_peaks, savgol_filter

# Clarke et al., Table 1. Nominal paper angles, in degrees.
LINES = [((1, 2, 4), 4.53, .44), ((2, 1, 3), 4.34, .86), ((3, 2, 6), 7.22, .80),
         ((3, 4, 0), 9.09, .66), ((4, 1, 5), 7.92, .94), ((5, 2, 4), 10.02, .94)]

def harmonic(scans, indices):
    phase = 2 * np.pi * indices / 10
    design = np.column_stack([np.ones(len(indices)), (indices - 49.5) / 50, np.cos(phase), np.sin(phase)])
    return np.linalg.lstsq(design, scans[indices], rcond=None)[0][2:].T


def fit(predictors, values, weights):
    basis = np.column_stack(predictors)
    coefs = np.linalg.lstsq(basis * weights[:, None], values * weights[:, None], rcond=None)[0]
    return basis @ coefs, coefs


def fractional_pair(pair, normalizer):
    return (100 * np.asarray(pair) / normalizer).tolist()


def measured_profile_probe(x, frames):
    scans = np.arange(len(frames))
    split = (scans // 10) % 2
    mean = frames.mean(axis=0)
    # Opening suppresses narrow diffraction lines. The remaining smooth baseline
    # is a diagnostic, not a diffraction phase or an independently measured flux.
    baseline = savgol_filter(grey_opening(mean, size=25), 31, 2)
    peaks = mean - baseline
    gradient = np.gradient(savgol_filter(mean, 7, 2), x)
    weights = 1 / np.sqrt(np.maximum(mean, 1))
    in_controls = (x > 1.2) & (x < 11.8)
    for _, angle, _ in LINES:
        in_controls &= np.abs(x - angle) > .13
    full = harmonic(frames, scans)
    panels = [harmonic(frames, scans[split == group]) for group in (0, 1)]
    xnorm = (x - x.mean()) / np.ptp(x)
    bases = {
        'gain': [np.ones_like(x), mean],
        'gain_background': [np.ones_like(x), xnorm, baseline, peaks],
        'gain_background_shift': [np.ones_like(x), xnorm, baseline, peaks, gradient, xnorm * gradient],
    }
    common = {}
    prediction = {}
    cross_prediction = {}
    for name, basis in bases.items():
        basis = np.column_stack(basis)
        coefs = np.linalg.lstsq(basis[in_controls] * weights[in_controls, None],
                                full[in_controls] * weights[in_controls, None], rcond=None)[0]
        prediction[name] = basis @ coefs
        error = []
        cross_prediction[name] = []
        for train, test in (panels, panels[::-1]):
            _, estimated = fit(basis[in_controls].T, train[in_controls], weights[in_controls])
            predicted = basis @ estimated
            cross_prediction[name].append(test - predicted)
            error.append(float(np.sqrt(np.mean(((test - predicted)[in_controls]
                                                * weights[in_controls, None]) ** 2))))
        common[name] = {'coefficients': coefs.tolist(), 'heldout_cycle_weighted_rms': error}

    diagnostic = []
    for shell, angle, projection in LINES:
        chosen = np.abs(x - angle) <= .0375
        local = np.abs(x - angle) <= .10
        local_indices = np.flatnonzero(local)
        maxima = local_indices[find_peaks(mean[local], prominence=2.)[0]]
        near = [i for i in maxima if chosen[i]]
        line = {
            'hkl': shell, 'paper_angle_deg': angle, 'projection': projection,
            'mean_profile_maxima_deg': x[maxima].tolist(), 'maxima_within_0p0375_deg': x[near].tolist(),
            'window_raw_cos_sin_percent': fractional_pair(full[chosen].sum(axis=0), mean[chosen].sum()),
            'window_split_cos_sin_percent': [fractional_pair(panel[chosen].sum(axis=0), mean[chosen].sum())
                                             for panel in panels],
        }
        for key, values in prediction.items():
            line[f'window_after_{key}_percent'] = fractional_pair((full - values)[chosen].sum(axis=0),
                                                                  mean[chosen].sum())
            line[f'window_heldout_after_{key}_percent'] = [
                fractional_pair(residual[chosen].sum(axis=0), mean[chosen].sum())
                for residual in cross_prediction[key]
            ]
        # Independent estimator of a periodic angular-window signal. Compare
        # bins around half-cycle against bins around the start of each cycle.
        phase_integrals = frames[:, chosen].sum(axis=1).reshape(-1, 10)
        phase_contrast = (phase_integrals[:, [4, 5, 6]].mean(axis=1) -
                          phase_integrals[:, [0, 1, 9]].mean(axis=1))
        line['cycle_fold_half_cycle_contrast_percent'] = fractional_pair(
            [phase_contrast[::2].mean(), phase_contrast[1::2].mean()], mean[chosen].sum())
        # Only a genuine local peak can have a template amplitude estimated here.
        if len(near) == 1:
            peak = near[0]
            window = np.abs(x - x[peak]) <= .0425
            coordinate = x[window] - x[peak]
            profile = peaks[window]
            derivative = gradient[window]
            window_basis = [np.ones_like(coordinate), coordinate, profile, derivative]
            _, estimates = fit(window_basis, full[window], weights[window])
            _, alternative = fit(window_basis[:-1], full[window], weights[window])
            line['peak_cos_sin_percent_with_shift'] = fractional_pair(estimates[2], 1.)
            line['peak_cos_sin_percent_without_shift'] = fractional_pair(alternative[2], 1.)
            line['peak_split_cos_sin_percent_with_shift'] = [
                fractional_pair(fit(window_basis, panel[window], weights[window])[1][2], 1.)
                for panel in panels
            ]
            line['peak_after_common_percent'] = [
                fractional_pair(fit(window_basis, residual[window], weights[window])[1][2], 1.)
                for residual in cross_prediction['gain_background_shift']
            ]
        diagnostic.append(line)
    return common, diagnostic
