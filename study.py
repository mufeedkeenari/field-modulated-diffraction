"""Compare periodic angular-window modulation before and after profile correction."""

import argparse
import json
from pathlib import Path

import numpy as np

from prepare_data import DATA
from profiles import measured_profile_probe


def magnitude(pair):
    return float(np.linalg.norm(pair))


def plot(path, angle, scans, record):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), gridspec_kw={"width_ratios": [1.05, 1, 1.12]})
    near = (angle >= 9.9) & (angle <= 10.15)
    window = abs(angle - 10.02) <= .0375
    profile = axes[0]
    profile.plot(angle[near], scans.mean(axis=0)[near], color="#00777d", lw=1.8)
    profile.axvspan(10.02-.0375, 10.02+.0375, color="#d7e5e5")
    profile.axvline(10.02, color="#64737d", linestyle=":", lw=1.2)
    profile.set(xlabel="Diffraction angle 2θ (degrees)", ylabel="Mean recorded intensity",
                title="Near the nominal (524) angle")
    folded = scans[:, window].sum(axis=1).reshape(10, 10)
    percent = 100 * (folded / folded.mean() - 1)
    for cycle_half, label, color in [(percent[::2], "Odd cycles", "#00777d"),
                                    (percent[1::2], "Even cycles", "#bd5428")]:
        axes[1].plot(np.arange(1, 11), cycle_half.mean(axis=0), color=color, marker="o", label=label)
    axes[1].set(xlabel="Frame within the field cycle", ylabel="Window intensity change (%)",
                title="Repeatable field-period signal", xticks=[1, 3, 5, 7, 9])
    axes[1].legend(frameon=False, fontsize=9)
    rows = record["windows"]
    position = np.arange(len(rows))
    for column, shift, label, color in [
        ("raw_amplitude_percent", -.17, "Raw", "#bd5428"),
        ("corrected_amplitude_percent", .17, "After shared-profile fit", "#00777d"),
    ]:
        axes[2].bar(position + shift, [row[column] for row in rows], width=.3,
                    label=label, color=color)
    axes[2].set(xticks=position, xticklabels=["".join(map(str, r["hkl"])) for r in rows],
                xlabel="Nominal reflection window", ylabel="Harmonic amplitude (%)",
                title="Sensitivity to the correction")
    axes[2].legend(frameon=False, fontsize=8)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("What changes in field-modulated powder diffraction?", weight="bold", fontsize=15)
    fig.tight_layout(rect=(0, 0, 1, .92))
    fig.savefig(path, dpi=165)
    plt.close(fig)


def run(data, out):
    with np.load(data, allow_pickle=False) as arrays:
        angles, scans = arrays["angle_deg"], arrays["intensity"]
    if angles.shape != (2999,) or scans.shape != (100, 2999):
        raise ValueError("Expected the 100-scan field run on its original angular grid.")
    common, lines = measured_profile_probe(angles, scans)
    for line in lines:
        line["raw_amplitude_percent"] = magnitude(line["window_raw_cos_sin_percent"])
        line["corrected_amplitude_percent"] = magnitude(line["window_after_gain_background_shift_percent"])
        line["cross_cycle_residual_percent"] = [
            magnitude(pair) for pair in line["window_heldout_after_gain_background_shift_percent"]
        ]
    result = {"scans": len(scans), "bins_per_scan": len(angles), "frames_per_cycle": 10,
              "shared_profile_models": common, "windows": lines}
    out.mkdir(parents=True, exist_ok=True)
    (out / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot(out / "diffraction.png", angles, scans, result)
    print(json.dumps(lines[-1], indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, default=Path("output"))
    args = parser.parse_args()
    run(args.data, args.output)
