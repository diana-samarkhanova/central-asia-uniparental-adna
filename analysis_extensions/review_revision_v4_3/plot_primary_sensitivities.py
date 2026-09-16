#!/usr/bin/env python3
"""Plot the >=2-call sensitivity results without refitting any statistical model."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DEFAULT_INPUT = HERE / "results/sensitivities_cluster_tests.csv"
DEFAULT_OUT = HERE / "results"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def portable(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return str(path.resolve())


def prepare_plot_data(path: Path) -> tuple[pd.DataFrame, list[str]]:
    data = pd.read_csv(path, keep_default_na=False)
    data = data.loc[data.minimum_calls.eq(2)].copy()
    needed = {"scenario", "excluded_publication", "marker", "holm_two_marker_p",
              "n_analyzed_profiles", "valid", "wild_resamples_completed", "holm_family_size"}
    if not needed.issubset(data.columns):
        raise ValueError("Sensitivity CSV lacks required reporting columns")
    studies = sorted(data.loc[data.scenario.eq("leave_one_publication_out"), "excluded_publication"].unique())
    if len(studies) != 15 or len(data) != 34:
        raise ValueError("S3 expects exactly 15 study exclusions and two additional scenarios for both markers")
    data["plot_key"] = np.where(data.scenario.eq("leave_one_publication_out"), data.excluded_publication, data.scenario)
    keys = ["baseline", "direct_dates_only", *studies]
    if set(data.marker) != {"mtDNA", "Y"}:
        raise ValueError("Both marker panels are required")
    for marker, frame in data.groupby("marker"):
        if len(frame) != 17 or set(frame.plot_key) != set(keys) or frame.plot_key.duplicated().any():
            raise ValueError(f"Missing or duplicated scenario for {marker}")
    if not data.valid.astype(str).str.lower().eq("true").all():
        raise ValueError("Plot requires an explicit display policy for nonestimable results")
    if not data.holm_family_size.eq(2).all() or not data.wild_resamples_completed.eq(9999).all():
        raise ValueError("The intended figure must use the two-marker family and 9,999 resamples")
    p = pd.to_numeric(data.holm_two_marker_p, errors="raise")
    if not np.isfinite(p).all() or not p.between(.004, 1).all():
        raise ValueError("A P value lies outside the declared logarithmic plotting range")
    return data, keys


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--dpi", type=int, default=450)
    args = parser.parse_args(argv)
    if args.dpi < 300:
        parser.error("Publication PNG requires at least 300 dpi")
    args.input, args.outdir = args.input.resolve(), args.outdir.resolve()
    started = time.monotonic()
    data, keys = prepare_plot_data(args.input)
    args.outdir.mkdir(parents=True, exist_ok=True)
    png = args.outdir / "supplementary_figure_S3_primary_sensitivities.png"
    pdf = args.outdir / "supplementary_figure_S3_primary_sensitivities.pdf"
    manifest_path = args.outdir / "sensitivities_figure_S3_manifest.json"
    if args.input in [png, pdf, manifest_path]:
        parser.error("Output would overwrite its statistical source")
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.labelsize": 10.5, "axes.titlesize": 12,
        "xtick.labelsize": 9.5, "ytick.labelsize": 10,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.linewidth": .7, "savefig.facecolor": "white",
    })
    fig = plt.figure(figsize=(10.5, 6.6), facecolor="white")
    fig.text(.015, .976, "Sensitivity of the primary categorical-period analysis", va="top", fontsize=14, weight="bold")
    fig.text(.015, .935, "Rebuilt profiles with ≥2 marker calls; 9,999 country–locality wild resamples", va="top", fontsize=10.5, color="#444444")
    y = np.r_[0, 1, np.arange(3, 18)]
    labels = ["Baseline", "Direct dates only", *keys[2:]]
    positions = {key: int(pos) for key, pos in zip(keys, y)}
    colors = {"mtDNA": "#0072B2", "Y": "#D55E00"}
    plot_rows = []
    for panel, (marker, left) in enumerate([("mtDNA", .205), ("Y", .635)]):
        ax = fig.add_axes([left, .19, .24, .65])
        ax.set_xscale("log")
        ax.set_xlim(.004, 1)
        ax.set_ylim(17.7, -.7)
        ax.set_yticks(y, labels if panel == 0 else [""] * len(y))
        ax.tick_params(axis="y", length=0, pad=8)
        ax.xaxis.set_major_locator(FixedLocator([.01, .05, .1, .5, 1]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, pos: f"{value:g}"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.tick_params(axis="x", length=3.5)
        ax.set_xlabel("Holm-adjusted P (log scale)", labelpad=8)
        ax.grid(axis="x", color="#E3E5E8", linewidth=.6, zorder=0)
        ax.axvline(.05, color="#4D4D4D", linestyle=(0, (4, 3)), linewidth=1.1, zorder=1)
        for level in [0, 1]:
            ax.axhspan(level - .43, level + .43, facecolor="#F0F2F4", edgecolor="none", zorder=0)
        ax.axhline(2.35, color="#CED3D8", linewidth=.8, zorder=1)
        for spine in ["top", "left", "right"]:
            ax.spines[spine].set_visible(False)
        ax.spines["bottom"].set_color("#777777")
        if panel == 0:
            ax.text(-.79, 2.05, "Exclude one publication", transform=ax.get_yaxis_transform(),
                    ha="left", va="center", fontsize=9.4, color="#4C4C4C", style="italic", clip_on=False)
            for label in ax.get_yticklabels()[:2]:
                label.set_fontweight("bold")
        panel_name = "A  mtDNA" if panel == 0 else "B  Y chromosome"
        fig.text(left, .892, panel_name, ha="left", va="top", fontsize=12, weight="bold", color=colors[marker])
        ax.text(1.095, 1.024, "N", transform=ax.transAxes, ha="center", fontsize=9.5, weight="bold")
        ax.text(1.355, 1.024, "P", transform=ax.transAxes, ha="center", fontsize=9.5, weight="bold")
        subset = data.loc[data.marker.eq(marker)].set_index("plot_key")
        for key in keys:
            row = subset.loc[key]
            pvalue, n = float(row.holm_two_marker_p), int(row.n_analyzed_profiles)
            point = "s" if key == "baseline" else "D" if key == "direct_dates_only" else "o"
            size = 44 if key in ["baseline", "direct_dates_only"] else 33
            ax.scatter([pvalue], [positions[key]], s=size, marker=point,
                       color=colors[marker], linewidths=.5, edgecolors="white", zorder=4)
            weight = "bold" if key in ["baseline", "direct_dates_only"] else "normal"
            ax.text(1.095, positions[key], str(n), transform=ax.get_yaxis_transform(),
                    ha="center", va="center", fontsize=9.7, weight=weight, clip_on=False)
            ax.text(1.355, positions[key], f"{pvalue:.4f}", transform=ax.get_yaxis_transform(),
                    ha="center", va="center", fontsize=9.7, weight=weight, clip_on=False)
            plot_rows.append({"marker": marker, "scenario": key, "y_position": positions[key],
                              "holm_p": pvalue, "n_analyzed_profiles": n})
    fig.text(.015, .065, "Dashed line: P = 0.05. Holm adjustment covers two markers within each scenario; comparisons across scenarios are exploratory.",
             ha="left", va="center", fontsize=9.1, color="#444444")
    fig.text(.015, .035, "N = analyzed site–period profiles. Changes in P can reflect sample loss or compositional change and do not identify a causal explanation.",
             ha="left", va="center", fontsize=9.1, color="#444444")
    fig.savefig(png, dpi=args.dpi, metadata={"Software": "Matplotlib; reproduced directly from verified aggregate results"})
    fig.savefig(pdf, metadata={"Title": "Supplementary Figure S3. Primary-threshold sensitivity analyses",
                               "Author": "", "Creator": "Matplotlib", "CreationDate": None, "ModDate": None})
    plt.close(fig)
    caption = (
        "Supplementary Figure S3. Sensitivity analyses at the revised primary threshold of at least two marker calls "
        "per site–period profile. Panels show mtDNA (A) and Y-chromosome (B) categorical-period associations after "
        "country adjustment. Direct-date and individual-publication exclusions act on subject records before profiles "
        "are rebuilt and the eligibility threshold is reapplied. P values derive from 9,999 null-imposed HC2 Rademacher "
        "country–locality wild resamples and Holm adjustment across the two markers within each scenario. The dashed "
        "line marks P = 0.05; N gives analyzed profiles after the explicitly reported singleton-country exclusion. "
        "Multiplicity across scenarios is not controlled. Changes in statistical support can reflect reduced precision, "
        "changes in eligible profiles, or altered composition, and do not by themselves establish publication or dating confounding."
    )
    manifest = {
        "figure": "S3", "statistical_refitting": False, "minimum_calls": 2,
        "input": portable(args.input), "input_sha256": sha256(args.input),
        "script": portable(Path(__file__)), "script_sha256": sha256(Path(__file__)),
        "output_sha256": {path.name: sha256(path) for path in [png, pdf]},
        "python": platform.python_version(),
        "package_versions": {name: importlib.metadata.version(name) for name in ["matplotlib", "numpy", "pandas"]},
        "figure_size_inches": [10.5, 6.6], "png_dpi": args.dpi, "pdf_vector": True,
        "axis_scale": "log10", "p_value_axis_limits": [.004, 1], "reference_p": .05,
        "scenario_order": keys, "n_plotted_rows": len(plot_rows), "plotted_values": plot_rows,
        "caption_en": caption, "elapsed_seconds": time.monotonic() - started,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"png": portable(png), "pdf": portable(pdf), "n_plotted_rows": len(plot_rows),
                      "runtime_seconds": manifest["elapsed_seconds"]}), flush=True)


if __name__ == "__main__":
    main()
