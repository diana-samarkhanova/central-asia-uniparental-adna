#!/usr/bin/env python3
"""Lightweight independent integrity checks for released review-revision results.

Checks source/input/output hashes and re-derives summaries from all 16,000
saved calibration datasets. This is not a new execution of those simulations.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from source_provenance import original_manifest, source_hash
from reproduce import compare_csv
REVIEW = ROOT / "analysis_extensions/review_revision_v4_3"
EXTENSION = ROOT / "analysis_extensions/statistical_extensions_v4/results"
PUBLIC_INPUT = ROOT / "data/derived/central_asia_analysis_input_v1.csv"
SCENARIOS = {"hc2_rademacher", "hc2_gaussian", "multinomial", "dirichlet_multinomial"}
FROZEN_INPUT_HASH = "692a69cf38cc736f96ea5aa6b3b15024a9a49d50c03ae3e1470a8dc475504cc3"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def declared_path(value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else ROOT / path


def require_close(actual, expected, *, label: str, atol: float = 1e-12) -> None:
    if not np.allclose(actual, expected, rtol=1e-10, atol=atol, equal_nan=True):
        raise AssertionError(f"{label}: numerical mismatch")


def check_output_hashes(directory: Path, hashes: dict, required: set[str]) -> None:
    assert required.issubset(hashes), "required outputs missing from manifest"
    for name, expected in hashes.items():
        path = directory / name
        assert path.resolve().is_relative_to(directory.resolve()), "output escapes directory"
        assert path.is_file(), f"missing declared output: {name}"
        assert sha256(path) == expected, f"output checksum mismatch: {name}"


def check_marker_families(frame: pd.DataFrame, groups: list[str]) -> None:
    """Independent two-hypothesis Holm reference; NaNs retain their family slot."""
    for _, family in frame.groupby(groups, dropna=False):
        assert len(family) == 2 and set(family.marker) == {"mtDNA", "Y"}
        assert family.holm_family_size.eq(2).all()
        raw = family.raw_cluster_wild_p.to_numpy(float)
        positions = np.flatnonzero(np.isfinite(raw))
        order = positions[np.argsort(raw[positions])]
        expected = np.full(2, np.nan)
        if len(order):
            expected[order[0]] = min(1.0, 2 * raw[order[0]])
        if len(order) == 2:
            expected[order[1]] = max(expected[order[0]], raw[order[1]])
        require_close(family.holm_two_marker_p, expected, label="two-marker Holm")


def check_sensitivity_figure(results: Path, frame: pd.DataFrame) -> None:
    manifest = json.loads((results / "sensitivities_figure_S3_manifest.json").read_text())
    assert manifest["figure"] == "S3" and manifest["statistical_refitting"] is False
    assert manifest["minimum_calls"] == 2 and manifest["n_plotted_rows"] == 34
    assert manifest["input_sha256"] == sha256(results / "sensitivities_cluster_tests.csv")
    assert sha256(declared_path(manifest["input"])) == manifest["input_sha256"]
    assert manifest["script_sha256"] == sha256(REVIEW / "plot_primary_sensitivities.py")
    assert sha256(declared_path(manifest["script"])) == manifest["script_sha256"]
    check_output_hashes(results, manifest["output_sha256"], {
        "supplementary_figure_S3_primary_sensitivities.png",
        "supplementary_figure_S3_primary_sensitivities.pdf",
    })
    primary = frame[frame.minimum_calls.eq(2)].copy()
    primary["plot_scenario"] = np.where(primary.scenario.eq("leave_one_publication_out"),
                                       primary.excluded_publication, primary.scenario)
    indexed = primary.set_index(["marker", "plot_scenario"])
    plotted = pd.DataFrame(manifest["plotted_values"]).set_index(["marker", "scenario"])
    assert len(plotted) == 34 and plotted.index.is_unique
    assert set(plotted.index) == set(indexed.index)
    require_close(plotted.holm_p, indexed.loc[plotted.index, "holm_two_marker_p"], label="S3 plotted P")
    require_close(plotted.n_analyzed_profiles, indexed.loc[plotted.index, "n_analyzed_profiles"], label="S3 plotted profiles")


def check_sensitivities(results: Path, input_path: Path, reference: Path) -> dict:
    manifest = json.loads((results / "sensitivities_manifest.json").read_text())
    assert manifest["input_sha256"] == sha256(input_path) == FROZEN_INPUT_HASH
    assert sha256(declared_path(manifest["input"])) == sha256(input_path)
    assert manifest["seed"] == 20260821 and manifest["wild_resamples"] == 9999
    assert manifest["minimum_calls"] == [2, 3]
    assert manifest["holm_prespecified_marker_family_size"] == 2
    assert manifest["full_input_rows"] == 489 and manifest["full_input_publication_labels"] == 15
    assert manifest["scenario_count"] == 17 and manifest["statistical_rows"] == 68
    assert manifest["publication_audit_rows"] == 16 and manifest["baseline_verification_passed"] is True
    required_sources = {
        "analysis_extensions/review_revision_v4_3/run_revised_sensitivities.py",
        "analysis_extensions/statistical_extensions_v4/run_stat_extensions.py",
        "analysis/statistical_utils.py",
    }
    assert required_sources.issubset(manifest["code_sha256"])
    for name, digest in manifest["code_sha256"].items():
        assert source_hash(declared_path(name), results / "sensitivities_manifest.json") == digest, f"sensitivity source mismatch: {name}"
    check_output_hashes(results, manifest["output_sha256"], {
        "sensitivities_cluster_tests.csv", "sensitivities_publication_identifiability.csv",
        "sensitivities_baseline_verification.json", "SENSITIVITIES_METHODS.md",
    })
    frame = pd.read_csv(results / "sensitivities_cluster_tests.csv", keep_default_na=True)
    audit = pd.read_csv(results / "sensitivities_publication_identifiability.csv")
    assert len(frame) == 68 and len(audit) == 16
    assert set(frame.minimum_calls) == {2, 3} and set(frame.marker) == {"mtDNA", "Y"}
    assert not frame.duplicated(["scenario", "excluded_publication", "minimum_calls", "marker"]).any()
    assert set(frame.scenario) == {"baseline", "direct_dates_only", "leave_one_publication_out"}
    source = pd.read_csv(input_path)
    lopo = frame[frame.scenario.eq("leave_one_publication_out")]
    assert set(lopo.excluded_publication) == set(source.study_key)
    assert lopo.groupby("excluded_publication").size().eq(4).all()
    for row in frame.itertuples(index=False):
        subset = source
        if row.scenario == "direct_dates_only":
            subset = source[source.direct_date.astype(str).str.lower().eq("true")]
        elif row.scenario == "leave_one_publication_out":
            subset = source[source.study_key.ne(row.excluded_publication)]
        assert row.n_subjects_in_subset == len(subset)
        assert row.n_calls_in_input_profiles <= row.n_marker_calls_in_subset
        assert row.n_calls_in_analyzed_profiles + row.n_calls_in_dropped_profiles == row.n_calls_in_input_profiles
        assert row.n_input_profiles == row.n_analyzed_profiles + row.n_dropped_singleton_country_profiles
        assert row.n_calls_in_input_profiles >= row.minimum_calls * row.n_input_profiles
        if row.valid:
            assert row.wild_resamples_completed == row.wild_resamples_requested == 9999
            assert 0.0001 <= row.raw_cluster_wild_p <= 1
            assert row.df_effect > 0 and row.df_resid >= 5
            assert row.df_resid == row.n_analyzed_profiles - row.rank_full
            assert row.df_effect == row.rank_full - row.rank_reduced
            assert row.max_reduced_leverage < 1 - 1e-8
        else:
            assert row.wild_resamples_completed == 0 and pd.isna(row.raw_cluster_wild_p)
    baseline = frame[frame.scenario.eq("baseline")].set_index(["marker", "minimum_calls"])
    frozen = pd.read_csv(reference).query("minimum_calls >= 2").set_index(["marker", "minimum_calls"])
    baseline = baseline.loc[frozen.index]
    for column in ["n_input_profiles", "n_analyzed_profiles", "n_calls_in_analyzed_profiles", "n_sites",
                   "df_effect", "df_resid", "pseudo_f", "partial_r2", "raw_cluster_wild_p"]:
        require_close(baseline[column], frozen[column], label=f"baseline {column}")
    identical_fits = frame[frame.same_fitted_profiles_as_baseline]
    assert len(identical_fits) >= 4
    for row in identical_fits.itertuples(index=False):
        original = baseline.loc[(row.marker, row.minimum_calls)]
        assert row.fitted_profiles_sha256 == original.fitted_profiles_sha256
        assert row.rng_label == original.rng_label
        for column in ["partial_r2", "pseudo_f", "raw_cluster_wild_p", "rank_reduced", "rank_full"]:
            require_close(getattr(row, column), original[column], label=f"identical fitted profiles {column}")
    assert audit.profiles_dropped_for_leverage.eq(0).all()
    assert audit.n_input_profiles.eq(audit.n_analyzed_profiles).all()
    assert (audit.df_effect <= audit.nominal_period_df).all()
    invalid = ~audit.valid | ~audit.inference_requested
    assert audit.loc[invalid, "raw_cluster_wild_p"].isna().all()
    assert audit.loc[invalid, "wild_resamples_completed"].eq(0).all()
    check_marker_families(frame, ["scenario", "excluded_publication", "minimum_calls"])
    check_marker_families(audit, ["scenario", "model", "minimum_calls"])
    check_sensitivity_figure(results, frame)
    return {"sensitivities": len(frame), "publication_audits": len(audit)}


def check_calibration(results: Path, profiles: Path, reference: Path) -> dict:
    metadata = json.loads((results / "calibration_run_metadata.json").read_text())
    assert metadata["seed"] == 20260914
    assert metadata["outer_replicates_per_design_scenario"] == 1000
    assert metadata["inner_resamples"] == 999 and metadata["total_outer_replicates"] == 16000
    assert metadata["prespecified_settings_used"] is True
    assert metadata["p_value_resolution"] == 0.001
    manifest_path = results / "calibration_run_metadata.json"
    assert metadata["code_sha256"] == source_hash(REVIEW / "calibrate_revised_models.py", manifest_path)
    historical = original_manifest(manifest_path)
    if not historical:
        assert metadata["statistical_utils_sha256"] == source_hash(ROOT / "analysis/statistical_utils.py", manifest_path)
    assert metadata["plan_sha256"] == sha256(REVIEW / "calibration_plan.json")
    recorded_inputs = metadata["input_sha256"]
    assert len(recorded_inputs) == 2
    if not historical:
        assert metadata["requested_input_sha256"] == {"profiles": sha256(profiles), "reference": sha256(reference)}
        roles = metadata["input_roles"]
        assert set(roles) == {"profiles", "reference"} and set(roles.values()) == set(recorded_inputs)
        for role, candidate in (("profiles", profiles), ("reference", reference)):
            assert compare_csv(declared_path(roles[role]), candidate, rtol=1e-13, atol=1e-14)["status"] == "match"
    else:
        assert set(recorded_inputs.values()) == {sha256(profiles), sha256(reference)}
    for name, digest in recorded_inputs.items():
        assert sha256(declared_path(name)) == digest
    plan = json.loads((REVIEW / "calibration_plan.json").read_text())
    assert set(recorded_inputs.values()) == set(plan["inputs"].values())
    assert plan["seed"] == metadata["seed"] and plan["minimum_calls"] == [2, 3]
    assert set(plan["scenarios"]) == SCENARIOS
    assert plan["outer_replicates_per_design_scenario"] == 1000 and plan["inner_resamples"] == 999
    check_output_hashes(results, metadata["outputs_sha256"], {
        "calibration_fixed_design_summary.csv", "calibration_replicates.csv",
        "calibration_type1_error_summary.csv", "calibration_null_effect_summary.csv",
        "supplementary_figure_S2_revised_calibration.png", "supplementary_figure_S2_revised_calibration.pdf",
    })
    designs = pd.read_csv(results / "calibration_fixed_design_summary.csv")
    draws = pd.read_csv(results / "calibration_replicates.csv", dtype={"inner_seed": "uint64"})
    rates = pd.read_csv(results / "calibration_type1_error_summary.csv")
    effects = pd.read_csv(results / "calibration_null_effect_summary.csv")
    assert (len(designs), len(draws), len(rates), len(effects)) == (4, 16000, 32, 16)
    assert set(draws.scenario) == SCENARIOS and set(draws.minimum_calls) == {2, 3}
    assert set(draws.marker) == {"mtDNA", "Y"}
    assert np.isfinite(draws[["pseudo_f", "partial_r2", "p_value"]]).all().all()
    assert draws.p_value.between(.001, 1).all() and draws.partial_r2.between(0, 1).all()
    require_close(draws.p_value * 1000, np.rint(draws.p_value * 1000), label="plus-one P resolution")
    keys = ["marker", "minimum_calls", "scenario"]
    assert not draws.duplicated(keys + ["replicate"]).any()
    assert not rates.duplicated(keys + ["alpha"]).any() and not effects.duplicated(keys).any()
    frozen = pd.read_csv(reference).query("minimum_calls >= 2").set_index(["marker", "minimum_calls"])
    indexed_designs = designs.set_index(["marker", "minimum_calls"]).loc[frozen.index]
    assert designs.parity_passed.all()
    for column in ["n_input_profiles", "n_analyzed_profiles", "n_calls_in_analyzed_profiles", "n_sites",
                   "df_effect", "df_resid", "pseudo_f", "partial_r2", "raw_cluster_wild_p"]:
        require_close(indexed_designs[column], frozen[column], label=f"calibration parity {column}")
    require_close(designs.df_effect, designs.rank_full - designs.rank_reduced, label="effect rank")
    require_close(designs.df_resid, designs.n_analyzed_profiles - designs.rank_full, label="residual rank")
    require_close(designs.isotropic_df_ratio_reference,
                  designs.df_effect / (designs.n_analyzed_profiles - designs.rank_reduced), label="iid R2 reference")
    z = 1.959963984540054
    for (marker, minimum, scenario), group in draws.groupby(keys):
        assert len(group) == 1000 and set(group.replicate) == set(range(1, 1001))
        assert group.inner_seed.is_unique
        selected = rates[(rates.marker == marker) & (rates.minimum_calls == minimum) & (rates.scenario == scenario)]
        assert len(selected) == 2 and set(selected.alpha) == {.05, .025}
        for row in selected.itertuples(index=False):
            count = int(group.p_value.le(row.alpha).sum())
            rate = count / 1000
            denom = 1 + z*z/1000
            center = (rate + z*z/2000) / denom
            half = z * math.sqrt(rate*(1-rate)/1000 + z*z/(4*1000**2)) / denom
            expected_low, expected_high = max(0, center-half), min(1, center+half)
            assert row.rejections == count and row.outer_replicates == 1000 and row.inner_resamples == 999
            require_close([row.rejection_rate, row.mcse, row.wilson_95_low, row.wilson_95_high],
                          [rate, math.sqrt(rate*(1-rate)/1000), expected_low, expected_high], label="rejection summary")
            assert row.nominal_rate_in_wilson_95 == (expected_low <= row.alpha <= expected_high)
        effect = effects[(effects.marker == marker) & (effects.minimum_calls == minimum) & (effects.scenario == scenario)].iloc[0]
        observed = indexed_designs.loc[(marker, minimum)]
        expected = [observed.partial_r2, observed.pseudo_f, group.partial_r2.mean(),
                    group.partial_r2.std(ddof=1)/math.sqrt(1000), observed.partial_r2-group.partial_r2.mean(),
                    group.partial_r2.quantile(.025), group.partial_r2.quantile(.975), group.p_value.mean()]
        actual = [effect.observed_partial_r2, effect.observed_pseudo_f, effect.null_mean_partial_r2,
                  effect.null_mean_partial_r2_mcse, effect.observed_minus_null_mean_partial_r2,
                  effect.null_partial_r2_q025, effect.null_partial_r2_q975, effect.mean_inner_p_value]
        require_close(actual, expected, label="null effect summary")
    return {"calibration_designs": len(designs), "calibration_outer_datasets": len(draws),
            "calibration_rate_rows": len(rates), "calibration_null_effect_rows": len(effects)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=REVIEW / "results")
    parser.add_argument("--calibration-results", type=Path, default=REVIEW / "calibration_results")
    parser.add_argument("--input", type=Path, default=PUBLIC_INPUT)
    parser.add_argument("--profiles", type=Path, default=EXTENSION / "stable_profile_vectors.csv")
    parser.add_argument("--reference", type=Path, default=EXTENSION / "stable_profile_cluster_tests.csv")
    args = parser.parse_args()
    checked = {**check_sensitivities(args.results, args.input, args.reference),
               **check_calibration(args.calibration_results, args.profiles, args.reference)}
    print("PASS: review-revision source/input/output hashes and independently recomputed summaries")
    print(json.dumps(checked, sort_keys=True))


if __name__ == "__main__":
    main()
