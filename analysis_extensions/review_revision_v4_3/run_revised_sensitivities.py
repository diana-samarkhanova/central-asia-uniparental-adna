#!/usr/bin/env python3
"""Rebuild the >=2/3-call profiles after date/publication subset selection.

The previous v4 results remain immutable.  These are exploratory sensitivity
analyses of that same estimand, not a new selection of the primary analysis.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import platform
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "analysis_extensions/statistical_extensions_v4"))
import run_stat_extensions as ext
from statistical_utils import holm_pvalues

INPUT = ROOT / "data/derived/central_asia_analysis_input_v1.csv"
OUT = Path(__file__).resolve().parent / "results"
EXPECTED_COLUMNS = {
    "project_record_id", "country", "site_key", "analysis_bin", "study_key",
    "molecular_sex", "mt_category", "y_category", "y_prefix_category",
    "mt_called", "y_called", "strict_qc", "population_outlier", "direct_date",
    "date_bp", "date_sd_bp", "kin_representative_mt", "kin_representative_y",
    "latitude_0_1deg", "longitude_0_1deg",
}


def load_data(path: Path) -> pd.DataFrame:
    data = pd.read_csv(path, keep_default_na=False)
    if set(data.columns) != EXPECTED_COLUMNS:
        raise ValueError("Schema-locked analytical input has unexpected columns")
    if not data["analysis_bin"].isin(ext.BIN_LABELS).all():
        raise ValueError("Unexpected analytical period")
    direct = data["direct_date"].astype(str).str.lower()
    if not direct.isin(["true", "false"]).all():
        raise ValueError("direct_date must be a true/false indicator")
    data["direct_date"] = direct.eq("true")
    data = data.rename(columns={"site_key": "locality", "study_key": "publication",
                                "mt_category": "mt_l1_pooled", "y_category": "y_l1_pooled"})
    data["year_ce"] = 1950 - pd.to_numeric(data["date_bp"], errors="raise")
    return data


def marker_specs(data: pd.DataFrame) -> dict[str, tuple[str, list[str]]]:
    """Freeze encoding and column order on the full input, before any subset."""
    return {marker: (column, data.loc[data[column] != "", column].value_counts().index.tolist())
            for marker, column in [("mtDNA", "mt_l1_pooled"), ("Y", "y_l1_pooled")]}


def build_profiles(data: pd.DataFrame, column: str, categories: list[str], minimum: int) -> pd.DataFrame:
    table = ext.site_profile_table(data, column, categories, minimum)
    if table.empty:
        # The archived helper returns a columnless frame when no profile passes.
        table = pd.DataFrame(columns=["country", "site", "time_group", "n_calls", "publication",
                                      *[f"h_{cat}" for cat in categories], *[f"p_{cat}" for cat in categories]])
    return table


def fitted_profile_signature(table: pd.DataFrame) -> str:
    """Hash only fitted responses/design/clusters, not unused publication labels."""
    cols = ["country", "site", "time_group", *[col for col in table if col.startswith("h_")]]
    return hashlib.sha256(table[cols].to_csv(index=False, float_format="%.17g").encode()).hexdigest()


def prepare_country_profiles(table: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Preserve the primary analysis's explicit singleton-country exclusion."""
    country_counts = table["country"].value_counts()
    dropped = country_counts[country_counts < 2].index.tolist()
    return table.loc[~table["country"].isin(dropped)].reset_index(drop=True), dropped


def model_design(table: pd.DataFrame, publication: bool = False,
                 site: bool = False) -> tuple[np.ndarray, np.ndarray]:
    x0 = ext.design_country(table)
    if publication:
        # This is a factor of the set of contributing study labels, as in v4.
        # A joint profile has one combination level, NOT several independent rows.
        x0 = np.column_stack([x0, pd.get_dummies(table["publication"], drop_first=True).astype(float)])
    if site:
        cluster = table["country"].astype(str) + "|||" + table["site"].astype(str)
        x0 = np.column_stack([x0, pd.get_dummies(cluster, drop_first=True).astype(float)])
    return x0, np.column_stack([x0, ext.period_effect_matrix(table, ext.BIN_LABELS)])


def analyze_model(table: pd.DataFrame, n_resamples: int, rng: np.random.Generator,
                  *, publication: bool = False, site: bool = False,
                  perform_test: bool = True) -> dict[str, object]:
    """No rows are dropped here; unit-leverage models receive no HC2 P value."""
    n = len(table)
    if n == 0:
        return {"valid": False, "invalid_reason": "no eligible profiles", "n_analyzed_profiles": 0,
                "n_calls_in_analyzed_profiles": 0, "n_sites": 0, "raw_cluster_wild_p": math.nan,
                "wild_resamples_completed": 0, "partial_r2": math.nan, "pseudo_f": math.nan}
    ycols = [col for col in table if col.startswith("h_") and table[col].notna().all()]
    y = table[ycols].to_numpy(float)
    x0, x1 = model_design(table, publication, site)
    m0, m1 = ext.residual_maker(x0), ext.residual_maker(x1)
    rank0, rank1 = int(np.linalg.matrix_rank(x0)), int(np.linalg.matrix_rank(x1))
    df_effect, df_resid = rank1 - rank0, n - rank1
    s0, s1 = ext.sse(m0, y), ext.sse(m1, y)
    leverage = 1.0 - np.diag(m0)
    cluster = table["country"].astype(str) + "|||" + table["site"].astype(str)
    _, cluster_index = np.unique(cluster, return_inverse=True)
    cluster_counts = cluster.value_counts()
    invalid = []
    if df_effect <= 0:
        invalid.append("non-positive effect degrees of freedom")
    if df_resid < 5:
        invalid.append("fewer than five residual degrees of freedom")
    if s1 <= np.finfo(float).eps:
        invalid.append("zero full-model residual SSE")
    if leverage.max(initial=0.0) >= 1 - 1e-8:
        invalid.append("unit reduced-model leverage; no rows removed")
    partial_r2 = (s0 - s1) / s0 if s0 > np.finfo(float).eps else math.nan
    observed = ((s0 - s1) / df_effect) / (s1 / df_resid) if df_effect > 0 and df_resid > 0 and s1 > np.finfo(float).eps else math.nan
    p_value, completed = math.nan, 0
    if not invalid and perform_test:
        fitted0 = y - m0 @ y
        residual0 = (m0 @ y) / np.sqrt(np.clip(1.0 - leverage, 1e-10, None))[:, None]
        ge = 0
        for _ in range(n_resamples):
            signs = rng.choice((-1.0, 1.0), size=cluster_index.max() + 1)
            y_star = fitted0 + residual0 * signs[cluster_index, None]
            s0_star, s1_star = ext.sse(m0, y_star), ext.sse(m1, y_star)
            f_star = ((s0_star - s1_star) / df_effect) / (s1_star / df_resid)
            ge += f_star >= observed
        completed = n_resamples
        p_value = (ge + 1) / (n_resamples + 1)
    return {
        "n_analyzed_profiles": n, "n_calls_in_analyzed_profiles": int(table["n_calls"].sum()),
        "n_sites": int(cluster_counts.size), "n_multitime_sites": int((cluster_counts > 1).sum()),
        "n_observed_periods": table["time_group"].nunique(), "n_countries": table["country"].nunique(),
        "rank_reduced": rank0, "rank_full": rank1, "n_reduced_design_columns": x0.shape[1],
        "n_full_design_columns": x1.shape[1], "df_effect": df_effect, "df_resid": df_resid,
        "reduced_sse": s0, "full_sse": s1, "partial_r2": partial_r2,
        "iid_rank_reference_r2": df_effect / (n - rank0) if n > rank0 else math.nan,
        "df_adjusted_partial_r2_descriptive": 1 - (s1 / df_resid) / (s0 / (n - rank0))
            if df_resid > 0 and n > rank0 and s0 > np.finfo(float).eps else math.nan,
        "pseudo_f": observed, "raw_cluster_wild_p": p_value,
        "max_reduced_leverage": float(leverage.max(initial=0.0)),
        "n_unit_reduced_leverage_profiles": int((leverage >= 1 - 1e-8).sum()),
        "n_profile_publication_combinations": table["publication"].nunique(),
        "n_publications_after_splitting_combinations": ext.data_for_audit_publications(table),
        "valid": not invalid, "invalid_reason": "; ".join(invalid),
        "wild_resamples_completed": completed,
    }


def paired_holm(frame: pd.DataFrame, group_columns: list[str]) -> pd.DataFrame:
    frame = frame.copy()
    frame["holm_two_marker_p"] = np.nan
    for _, idx in frame.groupby(group_columns, dropna=False).groups.items():
        if set(frame.loc[idx, "marker"]) != {"mtDNA", "Y"} or len(idx) != 2:
            raise ValueError("Each scenario must retain both prespecified marker hypotheses")
        frame.loc[idx, "holm_two_marker_p"] = holm_pvalues(
            frame.loc[idx, "raw_cluster_wild_p"], family_size=2)
    frame["holm_family_size"] = 2
    return frame


def baseline_check(frame: pd.DataFrame, resamples: int, seed: int) -> dict[str, object]:
    old = pd.read_csv(ROOT / "analysis_extensions/statistical_extensions_v4/results/stable_profile_cluster_tests.csv")
    baseline = frame.loc[frame["scenario"] == "baseline"]
    exact_columns = ["n_input_profiles", "n_analyzed_profiles", "n_calls_in_analyzed_profiles", "n_sites", "df_effect", "df_resid"]
    float_columns = ["partial_r2", "pseudo_f"]
    if resamples == 9999 and seed == 20260821:
        float_columns.append("raw_cluster_wild_p")
    rows = []
    for row in baseline.itertuples(index=False):
        match = old.loc[(old.marker == row.marker) & (old.minimum_calls == row.minimum_calls)].iloc[0]
        for col in exact_columns:
            if getattr(row, col) != match[col]:
                raise AssertionError(f"Baseline count/rank mismatch: {row.marker}/{row.minimum_calls}/{col}")
        for col in float_columns:
            if not np.isclose(getattr(row, col), match[col], atol=1e-12, rtol=0):
                raise AssertionError(f"Baseline statistic mismatch: {row.marker}/{row.minimum_calls}/{col}")
        rows.append({"marker": row.marker, "minimum_calls": row.minimum_calls,
                     "all_checked_fields_match": True})
    return {"compared_to": "analysis_extensions/statistical_extensions_v4/results/stable_profile_cluster_tests.csv",
            "checked_exact_columns": exact_columns, "checked_numeric_columns": float_columns,
            "rows": rows}


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT)
    parser.add_argument("--outdir", type=Path, default=OUT)
    parser.add_argument("--wild-resamples", type=ext.positive_int, default=9999)
    parser.add_argument("--seed", type=ext.positive_int, default=20260821)
    parser.add_argument("--minimum-calls", nargs="+", type=int, choices=[2, 3], default=[2, 3])
    args = parser.parse_args(argv)
    args.input, args.outdir = args.input.resolve(), args.outdir.resolve()
    if not args.input.is_file():
        parser.error("input must be a file")
    if len(set(args.minimum_calls)) != len(args.minimum_calls):
        parser.error("minimum-calls entries must be unique")
    output_names = ["sensitivities_cluster_tests.csv", "sensitivities_publication_identifiability.csv",
                    "sensitivities_baseline_verification.json", "sensitivities_manifest.json", "SENSITIVITIES_METHODS.md"]
    if any(args.outdir / name == args.input for name in output_names):
        parser.error("an output would overwrite the input")
    started = time.monotonic()
    data = load_data(args.input)
    specs = marker_specs(data)
    ext.SEED = args.seed
    args.outdir.mkdir(parents=True, exist_ok=True)
    scenarios = [("baseline", "", data), ("direct_dates_only", "", data.loc[data.direct_date].copy())]
    scenarios.extend(("leave_one_publication_out", publication, data.loc[data.publication != publication].copy())
                     for publication in sorted(data.publication.unique()))
    records, identifiability = [], []
    baseline_signatures = {}
    for scenario, excluded, subset in scenarios:
        for minimum in args.minimum_calls:
            for marker, (column, categories) in specs.items():
                # Subset subjects first; then pool profiles; finally apply >=m calls.
                table = build_profiles(subset, column, categories, minimum)
                common = {"scenario": scenario, "excluded_publication": excluded,
                          "marker": marker, "minimum_calls": minimum,
                          "n_subjects_in_subset": len(subset),
                          "n_marker_calls_in_subset": int(subset[column].ne("").sum()),
                          "n_input_profiles": len(table),
                          "n_calls_in_input_profiles": int(table["n_calls"].sum()),
                          "n_input_sites": len(table[["country", "site"]].drop_duplicates()),
                          "wild_resamples_requested": args.wild_resamples}
                retained, dropped = prepare_country_profiles(table)
                signature = fitted_profile_signature(retained)
                if scenario == "baseline":
                    baseline_signatures[(marker, minimum)] = signature
                baseline_equivalent = signature == baseline_signatures[(marker, minimum)]
                # An exclusion that changes no eligible response/design/cluster
                # must not appear influential solely because of Monte Carlo noise.
                seed_label = f"stable:{marker}:{minimum}" if baseline_equivalent else f"review_sensitivity:{scenario}:{excluded}:{marker}:{minimum}"
                result = analyze_model(retained, args.wild_resamples, ext.named_rng(seed_label))
                records.append({**common, **result,
                                "dropped_singleton_countries": "|".join(dropped),
                                "n_dropped_singleton_country_profiles": len(table) - len(retained),
                                "n_calls_in_dropped_profiles": int(table["n_calls"].sum() - retained["n_calls"].sum()),
                                "fitted_profiles_sha256": signature,
                                "same_fitted_profiles_as_baseline": baseline_equivalent,
                                "rng_label": seed_label,
                                "estimand": "categorical period association after country adjustment in equally weighted eligible site-period Hellinger profiles"})
                # Retain EVERY threshold-qualified profile for the publication
                # audit, including singleton-country and singleton-study cells.
                # No HC2 denominator repair by covert deletion is permitted.
                if scenario in ["baseline", "direct_dates_only"]:
                    for model, include_site in [("country_publication_combination", False),
                                                ("country_publication_combination_site", True)]:
                        label = f"review_publication:{scenario}:{model}:{marker}:{minimum}"
                        diagnosis = analyze_model(table, args.wild_resamples, ext.named_rng(label),
                                                  publication=True, site=include_site,
                                                  perform_test=not include_site)
                        identifiability.append({**common, **diagnosis, "model": model,
                            "nominal_period_df": len(ext.BIN_LABELS) - 1,
                            "profiles_dropped_for_leverage": 0,
                            "inference_requested": not include_site,
                            "rng_label": label,
                            "publication_encoding": "factor of sorted contributing-publication combinations; mixed-study profile is one response row",
                            "estimand": "descriptive period contrast conditional on country and profile publication-combination" + (" and site fixed effects" if include_site else "")})
        print(f"Completed {scenario} {excluded}", flush=True)
    tests = paired_holm(pd.DataFrame(records), ["scenario", "excluded_publication", "minimum_calls"])
    audit = paired_holm(pd.DataFrame(identifiability), ["scenario", "model", "minimum_calls"])
    verification = baseline_check(tests, args.wild_resamples, args.seed)
    tests.to_csv(args.outdir / output_names[0], index=False)
    audit.to_csv(args.outdir / output_names[1], index=False)
    (args.outdir / output_names[2]).write_text(json.dumps(verification, indent=2) + "\n")
    method = """# Rebuilt-profile sensitivities, review revision v4.3

These exploratory analyses retain the frozen input and category encoding. The
primary threshold is **at least two marker calls per site-period profile**;
at least three calls is a higher-threshold sensitivity specified for this
review audit before its outcome inspection. The original change to the >=2
primary threshold remained a post-audit revision, not preregistration. Direct-date and
leave-one-publication-out filters act on subject rows **before** profiles are
rebuilt and thresholds reapplied. There is no reuse of full-sample profiles or
of the historical all-profile inference. All 15 recorded study labels are
excluded one at a time, without selecting a study from its resulting P value.

The response is the Hellinger transform of an equally weighted site-period
lineage composition. The reduced model contains country; the full model adds
the fixed eight-level period factor. Matrix ranks, rather than nominal design
column counts, give numerator and residual degrees of freedom. As in v4,
countries represented by exactly one threshold-qualified profile are excluded
from the country-adjusted HC2 test. Their profile/call counts are explicit.
This eligibility rule can change the sample composition after a subset filter.

Null-imposed HC2 Rademacher wild resampling assigns one sign to every profile
of each country-locality cluster, with a plus-one P-value correction. Each
scenario/threshold retains the prespecified family of **two marker hypotheses**
for Holm adjustment, even when one P value is not estimable. This does not
control multiplicity over all publication exclusions, thresholds, or model
specifications; the suite is exploratory and does not establish robustness by
counting significant rows. Loss of significance can reflect loss of precision,
changed eligible samples, or altered composition; it does not prove confounding.

The baseline RNG labels exactly reproduce v4. A subset whose eligible fitted
responses, design, and clusters are byte-identical to baseline reuses that same
stream and yields exactly the same P value; this prevents irrelevant exclusions
from manufacturing Monte Carlo sensitivity. Other new scenario labels produce
deterministic independent streams. Categories and their ordering are fixed on
the full frozen input rather than re-pooled within a small subset. Output files
contain aggregate statistics, not new person or site records.

`partial_r2` is the period-associated fraction of residual Hellinger variation
after the reduced model, NOT a fraction of total population-genetic variation.
`iid_rank_reference_r2 = df_effect / (n_profiles - rank_reduced)` is an
algebraic reference from an isotropic iid-error model; it is NOT the calibrated
null expectation for these heteroscedastic, clustered profiles. The reported
degrees-of-freedom-adjusted partial R2 is likewise descriptive, not a validated
cluster-adjusted effect estimator. Thresholds and subset scenarios have
different samples and model dimensions, so their raw R2 values are not direct
evidence that an underlying biological effect grows.

The separate publication audit retains all threshold-qualified profiles.
Its nuisance model is country plus a categorical factor of the **combination
of contributing study labels in each profile**, matching the existing v4
encoding. That factor is not an independently estimated contribution of every
publication to every person. A second structural audit adds site fixed effects.
No high-leverage study/country/site cells are removed. Unit reduced-model
leverage, insufficient residual degrees of freedom, and rank deficiencies are
reported explicitly. A model with invalid HC2 residual scaling receives no
bootstrap P value. Its OLS decomposition and rank increment are descriptive
identifiability diagnostics, not valid inferential P values or evidence of no
period effect. The site fixed-effect audit is structural only.

The available `direct_date` flag restricts the subset to catalogue-designated
direct dates; it does not propagate a calibrated radiocarbon posterior or remove
all dating uncertainty. No source acquisition or AmtDB version update occurs.
"""
    (args.outdir / "SENSITIVITIES_METHODS.md").write_text(method, encoding="utf-8")
    manifest = {
        "analysis": "review_revision_v4_3_rebuilt_profile_sensitivities",
        "input": ext.manifest_path(args.input), "input_sha256": ext.sha256(args.input),
        "seed": args.seed, "wild_resamples": args.wild_resamples,
        "minimum_calls": args.minimum_calls, "holm_prespecified_marker_family_size": 2,
        "full_input_rows": len(data), "full_input_publication_labels": data.publication.nunique(),
        "scenario_count": len(scenarios), "statistical_rows": len(tests),
        "publication_audit_rows": len(audit),
        "category_orders": {marker: cats for marker, (_, cats) in specs.items()},
        "elapsed_seconds": time.monotonic() - started,
        "python": platform.python_version(),
        "package_versions": {name: importlib.metadata.version(name) for name in ["numpy", "pandas", "scipy", "scikit-learn"]},
        "command": "python analysis_extensions/review_revision_v4_3/run_revised_sensitivities.py --wild-resamples "
                   + str(args.wild_resamples) + " --seed " + str(args.seed) + " --minimum-calls " + " ".join(map(str, args.minimum_calls)),
        "code_sha256": {ext.manifest_path(path): ext.sha256(path) for path in [Path(__file__), Path(ext.__file__), ROOT / "analysis/statistical_utils.py"]},
        "output_sha256": {name: ext.sha256(args.outdir / name) for name in output_names if name != "sensitivities_manifest.json"},
        "baseline_verification_passed": True,
    }
    (args.outdir / "sensitivities_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"rows": len(tests), "runtime_seconds": manifest["elapsed_seconds"], "baseline_passed": True}), flush=True)


if __name__ == "__main__":
    main()
