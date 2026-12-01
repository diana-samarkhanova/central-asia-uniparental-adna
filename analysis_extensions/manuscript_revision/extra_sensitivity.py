"""Manuscript sensitivity analyses. Run with --repo pointing to the public analytical repository."""
import argparse
import importlib.util
from pathlib import Path


def load_grid(repo):
    path = repo / "results/review-reanalysis/specifications/run_specs.py"
    spec = importlib.util.spec_from_file_location("review_grid", path)
    grid = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(grid)
    return grid


def apply_crosswalk(coded, calls):
    changed = coded.copy().set_index("project_record_id")
    assert changed.index.is_unique
    ids = calls.project_record_id
    assert ids.is_unique and set(ids).issubset(changed.index)
    assert (changed.loc[ids, "mt_category"] == "").all()
    eligible = set(coded.loc[coded.mt_category != "", "mt_category"])
    changed.loc[ids, "mt_category"] = calls.mt_macro.where(calls.mt_macro.isin(eligible), "Other").to_numpy()
    changed.loc[ids, "mt_called"] = True
    return changed.reset_index()


def omnibus(grid, coded, calls, references):
    import numpy as np
    import pandas as pd
    reference = references[references.scenario == "baseline"].copy()
    categories = coded.loc[coded.mt_category != "", "mt_category"].value_counts().index.tolist()
    qc = calls.primary_sensitivity_eligible.astype(str).str.lower() == "true"
    versions = {"AADR": calls.iloc[:0], "Boz_QC": calls[qc & (calls.publication_key == "Rymbekova2026")],
                "Boz_Berel_QC": calls[qc], "all_22": calls}
    rows = []
    for scenario, overlay in versions.items():
        data = apply_crosswalk(coded, overlay)
        n_calls = int(data.mt_called.sum())
        assert len(data) == 489 and n_calls == {"AADR":438, "Boz_QC":447, "Boz_Berel_QC":459, "all_22":460}[scenario]
        all_profiles = grid.build_profiles(data, "mt_category", categories)
        for minimum in (1, 2, 3):
            eligible = all_profiles[all_profiles.n >= minimum]
            keep = eligible.country.map(eligible.country.value_counts()) >= 2
            use = eligible[keep]
            counts = np.vstack(use.counts)
            y = np.sqrt(counts / counts.sum(axis=1, keepdims=True))
            for basis in grid.FORMS:
                reduced = reference[(reference.minimum_calls == minimum) & (reference.time_basis == basis)]
                design = grid.model_arrays(use, grid.time_design(eligible, basis)[keep])
                label = f"stable:mtDNA:{minimum}" if basis == grid.FORMS[0] else f"continuous:mtDNA:{minimum}:{basis}"
                signs = grid.rng_for(label).choice((-1., 1.), size=(9999, use.site.nunique()))
                r2, f, p, reason = grid.wild_test(y, design, signs)
                assert not reason
                y_p = reduced.loc[reduced.marker == "Y", "raw_p"].item()
                adjusted = grid.holm_pvalues([p, y_p], family_size=2)
                if scenario == "AADR":
                    old = reduced[reduced.marker == "mtDNA"].iloc[0]
                    for value, ref in ((p,old.raw_p), (r2,old.partial_r2), (adjusted[0],old.holm_two_markers)):
                        assert np.isclose(value,ref,rtol=0,atol=1e-10)
                rows.append(dict(scenario=scenario, marker="mtDNA", called_mt=n_calls,
                                 people_either=int((data.mt_called | data.y_called).sum()),
                                 dual_calls=int((data.mt_called & data.y_called).sum()),
                                 minimum=minimum, time_basis=basis, profiles=len(use), sites=use.site.nunique(),
                                 analysed_calls=int(use.n.sum()), partial_r2=r2, pseudo_f=f, raw_p=p,
                                 y_raw_p=y_p, mt_holm=adjusted[0], y_holm=adjusted[1]))
    return pd.DataFrame(rows)


def geographic_comparison(source):
    import numpy as np
    import pandas as pd
    d = source[source.country == "Kazakhstan"].copy()
    d["epoch"] = d.analysis_bin.str[:2].map({"B3":"B3","B6":"B6-B8","B7":"B6-B8","B8":"B6-B8"})
    site_coords = d[["site_key","latitude_0_1deg","longitude_0_1deg"]].replace("",np.nan).dropna().drop_duplicates()
    assert site_coords.site_key.is_unique
    d["mt8"] = d.mt_macro.isin(list("ABCDFGYZ")).astype(float).where(d.mt_macro.str.match(r"^(HV|[A-Z])$"))
    y_known = d.y_macro.str.match(r"^[A-Z]$") & ~d.y_macro.isin(["P","F","K"])
    r_ambiguous = (d.y_macro == "R") & ~d.y_prefix.str.match(r"^R[0-9]")
    r_ambiguous |= (d.y_macro == "R") & d.y_prefix.isin(["R","R1"])
    d["Y_R1a_R1b"] = d.y_prefix.str.upper().str.match(r"^R1[AB]").astype(float).where(y_known & ~r_ambiguous)
    outputs, matched_sites = [], []
    for marker in ("mt8","Y_R1a_R1b"):
        use = d.dropna(subset=["epoch",marker])
        groups = use.groupby(["epoch","site_key"])[marker].agg(hits="sum",called="count",fraction="mean").reset_index()
        groups = groups.merge(site_coords,on="site_key",validate="many_to_one")
        early, late = [groups[groups.epoch == name].reset_index(drop=True) for name in ("B3","B6-B8")]
        def coordinates(df):
            return np.deg2rad(df[["latitude_0_1deg","longitude_0_1deg"]].to_numpy(dtype=float))
        a,b = coordinates(early),coordinates(late)
        h = np.sin((a[:,None,0]-b[None,:,0])/2)**2 + np.cos(a[:,None,0])*np.cos(b[None,:,0])*np.sin((a[:,None,1]-b[None,:,1])/2)**2
        distance = 6371.0088 * 2*np.arcsin(np.sqrt(np.clip(h,0,1)))
        for radius in (100, 200, 300, np.inf):
            for table, nearest in ((early,distance.min(axis=1)),(late,distance.min(axis=0))):
                selected = table[nearest <= radius]
                outputs.append(dict(marker=marker,epoch=table.epoch.iloc[0],radius_km=radius,sites=len(selected),
                                    calls=int(selected.called.sum()),hits=int(selected.hits.sum()),
                                    fraction_individual=selected.hits.sum()/selected.called.sum() if len(selected) else np.nan,
                                    fraction_equal_site=selected.fraction.mean()))
                for row, dist in zip(table.itertuples(),nearest):
                    if dist <= radius:
                        matched_sites.append(dict(marker=marker,radius_km=radius,epoch=row.epoch,site_key=row.site_key,
                                                  hits=int(row.hits),calls=row.called,nearest_other_epoch_km=dist))
    return pd.DataFrame(outputs),pd.DataFrame(matched_sites)


def context_examples(source):
    import pandas as pd
    d = source.copy()
    matches = {
        "Botai": d.locality.str.startswith("Botai ("),
        "Gonur": d.locality.str.startswith("Gonur ("),
        "Berel": d.locality.str.startswith("Berel ("),
        "Boz-Barmak": d.locality.str.startswith("Boz-Barmak ("),
        "Jetisu administrative locality label":d.locality.str.contains("(Jetisu Region,",regex=False) & (d.country=="Kazakhstan"),
        "Tian Shan explicit locality label, Kyrgyzstan":d.locality.str.contains("Tian Shan",regex=False) &
            (d.country=="Kyrgyzstan") & ~d.locality.str.contains("Kazakhstan",regex=False)
    }
    result = []
    for context, mask in matches.items():
        for period, group in d[mask].groupby(d.analysis_bin.str[:2]):
            mt = group.mt_macro
            identified = mt.str.match(r"^(HV|[A-Z])$")
            result.append(dict(context=context,period=period,sites=group.site_key.nunique(),people=len(group),
                               mt_called=int(identified.sum()),mt8=int(mt.isin(list("ABCDFGYZ")).sum()),
                               y_reported=int((group.y_reported!="").sum()),
                               y_R1a=int(group.y_prefix.str.upper().str.startswith("R1A").sum()),
                               y_R1b=int(group.y_prefix.str.upper().str.startswith("R1B").sum()),
                               localities=" | ".join(sorted(group.locality.unique()))))
    return pd.DataFrame(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args=parser.parse_args()
    repo = args.repo.resolve()
    args.out.mkdir(parents=True,exist_ok=True)
    grid = load_grid(repo)
    import pandas as pd
    raw = repo/"analysis_extensions/source_lineages/results"
    source = pd.read_csv(raw/"source_lineages.csv",keep_default_na=False)
    calls = pd.read_csv(raw/"mt_publication_crosswalk.csv",keep_default_na=False)
    ref = pd.read_csv(repo/"results/review-reanalysis/specifications/specification_grid.csv")
    coded=grid.load_catalogue()
    assert set(coded.project_record_id)==set(source.project_record_id)
    matched,sites = geographic_comparison(source)
    outputs={"restored_mt_global_models":omnibus(grid,coded,calls,ref),
             "kazakhstan_spatial_overlap":matched, "kazakhstan_selected_sites":sites,
             "named_local_contexts":context_examples(source)}
    for name, frame in outputs.items():
        frame.to_csv(args.out/(name+".csv"),index=False,float_format="%.12g")
    print("Verified AADR parity and wrote",len(outputs),"tables.")


if __name__ == "__main__":
    main()
