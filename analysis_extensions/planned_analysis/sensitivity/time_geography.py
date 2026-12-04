"""Post hoc time and geography checks. Python 3.10+, NumPy. Estimates in percentage points."""
from pathlib import Path
import argparse
import csv
import math
import runpy

import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("input", type=Path, help="S1_people.csv or a repository root")
parser.add_argument("--out", type=Path, default=Path("results"))
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)


def write(name, header, rows):
    with (args.out / (name + ".csv")).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)


def catalogue(src):
    if src.is_file():
        with src.open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))
    p = src / "analysis_extensions/source_lineages"
    rules = runpy.run_path(str(p / "build.py"))
    with (p / "results/source_lineages.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r.update(rules["location_fields"](r["individual_id"], r["site_key"],
                                          r["latitude_0_1deg"], r["longitude_0_1deg"]))
        if r["y_reported"] == "A1":
            r["y_macro"] = rules["y_levels"](r["y_reported"], r["y_isogg_reported"])[0]
    return rows


s1 = catalogue(args.input)
assert len(s1) == len({r["project_record_id"] for r in s1}) == 489
mt = [r for r in s1 if r["country"] in {"Kazakhstan", "Kyrgyzstan"} and r["mt_macro"]]
for r in mt:
    r["period"] = r["analysis_bin"][1]
    r["m"] = int(r["mt_macro"] in set("ABCDFGYZ"))
    r["y"] = int(r["y_macro"] in set("CDNOQ"))
men = [r for r in mt if r["molecular_sex"] == "M" and r["y_macro"] not in ("", "Basal/unresolved")]
assert len(men) == 154


def delta(g):
    return 100 * sum(r["y"] - r["m"] for r in g) / len(g)


def interval(a, b):
    sample = [r for r in men if r["period"] in a + b]
    keys = sorted({r["site_key"] for r in sample})
    mat = np.zeros((len(keys), 4))
    for r in sample:
        j = 0 if r["period"] in a else 2
        mat[keys.index(r["site_key"]), j:j+2] += [r["y"] - r["m"], 1]
    n = len(keys)
    draws = np.random.default_rng(41022).multinomial(n, [1/n] * n, size=99999) @ mat
    valid = draws[(draws[:, 1] > 0) & (draws[:, 3] > 0)]
    V = 100 * (valid[:, 2]/valid[:, 3] - valid[:, 0]/valid[:, 1])
    early, late = [[r for r in sample if r["period"] in w] for w in (a, b)]
    return ["+".join("B"+p for p in a), "+".join("B"+p for p in b), len(early), len(late), delta(early), delta(late),
            delta(late) - delta(early), *np.quantile(V, [.025, .975]), len(valid)]


win = [("3", "4"), ("123", "45678")]
for p in "12345678":
    win.append(("123".replace(p, ""), "45678".replace(p, "")))
write("S4_H2_contrasts", "earlier later n1 n2 delta1_pp delta2_pp change_pp lo95 hi95 valid",
      [interval(a, b) for a, b in win])
out = []
for p in "12345678":
    g = [r for r in men if r["period"] == p]
    out.append(["B"+p, len(g), sum(r["m"] for r in g), sum(r["y"] for r in g),
                sum(r["y_macro"] == "Q" for r in g), delta(g)])
write("S4_H2_periods", "period men mt8 y5 q delta_pp", out)


def km(a, b):
    lat, lon, x, y = map(math.radians, map(float, [*a, *b]))
    return 12742 * math.asin(math.sqrt(math.sin((lat-x)/2)**2 +
                            math.cos(lat)*math.cos(x)*math.sin((lon-y)/2)**2))


def coord(r, rule):
    if r["site_key"] == "SITE0024" and rule == "field":
        return 47.3, 82.1  # Samashev 2021, eastern part of the burial field only.
    return float(r["latitude_0_1deg"]), float(r["longitude_0_1deg"])


def spatial(g, other, d, rule):
    keep = [r for r in g if any((r["site_key"] == t["site_key"] if not d
            else km(coord(r, rule), coord(t, rule)) <= d) for t in other)]
    return sum(r["m"] for r in keep), len(keep), len({r["site_key"] for r in keep})


def t975(df):
    # Integrate the Student density from zero to the critical value.
    nodes, weights = np.polynomial.legendre.leggauss(48)
    scale = math.exp(math.lgamma((df+1)/2) - math.lgamma(df/2))/math.sqrt(df*math.pi)
    lo, hi = 0., 4.
    for _ in range(50):
        m = (lo+hi)/2
        x = (nodes+1)*m/2
        prob = scale*m/2 * (weights @ ((1+x*x/df)**(-(df+1)/2)))
        if prob < 0.475:
            lo = m
        else:
            hi = m
    return (lo+hi)/2


def slope(rows, rule):
    # Same continuous 900 BCE hinge, linear probability model and CR1 site covariance.
    studies = sorted({r["study_key"] for r in rows})[1:]
    sites = sorted({r["site_key"] for r in rows})
    design = []
    for r in rows:
        t = (2850-float(r["date_bp"]))/1000
        design.append([1, *coord(r, rule), r["country"] == "Kyrgyzstan",
                       *(r["study_key"] == s for s in studies), min(0,t), max(0,t)])
    x = np.asarray(design, dtype=float)
    y = np.array([r["m"] for r in rows])
    beta, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    n, g = len(rows), len(sites)
    score = np.zeros((g, x.shape[1]))
    np.add.at(score, [sites.index(r["site_key"]) for r in rows], x*(y-x@beta)[:, None])
    bread = np.linalg.pinv(x.T @ x)
    v = bread @ (score.T @ score) @ bread * g/(g-1) * (n-1)/(n-rank)
    d = t975(g-1)*math.sqrt(v[-1,-1])
    return [rule, n, g, beta[-1]*100, (beta[-1]-d)*100, (beta[-1]+d)*100]


space, slopes = [], []
for rule in ["aadr", "field", "omit"]:
    geog = [r for r in mt if r["latitude_0_1deg"] and r["longitude_0_1deg"]
            and not (rule == "omit" and r["site_key"] == "SITE0024")]
    slopes.append(slope(geog, rule))
    a, b = [[r for r in geog if r["country"] == "Kazakhstan" and r["period"] == w]
            for w in ("3","4")]
    for d in [100,200,300,0]:
        x, y = spatial(a,b,d,rule), spatial(b,a,d,rule)
        space.append([rule,d or "same_site", *x, *y, 100*(y[0]/y[1]-x[0]/x[1])])
assert abs(slopes[0][3]-36.12581642) < 1e-6
assert space[0][2:8] == space[4][2:8] == [4,45,18,15,44,27]
assert space[1][3] == 49 and space[5][3] == 58
write("S4_H1_radius", "location radius_km mt8_B3 n_B3 sites_B3 mt8_B4 n_B4 sites_B4 change_pp", space)
write("S4_H1_slope", "location n sites post900_pp_per_1000y lo95 hi95", slopes)
