"""Rebuild S5 from Gnecchi-Ruscone et al. 2021, Data file S4.

Usage: python gnecchi_s4.py abe4414_data_file_s4.xlsx output_directory
Requires openpyxl for reading the source workbook.
"""
from pathlib import Path
import argparse
import csv
import hashlib
from itertools import product

from openpyxl import load_workbook

DOI = "https://doi.org/10.1126/sciadv.abe4414"
DATA = "https://www.science.org/doi/suppl/10.1126/sciadv.abe4414/suppl_file/abe4414_data_file_s4.xlsx"
SHA = "4d9848b3d9143634e63844cddaf888eb1b9283ed4352afe8c35e540e88b6b787"
TARGETS = ("Tasmola_650BCE", "Sarmatians_450BCE", "Sarmatians_CaspianSteppe_350BCE",
           "Saka_TianShan_600BCE", "Saka_TianShan_400BCE", "Pazyryk_Berel_50BCE")
LATER = ("Tasmola_Birlik_640BCE", "Korgantas_300BCE", "Xianbei_Hun_Berel_300_CE",
         "Karakaba_830_CE", "Kayalyk_950_CE", "Hun_elite_350_CE")
STEPPE = ("steppe_MLBA_west", "steppe_MLBA_central")
REPRESENTATIVE = ("postBMAC", "BMAC")
HEADER = ["Target", "Компонент", "Остальные источники", "Доля, %", "SE, п. п.",
          "Лист S4", "Коэффициент", "SE", "p qpAdm", "Метка авторов", "Ячейка",
          "Порядок источников в S4", "Дубль в S4"]


def extract(src):
    if hashlib.sha256(src.read_bytes()).hexdigest() != SHA:
        raise ValueError("Check workbook version against " + DATA)
    wb = load_workbook(src, read_only=True, data_only=True)
    rows = {}
    passed = {t: set() for t in TARGETS[:2]}
    early, late = "3way_IA", "IA-outliers_&_post-IA"
    for sheet in (early, late):
        for i, r in enumerate(wb[sheet].values, 1):
            if i < 5:
                continue
            if sheet == early:
                t = r[0]
                if t not in TARGETS:
                    continue
                sources = tuple(r[2].split(";"))
                if len(sources) != 3 or sources[0] != "Khovsgol":
                    continue
                if t in passed and r[11] == "YES":
                    assert r[3] > .05
                    passed[t].add(sources)
                if sources[1] not in STEPPE:
                    continue
                if sources[2] not in REPRESENTATIVE and not (t in passed and sources[2] == "Turan_ChL"):
                    continue
                coef, se, p, flag, cell = r[5], r[8], r[3], r[11], f"F{i}"
                component, other = sources[0], sources[1:]
            else:
                t = r[1]
                if t not in LATER:
                    continue
                sources = tuple(r[4].split(";"))
                if len(sources) != 2 or sources[1] != "DevilsCave_N" or sources[0] not in (TARGETS[0], TARGETS[-1]):
                    continue
                coef, se, p, flag, cell = r[8], r[11], r[5], r[13], f"I{i}"
                component, other = sources[1], sources[:1]
            key = (t, *sources)
            if key in rows:
                assert rows[key][6:10] == [coef, se, p, flag]
                rows[key][-1] = cell
                continue
            rows[key] = [t, component, " + ".join(other), round(100*coef, 4), round(100*se, 4),
                         sheet, coef, se, p, flag, cell, ";".join(sources), ""]
    wb.close()
    common = set.intersection(*passed.values())
    expected = set(product(["Khovsgol"], STEPPE, (*REPRESENTATIVE, "Turan_ChL")))
    assert common == expected and len(rows) == 40
    full = sorted(rows.values(), key=lambda a: ((TARGETS+LATER).index(a[0]), int(a[10][1:])))
    additional = [r for r in full if r[11].endswith(";Turan_ChL")]
    assert {r[10]: r[3] for r in additional} == {"F273": 51.7, "F279": 50.0, "F179": 15.7, "F182": 13.0}
    paired = []
    for key in sorted(common, key=lambda k: (STEPPE.index(k[1]), (*REPRESENTATIVE, "Turan_ChL").index(k[2]))):
        a, b = [rows[(t, *key)] for t in TARGETS[:2]]
        paired.append([key[1], key[2], "Да" if key[2] in REPRESENTATIVE else "Нет",
                       a[3], b[3], round(a[3]-b[3], 4), a[10], b[10]])
    return full, additional, paired


def write(out, name, header, rows):
    with (out / name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def run(src, out):
    full, extra, pairs = extract(src)
    out.mkdir(parents=True, exist_ok=True)
    write(out, "S5_Gnecchi_models.csv", HEADER, full)
    write(out, "S5_Gnecchi_added.csv", HEADER, extra)
    write(out, "S5_Gnecchi_common.csv",
          ["Степной источник", "Южный источник", "Основные 4", "Тасмола, %", "Сарматы, %",
           "Разность, п. п.", "Тасмола, S4", "Сарматы, S4"], pairs)
    summary = []
    for label, subset in [("BMAC, postBMAC", [r for r in pairs if r[2] == "Да"]),
                          ("BMAC, postBMAC, Turan_ChL", pairs)]:
        summary.append([label, len(subset)] + [f(r[i] for r in subset) for i in (3, 4, 5) for f in (min, max)])
    write(out, "S5_Gnecchi_ranges.csv",
          ["Южные источники", "Число пар моделей", "Тасмола мин., %", "Тасмола макс., %",
           "Сарматы мин., %", "Сарматы макс., %", "Разность мин., п. п.", "Разность макс., п. п."], summary)
    write(out, "S5_source_rights_added.csv",
          ["source", "source_url", "material_used", "terms_observed", "reuse_in_this_review"],
          [["Gnecchi-Ruscone et al. 2021", DOI,
            "Data file S4, abe4414_data_file_s4.xlsx (3way_IA and IA-outliers_&_post-IA). Fig. 3A for proxy choice.",
            "Article CC BY-NC 4.0 (https://creativecommons.org/licenses/by-nc/4.0/). No separate licence identified for S4.",
            "Selected published qpAdm estimates, SE, p and source cells. Percentage conversion and model comparisons by this study. Original workbook not redistributed."]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.source, args.output)
