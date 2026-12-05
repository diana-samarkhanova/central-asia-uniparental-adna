"""Exploratory publication-enriched marker counts and paired contrasts in KZ and KG."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from analysis.lineage_rules import (
    MT8, Y4, Y5, NORTH, WINDOWS, eligible_y, named_mt, period_for_year, site_ratio_interval,
)
# Treat likely labels for the same cemetery/complex as one resampling block.
# The identifiers establish cluster membership only, not individual identity.
SITE = {'Koken': 'Koken', 'Boz-Barmak': 'SITE0103', 'Berel': 'SITE0011',
        'Birlik': 'SITE0014', 'Akbeit I': 'SITE0003', 'Serekty': 'SITE0082',
        'Issyk': 'SITE0032', 'Eleke Sazy': 'SITE0024', 'Koktubek II': 'Koktubek'}


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator='\n'); w.writeheader(); w.writerows(rows)


def bin_number(year):
    period = period_for_year(year)
    if period is None:
        raise ValueError(f"Date outside the study interval: {year}")
    return period


def known_mt(value):
    return named_mt(value) or value in {'group_MT8','group_other_mt'}


def known_y(value):
    return value in {'group_CDNO','group_other_y'} or eligible_y(value)


def summarize_additions(records, mt_levels, y_levels):
    keys=Counter()
    for r in records:
        y=r['y_call'].split(' (',1)[0]; y=y_levels(y,y)[0]; mt=mt_levels(r['mt_call'])[0]
        mt_group = 'MT8' if mt in MT8 else 'other' if known_mt(mt) else 'unresolved' if mt else 'missing'
        if y=='Q': y_group='Q'
        elif y in Y5: y_group='CDNO'
        elif known_y(y): y_group='other'
        elif y: y_group='unresolved'
        else: y_group='missing'
        keys[r['publication'],r['country'],bin_number(float(r['year_center'])),SITE.get(r['site'],r['site']),
             r['sex'],mt_group,y_group,int(bool(r['possible_aadr_duplicate']))]+=1
    cols=('publication','country','bin_number','site_block','sex','mt_class','y_class','possible_duplicate')
    return [dict(zip(cols,k),count=v) for k,v in sorted(keys.items())]


def site_interval(site_totals, draws, rng):
    if len(site_totals) < 2:
        return '', ''
    values = np.array([site_totals[k] for k in sorted(site_totals)])
    lo, hi = site_ratio_interval(values[:, 0], values[:, 1], draws, rng)
    return round(float(lo), 8), round(float(hi), 8)


def run(args):
    """Rebuild the overlap and duplicate-sensitivity scenarios from local source summaries."""
    src = args.repo/'analysis_extensions/source_lineages'; sys.path.insert(0, str(src))
    from build import mt_levels, y_levels
    source = read(src/'results/source_lineages.csv'); base = []
    for r in source:
        base.append(dict(id=r['individual_id'], country=r['country'], b=int(r['analysis_bin'][1]),
                         site=r['site_key'], sex=r['molecular_sex'], mt=r['mt_macro'], y=r['y_macro'],
                         pub=r['publication'], dup=''))
    cross = {r['individual_id']:r for r in read(src/'results/mt_publication_crosswalk.csv')}
    updates = {r['source_id']:r for r in read(args.data/'berel_published_updates.csv')}
    additions = []
    if args.aggregate_from:
        raw=read(args.aggregate_from)
        if {r['source_id'] for r in raw} & {r['id'] for r in base}:
            raise ValueError('Addition has an existing identifier')
        write(args.data/'additional_site_counts.csv', summarize_additions(raw,mt_levels,y_levels))
    # Keep published aggregate memberships distinct from named marker calls.
    mt_code={'MT8':'group_MT8','other':'group_other_mt','unresolved':'unresolved','missing':''}
    y_code={'CDNO':'group_CDNO','Q':'Q','other':'group_other_y','unresolved':'unresolved','missing':''}
    for r in read(args.data/'additional_site_counts.csv'):
        additions.extend(dict(country=r['country'],b=int(r['bin_number']),site=r['site_block'],sex=r['sex'],
                    mt=mt_code[r['mt_class']],y=y_code[r['y_class']],pub=r['publication'],dup=int(r['possible_duplicate']))
                    for _ in range(int(r['count'])))
    corrected = []; all_mt = []; mt_only = []
    for old in base:
        r = old.copy(); sid = r['id']; matched = cross.get(sid)
        if matched and matched['primary_sensitivity_eligible'].lower()=='true':
            assert not r['mt']; r['mt'] = matched['mt_macro']
        mt_only.append(r.copy())
        if sid in updates:
            u = updates[sid]; assert r['sex']=='U' and not r['y'] and matched['mt_publication_reported']==u['mt_call']
            r['sex'] = u['sex']; y = u['y_call'].split('(',1)[0]; r['y'] = y_levels(y,y)[0]
        corrected.append(r.copy())
        if matched: r['mt'] = matched['mt_macro']
        all_mt.append(r)
    gh_rows = [r for r in additions if r['pub']=='Ghalichi2026']
    scenarios = {'AADR':base, 'AADR_plus_Ghalichi_only':base + gh_rows, 'AADR_plus_21_mt':mt_only, 'AADR_plus_21_mt_and_Berel_sex_Y':corrected,
        'expanded_65':corrected + additions,
        'expanded_exclude_2_possible_duplicates':corrected + [r for r in additions if not r['dup']],
        'expanded_65_include_low_coverage_Boz_mt':all_mt + additions,
        'Ghalichi_only':gh_rows}
    pair_rows=[]; frequency_rows=[]; cohort_rows=[]
    for name, rows in scenarios.items():
        for region, group in [('five_countries',rows),('KZ_KG',[r for r in rows if r['country'] in NORTH])]:
            cohort_rows.append(dict(scenario=name,region=region,rows=len(group),mt_called=sum(bool(r['mt']) for r in group),
                y_called=sum(bool(r['y']) for r in group),both_called=sum(bool(r['mt'] and r['y']) for r in group),
                either_called=sum(bool(r['mt'] or r['y']) for r in group),known_males=sum(r['sex']=='M' for r in group)))
            if region!='KZ_KG': continue
            period_groups = [(name, periods) for name, periods in WINDOWS.items() if name != 'all']
            for p, periods in period_groups:
                eligible = [r for r in group if r['b'] in periods]; mt_rows = [r for r in eligible if known_mt(r['mt'])]
                mt_set=MT8|{'group_MT8'}
                categories = Counter(r['mt'] for r in mt_rows); hits=sum(categories[k] for k in mt_set)
                frequency_rows.append(dict(scenario=name,period=p,rows=len(eligible),mt_sites=len({r['site'] for r in mt_rows}),mt_members=hits,
                        mt_classifiable=len(mt_rows),fraction=round(hits/len(mt_rows),8) if mt_rows else ''))
                paired=[r for r in mt_rows if r['sex']=='M' and known_y(r['y'])]
                for y_name, y_set in [('CDNOQ',Y5),('CDNO',Y4)]:
                    y_set=y_set|{'group_CDNO'}
                    a,b,c,d = (sum((r['mt'] in mt_set)==m and (r['y'] in y_set)==y for r in paired) for m,y in [(True,True),(True,False),(False,True),(False,False)])
                    nt=len(paired); sites=defaultdict(lambda:[0,0])
                    for r in paired:
                        sites[r['site']][0]+=int(r['y'] in y_set)-int(r['mt'] in mt_set); sites[r['site']][1]+=1
                    lo,hi=site_interval(sites,args.draws,np.random.default_rng(20261202))
                    pair_rows.append(dict(scenario=name,period=p,y_set=y_name,paired_men=nt,paired_site_blocks=len(sites),mt_members=a+b,
                       y_members=a+c,Q_calls=sum(r['y']=='Q' for r in paired),both=a,mt_only=b,y_only=c,neither=d,
                       y_minus_mt=round((c-b)/nt,8) if nt else '',site_boot_low=lo,site_boot_high=hi))
    args.out.mkdir(parents=True, exist_ok=True)
    write(args.out/'cohort_sizes.csv',cohort_rows); write(args.out/'paired_contrasts.csv',pair_rows); write(args.out/'mt_fractions.csv',frequency_rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--repo',type=Path,required=True)
    parser.add_argument('--data',type=Path,default=HERE/'data'); parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--aggregate-from',type=Path,help='Optional local publication-row extract from rebuild_inputs.py to rebuild aggregate input')
    parser.add_argument('--draws',type=int,default=9999); run(parser.parse_args())
