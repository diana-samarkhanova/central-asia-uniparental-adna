#!/usr/bin/env python3
"""Conditional calibration of the revised >=2 and >=3 categorical period tests.

Four country-only working nulls on each observed, leverage-filtered design.
See calibration_plan.json for settings fixed before looking at outcomes. This
checks neither selection of the profile threshold nor joint Holm family error.
Run from the repository root; use --check-only for the frozen-result parity gate.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import sys
import time

# Keep small matrix products single-threaded and reproducible.
for _thread_var in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[_thread_var] = '1'
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROFILE_PATH = ROOT / 'analysis_extensions/statistical_extensions_v4/results/stable_profile_vectors.csv'
REFERENCE_PATH = PROFILE_PATH.with_name('stable_profile_cluster_tests.csv')
SCENARIOS = ('hc2_rademacher', 'hc2_gaussian', 'multinomial', 'dirichlet_multinomial')
BIN_LABELS = ['B1 3500-2501 BCE', 'B2 2500-1801 BCE', 'B3 1800-901 BCE',
              'B4 900-201 BCE', 'B5 200 BCE-300 CE', 'B6 301-650 CE',
              'B7 651-1000 CE', 'B8 1001-1500 CE']


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def named_rng(seed: int, name: str) -> np.random.Generator:
    digest = hashlib.sha256(name.encode('utf-8')).digest()
    entropy = [seed] + [int.from_bytes(digest[i:i+4], 'little') for i in range(0, 16, 4)]
    return np.random.default_rng(np.random.SeedSequence(entropy))


def frozen_rng(marker: str, minimum: int) -> np.random.Generator:
    payload = f'20260821:stable:{marker}:{minimum}'.encode()
    return np.random.default_rng(int.from_bytes(hashlib.sha256(payload).digest()[:8], 'little'))


def design_matrix(table: pd.DataFrame, include_period: bool) -> np.ndarray:
    country = pd.get_dummies(table['country'], drop_first=True).astype(float).to_numpy()
    matrices = [np.ones((len(table), 1)), country]
    if include_period:
        matrices.append(pd.get_dummies(pd.Categorical(table['time_group'], categories=BIN_LABELS),
                                       drop_first=True).astype(float).to_numpy())
    return np.column_stack(matrices)


def basis(x: np.ndarray) -> np.ndarray:
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    tol = max(x.shape) * np.finfo(float).eps * s.max()
    return u[:, s > tol]


def wilson_interval(successes: int, trials: int) -> tuple[float, float]:
    if trials < 1 or not 0 <= successes <= trials:
        raise ValueError('Wilson interval needs trials > 0 and 0 <= successes <= trials')
    z = 1.959963984540054
    p = successes / trials
    denom = 1 + z*z/trials
    centre = (p + z*z/(2*trials))/denom
    half = z*math.sqrt(p*(1-p)/trials + z*z/(4*trials*trials))/denom
    return max(0., centre-half), min(1., centre+half)


@dataclass
class FixedDesign:
    table: pd.DataFrame
    response: np.ndarray
    q0: np.ndarray
    q1: np.ndarray
    cluster_index: np.ndarray
    leverage: np.ndarray
    input_count: int
    dropped: list[str]

    @classmethod
    def from_table(cls, input_table: pd.DataFrame) -> 'FixedDesign':
        table = input_table.copy().reset_index(drop=True)
        counts = table['country'].value_counts()
        dropped = sorted(counts[counts < 2].index.astype(str).tolist())
        table = table.loc[~table['country'].isin(dropped)].reset_index(drop=True)
        columns = [c for c in table if c.startswith('h_') and table[c].notna().all()]
        response = table[columns].to_numpy(float)
        if not len(table) or not len(columns) or not np.isfinite(response).all():
            raise ValueError('Missing or nonfinite profile responses')
        if not np.allclose((response**2).sum(axis=1), 1., atol=1e-12):
            raise ValueError('Hellinger profile squared coordinates must sum to one')
        calls = table['n_calls'].to_numpy(int)
        if not np.allclose(response**2*calls[:, None], np.rint(response**2*calls[:, None]), atol=1e-10):
            raise ValueError('Profiles do not reconstruct integer category counts')
        q0 = basis(design_matrix(table, False))
        q1 = basis(design_matrix(table, True))
        _, cluster_index = np.unique(table['country'].astype(str)+'|||'+table['site'].astype(str), return_inverse=True)
        leverage = np.sum(q0*q0, axis=1)
        if q1.shape[1] <= q0.shape[1] or len(table)-q1.shape[1] < 5 or leverage.max() >= 1-1e-8:
            raise ValueError('Design does not meet the revised model validity criteria')
        return cls(table, response, q0, q1, cluster_index, leverage, len(input_table), dropped)

    @property
    def df_effect(self) -> int:
        return self.q1.shape[1]-self.q0.shape[1]

    @property
    def df_resid(self) -> int:
        return len(self.table)-self.q1.shape[1]

    @property
    def n_clusters(self) -> int:
        return int(self.cluster_index.max()+1)

    def statistics(self, response: np.ndarray) -> tuple[float, float]:
        residual0 = response - self.q0 @ (self.q0.T @ response)
        residual1 = response - self.q1 @ (self.q1.T @ response)
        s0 = float(np.sum(residual0**2))
        s1 = float(np.sum(residual1**2))
        if not np.isfinite(s0+s1) or s0 <= 0 or s1 <= np.finfo(float).eps:
            raise ValueError('Degenerate simulated residual sums of squares')
        return ((s0-s1)/self.df_effect)/(s1/self.df_resid), (s0-s1)/s0

    def fitted_hc2(self, response: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        fitted = self.q0 @ (self.q0.T @ response)
        return fitted, (response-fitted)/np.sqrt(1-self.leverage[:, None])

    def p_value(self, response: np.ndarray, inner: int, rng: np.random.Generator,
                batch_size: int = 250) -> tuple[float, float, float]:
        """Fast exact algebra of the existing null-imposed cluster-wild test.

        M0 and M1 annihilate the reduced fitted response. Rademacher weights
        square to one, so total HC2 residual squared norm is fixed. Accumulate
        q*residual per cluster, then project each shared cluster-sign draw;
        this avoids allocating (inner, profile, category) response arrays.
        """
        if inner < 1 or batch_size < 1:
            raise ValueError('inner and batch_size must be positive')
        observed, r2 = self.statistics(response)
        _, residual = self.fitted_hc2(response)
        total = float(np.sum(residual**2))
        blocks = []
        for q in (self.q0, self.q1):
            by_cluster = np.zeros((self.n_clusters, q.shape[1], response.shape[1]))
            np.add.at(by_cluster, self.cluster_index, q[:, :, None]*residual[:, None, :])
            blocks.append(by_cluster.reshape(self.n_clusters, -1))
        greater = 0
        for start in range(0, inner, batch_size):
            size = min(batch_size, inner-start)
            signs = rng.choice((-1., 1.), size=(size, self.n_clusters))
            projected0 = signs @ blocks[0]
            projected1 = signs @ blocks[1]
            norm0 = np.einsum('ij,ij->i', projected0, projected0)
            norm1 = np.einsum('ij,ij->i', projected1, projected1)
            s1 = total-norm1
            if np.any(s1 <= np.finfo(float).eps):
                raise ValueError('Degenerate inner wild draw; calibration is not silently retried')
            statistics = ((norm1-norm0)/self.df_effect)/(s1/self.df_resid)
            greater += np.count_nonzero(statistics >= observed)
        return (greater+1.)/(inner+1.), observed, r2


@dataclass
class CountNull:
    probabilities: dict[str, np.ndarray]
    rho: float
    kappa: float

    @classmethod
    def estimate(cls, design: FixedDesign) -> 'CountNull':
        p = design.response**2
        calls = design.table['n_calls'].to_numpy(int)
        probabilities = {}
        numerator = denominator = 0.
        for country, indexes in design.table.groupby('country', sort=False).groups.items():
            idx = np.asarray(list(indexes), dtype=int)
            reconstructed = np.rint(p[idx]*calls[idx, None]).astype(int)
            probability = (reconstructed.sum(axis=0)+.5)/(reconstructed.sum()+.5*p.shape[1])
            probabilities[str(country)] = probability
            for index in idx:
                n = calls[index]
                if n > 1:
                    numerator += np.sum((p[index]-probability)**2-probability*(1-probability)/n)
                    denominator += np.sum(probability*(1-probability)*(1-1/n))
        if denominator <= 0:
            raise ValueError('Cannot estimate count-null overdispersion')
        rho = float(np.clip(numerator/denominator, 1e-6, .95))
        return cls(probabilities, rho, 1/rho-1)


def simulate_response(scenario: str, design: FixedDesign, count_null: CountNull,
                      rng: np.random.Generator) -> np.ndarray:
    if scenario in ('hc2_rademacher', 'hc2_gaussian'):
        fitted, hc2 = design.fitted_hc2(design.response)
        multipliers = (rng.choice((-1., 1.), size=design.n_clusters) if scenario == 'hc2_rademacher'
                       else rng.standard_normal(design.n_clusters))
        return fitted+hc2*multipliers[design.cluster_index, None]
    if scenario not in ('multinomial', 'dirichlet_multinomial'):
        raise ValueError(f'Unknown null generator {scenario}')
    response = np.zeros_like(design.response)
    cluster_p = {}
    for row, (country, calls, cluster) in enumerate(zip(design.table['country'].astype(str),
            design.table['n_calls'].to_numpy(int), design.cluster_index)):
        p = count_null.probabilities[country]
        if scenario == 'dirichlet_multinomial':
            if int(cluster) not in cluster_p:
                cluster_p[int(cluster)] = rng.dirichlet(count_null.kappa*p)
            p = cluster_p[int(cluster)]
        response[row] = np.sqrt(rng.multinomial(calls, p)/calls)
    return response


def parity_row(design: FixedDesign, marker: str, minimum: int, reference: pd.Series) -> dict:
    p, f, r2 = design.p_value(design.response, 9999, frozen_rng(marker, minimum))
    comparisons = {
        'n_input_profiles': design.input_count, 'n_analyzed_profiles': len(design.table),
        'n_calls_in_analyzed_profiles': int(design.table['n_calls'].sum()),
        'n_sites': design.n_clusters, 'df_effect': design.df_effect, 'df_resid': design.df_resid,
        'pseudo_f': f, 'partial_r2': r2, 'raw_cluster_wild_p': p,
    }
    for key, actual in comparisons.items():
        expected = reference[key]
        if not np.isclose(actual, expected, rtol=1e-11, atol=1e-12):
            raise AssertionError(f'Frozen parity failed {marker} >= {minimum} {key}: {actual} != {expected}')
    expected_dropped = str(reference['dropped_singleton_countries']) if pd.notna(reference['dropped_singleton_countries']) else ''
    if '|'.join(design.dropped) != expected_dropped:
        raise AssertionError('Singleton-country exclusion does not match frozen model')
    return {'marker': marker, 'minimum_calls': minimum, **comparisons,
            'rank_reduced': design.q0.shape[1], 'rank_full': design.q1.shape[1],
            'response_categories': design.response.shape[1],
            'dropped_singleton_countries': '|'.join(design.dropped),
            'max_reduced_leverage': float(design.leverage.max()),
            'isotropic_df_ratio_reference': design.df_effect/(len(design.table)-design.q0.shape[1]),
            'parity_passed': True}


def summarize(replicates: pd.DataFrame, designs: pd.DataFrame, inner: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    rejection_rows, null_rows = [], []
    for (marker, minimum, scenario), group in replicates.groupby(['marker', 'minimum_calls', 'scenario'], sort=False):
        base = {'marker': marker, 'minimum_calls': int(minimum), 'scenario': scenario,
                'outer_replicates': len(group), 'inner_resamples': inner}
        for alpha in (.05, .025):
            rejected = int((group.p_value <= alpha).sum())
            rate = rejected/len(group)
            low, high = wilson_interval(rejected, len(group))
            rejection_rows.append({**base, 'alpha': alpha, 'rejections': rejected,
                'rejection_rate': rate, 'mcse': math.sqrt(rate*(1-rate)/len(group)),
                'wilson_95_low': low, 'wilson_95_high': high,
                'nominal_rate_in_wilson_95': bool(low <= alpha <= high)})
        obs = designs[(designs.marker == marker)&(designs.minimum_calls == minimum)].iloc[0]
        mean = float(group.partial_r2.mean())
        null_rows.append({**base, 'observed_partial_r2': obs.partial_r2,
            'observed_pseudo_f': obs.pseudo_f, 'null_mean_partial_r2': mean,
            'null_mean_partial_r2_mcse': float(group.partial_r2.std(ddof=1)/np.sqrt(len(group))),
            'observed_minus_null_mean_partial_r2': float(obs.partial_r2-mean),
            'null_partial_r2_q025': float(group.partial_r2.quantile(.025)),
            'null_partial_r2_q975': float(group.partial_r2.quantile(.975)),
            'mean_inner_p_value': float(group.p_value.mean())})
    return pd.DataFrame(rejection_rows), pd.DataFrame(null_rows)


def plot_s2(summary: pd.DataFrame, outdir: Path) -> list[Path]:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = {'hc2_rademacher':'HC2 Rademacher', 'hc2_gaussian':'HC2 Gaussian',
             'multinomial':'Multinomial', 'dirichlet_multinomial':'Dirichlet–multinomial'}
    fig, axes = plt.subplots(2, 2, figsize=(10.7, 6.6), sharex=True, sharey=True)
    colors = ['#2E6F9E', '#418B75', '#A45A30', '#825B9A']
    selected = summary[summary.alpha == .05]
    maximum = max(.1, float(selected.wilson_95_high.max())*1.12)
    for ax, (marker, minimum), label in zip(axes.flat,
            [('mtDNA', 2), ('Y', 2), ('mtDNA', 3), ('Y', 3)], ['A', 'B', 'C', 'D']):
        current = selected[(selected.marker == marker)&(selected.minimum_calls == minimum)].set_index('scenario').loc[list(SCENARIOS)]
        rates = current.rejection_rate.to_numpy()
        errors = np.vstack([rates-current.wilson_95_low, current.wilson_95_high-rates])
        for idx in range(4):
            ax.errorbar(rates[idx], 3-idx, xerr=errors[:, idx, None], fmt='o', color=colors[idx], capsize=3, markersize=5)
        ax.axvline(.05, color='#333333', ls='--', lw=1.1, zorder=0)
        ax.set_yticks(range(4), [names[s] for s in reversed(SCENARIOS)])
        ax.set_ylim(-.55, 3.55)
        ax.set_xlim(0, maximum)
        ax.set_title(f'{label}   {marker}, ≥{minimum} calls per profile', loc='left', fontsize=11, pad=10)
        ax.spines[['top', 'right']].set_visible(False)
        ax.grid(axis='x', color='#DDDDDD', lw=.5)
        ax.tick_params(axis='both', labelsize=9)
    for ax in axes[1]:
        ax.set_xlabel('Rejection rate at nominal α = 0.05', fontsize=10)
    fig.suptitle('Fixed-design calibration of revised period models', fontsize=14, y=.995)
    fig.text(.5, .016, f'{int(summary.outer_replicates.iloc[0]):,} outer datasets × {int(summary.inner_resamples.iloc[0]):,} inner wild resamples per scenario; bars: Wilson 95% intervals.',
             ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .045, 1, .965), h_pad=2., w_pad=2.)
    paths = [outdir/'supplementary_figure_S2_revised_calibration.png',
             outdir/'supplementary_figure_S2_revised_calibration.pdf']
    fig.savefig(paths[0], dpi=300, facecolor='white')
    fig.savefig(paths[1], facecolor='white', metadata={'CreationDate': None})
    plt.close(fig)
    return paths


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profiles', type=Path, default=PROFILE_PATH)
    parser.add_argument('--reference', type=Path, default=REFERENCE_PATH)
    parser.add_argument('--outdir', type=Path, default=HERE/'calibration_results')
    parser.add_argument('--outer', type=int, default=1000)
    parser.add_argument('--inner', type=int, default=999)
    parser.add_argument('--seed', type=int, default=20260914)
    parser.add_argument('--batch-size', type=int, default=250)
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    if min(args.outer, args.inner, args.batch_size) < 1:
        parser.error('outer, inner and batch size must be positive')
    if not args.check_only and (args.outer, args.inner, args.seed) != (1000, 999, 20260914) and args.outdir.resolve() == (HERE/'calibration_results').resolve():
        parser.error('Non-prespecified runs require a separate output directory')
    args.outdir.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    start_time = datetime.now(timezone.utc).isoformat()
    plan = json.loads((HERE/'calibration_plan.json').read_text())
    for path, frozen_path in ((args.profiles, PROFILE_PATH), (args.reference, REFERENCE_PATH)):
        expected = plan['inputs'][str(frozen_path.relative_to(ROOT))]
        if sha256(path) != expected:
            raise ValueError(f'Input differs from the fixed calibration plan: {path}')
    profiles = pd.read_csv(args.profiles)
    references = pd.read_csv(args.reference)
    designs, design_rows = {}, []
    for marker in ('mtDNA', 'Y'):
        for minimum in (2, 3):
            subset = profiles[(profiles.marker == marker)&(profiles.minimum_calls == minimum)]
            design = FixedDesign.from_table(subset)
            reference = references[(references.marker == marker)&(references.minimum_calls == minimum)].iloc[0]
            row = parity_row(design, marker, minimum, reference)
            null = CountNull.estimate(design)
            row.update({'dirichlet_multinomial_rho_hat': null.rho, 'dirichlet_multinomial_kappa_hat': null.kappa})
            designs[(marker, minimum)] = (design, null)
            design_rows.append(row)
            print(f'parity_passed marker={marker} minimum={minimum} f={row["pseudo_f"]:.12f} p={row["raw_cluster_wild_p"]}', flush=True)
    design_table = pd.DataFrame(design_rows)
    if args.check_only:
        return
    design_table.to_csv(args.outdir/'calibration_fixed_design_summary.csv', index=False)
    rows = []
    for (marker, minimum), (design, count_null) in designs.items():
        for scenario in SCENARIOS:
            outer_rng = named_rng(args.seed, f'{marker}:min{minimum}:{scenario}:outer')
            seeds_rng = named_rng(args.seed, f'{marker}:min{minimum}:{scenario}:inner-seeds')
            for replicate in range(1, args.outer+1):
                simulated = simulate_response(scenario, design, count_null, outer_rng)
                inner_seed = int(seeds_rng.integers(0, np.iinfo(np.uint64).max, dtype=np.uint64))
                p, f, r2 = design.p_value(simulated, args.inner, np.random.default_rng(inner_seed), args.batch_size)
                rows.append({'marker': marker, 'minimum_calls': minimum, 'scenario': scenario,
                    'replicate': replicate, 'inner_seed': inner_seed, 'pseudo_f': f, 'partial_r2': r2, 'p_value': p})
            # Save completed scenarios to bound the cost of any interruption.
            pd.DataFrame(rows).to_csv(args.outdir/'calibration_replicates.csv', index=False)
            print(f'completed marker={marker} minimum={minimum} scenario={scenario} outer={args.outer} elapsed_seconds={time.perf_counter()-started:.1f}', flush=True)
    replicates = pd.DataFrame(rows)
    rejection, null_effect = summarize(replicates, design_table, args.inner)
    rejection.to_csv(args.outdir/'calibration_type1_error_summary.csv', index=False)
    null_effect.to_csv(args.outdir/'calibration_null_effect_summary.csv', index=False)
    figures = plot_s2(rejection, args.outdir)
    metadata = {'started_utc': start_time, 'finished_utc': datetime.now(timezone.utc).isoformat(),
        'seed': args.seed, 'outer_replicates_per_design_scenario': args.outer, 'inner_resamples': args.inner,
        'batch_size': args.batch_size, 'runtime_seconds': time.perf_counter()-started,
        'total_outer_replicates': len(replicates), 'p_value_resolution': 1/(args.inner+1),
        'python': sys.version, 'numpy': np.__version__, 'pandas': pd.__version__, 'platform': platform.platform(),
        'thread_environment': {v: os.environ.get(v) for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS')},
        'input_sha256': {(str(p.resolve().relative_to(ROOT)) if p.resolve().is_relative_to(ROOT) else str(p.resolve())): sha256(p) for p in (args.profiles, args.reference)},
        'code_sha256': sha256(Path(__file__)), 'plan_sha256': sha256(HERE/'calibration_plan.json'),
        'outputs_sha256': {p.name:sha256(p) for p in sorted(args.outdir.iterdir()) if p.suffix in ('.csv','.png','.pdf')},
        'scope': 'Conditional, observed fixed-design working-null calibration. Does not test threshold selection, power, joint Holm FWER, or all possible data-generating mechanisms.',
        'count_null_caveat': 'Country-only count probabilities, observed unequal profile sizes and a nonlinear Hellinger transform need not imply a country-only Hellinger mean. Count scenarios therefore also stress this mismatch.',
        'r2_interpretation': 'Observed minus simulated null mean is an untruncated model-specific descriptive diagnostic, not a proven unbiased population effect or omega squared.',
        'prespecified_settings_used': (args.outer, args.inner, args.seed) == (1000,999,20260914)}
    (args.outdir/'calibration_run_metadata.json').write_text(json.dumps(metadata, indent=2)+'\n')
    print(rejection[rejection.alpha==.05].to_string(index=False))
    print(f'runtime_seconds={metadata["runtime_seconds"]:.1f}', flush=True)

if __name__ == '__main__':
    main()
