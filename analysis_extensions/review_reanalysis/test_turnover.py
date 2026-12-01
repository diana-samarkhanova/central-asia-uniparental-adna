"""Focused checks for the conditional randomization, rarefaction, and drift models."""
import itertools
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from neutral_continuity import advance, check_pair, future_profile
from site_turnover import agreement, expected_richness, holm, interpolate_coverage, turnover_test


class TestTurnover(unittest.TestCase):
    def test_richness_and_coverage_against_exhaustive_sampling(self):
        # Randomly order sites and draw one lineage independently within each site.
        prob = np.array([[1.,0.],[.25,.75],[0.,1.],[.75,.25]])
        rich,coverage=expected_richness(prob)
        expected=np.zeros(5)
        hit=np.zeros(4)
        for order in itertools.permutations(range(4)):
            for calls in itertools.product(range(2),repeat=4):
                wt=np.prod(prob[list(order),calls])/24
                seen=set()
                for i,cat in enumerate(calls):
                    hit[i]+=wt*(cat in seen)
                    seen.add(cat)
                    expected[i+1]+=wt*len(seen)
        np.testing.assert_allclose(rich,expected)
        np.testing.assert_allclose(coverage,hit)
        self.assertTrue(np.isnan(interpolate_coverage(rich,coverage,1.0)[0]))
        m,s,status=interpolate_coverage(rich,coverage,(coverage[1]+coverage[2])/2)
        self.assertAlmostEqual(m,1.5); self.assertAlmostEqual(s,(rich[1]+rich[2])/2)
        self.assertEqual(status,"interpolated")

    def test_exact_position_multiplicity_and_no_overlap(self):
        row=pd.DataFrame({"country":["K"]*4,"period":["B1","B1","B2","B2"],
                          "site_key":["s"]*4,"lineage":["a","a","b","b"]})
        rng=np.random.default_rng(7)
        out=turnover_test(row,"B1","B2",["a","b"],"repeated_sites",99,rng)
        self.assertEqual(out["method"],"exact")
        self.assertEqual(out["reference_draws"],6)
        self.assertAlmostEqual(out["statistic_tv"],1)
        self.assertAlmostEqual(out["p"],2/6)
        row.loc[row.period=="B2","site_key"]="other"
        out=turnover_test(row,"B1","B2",["a","b"],"repeated_sites",99,rng)
        self.assertTrue(np.isnan(out["p"]))

    def test_holm_counts_all_prespecified_slots(self):
        np.testing.assert_allclose(holm([.01,np.nan,.04,.5]),[.04,np.nan,.12,1],equal_nan=True)

    def test_pair_matching_probability(self):
        q,b=agreement(np.array([[2,0],[0,2]]))
        self.assertEqual(q,1); self.assertEqual(b,0)
        q,b=agreement(np.array([[1,1],[1,1]]))
        self.assertEqual(q,0); self.assertEqual(b,.5)

    def test_neutral_sampling_expectation_and_drift_variance(self):
        rng=np.random.default_rng(14)
        p=np.repeat([[.3,.7]],20000,axis=0)
        no_drift=advance(p,None,4,rng)
        np.testing.assert_equal(no_drift,p)
        drift=advance(p,40,4,rng)
        self.assertAlmostEqual(drift[:,0].mean(),.3,delta=.004)
        self.assertAlmostEqual(drift[:,0].var(),.3*.7*(1-(1-1/40)**4),delta=.0015)
        monomorphic=np.repeat([[1.,0]],100,axis=0)
        np.testing.assert_equal(future_profile(monomorphic,[1,2,3],rng),monomorphic)

    def test_support_restriction_explicit_and_unchanged_benchmark(self):
        rows=pd.DataFrame({"country":["a","a","a","a","b","b"],"period":["B1","B1","B2","B2","B1","B2"],
                           "site_key":["s1","s2","s3","s4","s5","s6"],"lineage":["r","r","r","r","q","r"],
                           "date_bp":[2900,2900,2500,2500,3100,2400]})
        out,support=check_pair(rows,["r","q"],"B1","B2",28,12,np.random.default_rng(8),"Y")
        d=pd.DataFrame(out)
        self.assertEqual(len(d),16)
        self.assertEqual(len(support),2)
        np.testing.assert_allclose(d.loc[d.support_rule=="all_shared_countries","tv_observed"],.5)
        sub=d[d.support_rule=="two_sites_in_each_period"]
        self.assertTrue((sub.countries_shared=="a").all()); self.assertTrue((sub.tv_observed==0).all())

    def test_archived_estimates_and_paired_design(self):
        base=Path(__file__).resolve().parents[2]
        new=base/"results/review-reanalysis/turnover"
        t=pd.read_csv(new/"adjacent_nulls.csv")
        a=pd.read_csv(base/"results/aadr-v66p1_2026-07-25/tables/turnover_site_bootstrap_summary.csv")
        a["early"]=a.transition.str.slice(0,2)
        joined=t[(t.subset=="all_calls")&(t.design=="country_sampling_only")].merge(a,on=["marker","early"])
        self.assertEqual(len(joined),14)
        np.testing.assert_allclose(joined.statistic_tv,joined.estimate,atol=1e-9)
        pairs=pd.read_csv(new/"site_structure_strata.csv")
        matched=pairs[pairs.subset=="paired_males"].pivot(index=["country","period"],columns="marker",values="calls")
        self.assertTrue((matched.mtDNA==matched.Y).all())


if __name__=="__main__":
    unittest.main()
