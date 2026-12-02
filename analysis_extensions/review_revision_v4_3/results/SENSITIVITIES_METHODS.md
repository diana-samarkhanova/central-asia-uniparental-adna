# Rebuilt-profile sensitivities, review revision v4.3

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
