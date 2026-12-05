# Y-Q subclade sensitivity

This comparison asks whether two sources use different names for the same Y lineage. For a reported terminal SNP, the script looks for an exact match in the AADR v66.p1 annotation and reads the ISOGG 12.03 label from that record. It retains the original assignment when the source reports no SNP or the match resolves only Q. Conflicting matches stop the run.

The main H2 and H3 comparisons use broad groups. The sensitivity analysis changes only the finer labels used to compare subclades.

- [Paired estimates](results/S5_Q_effects.csv) show the Y minus mtDNA difference in the frequency of subclades absent from the early AADR sample. Values are in percentage points. The file includes every B4–B8 estimate and other windows where the result changed.
- [Shared-sample estimates](results/S5_Q_joint_stem.csv) list changes in the more restrictive comparison that uses the same men for both markers and both hypotheses. Estimates and interval bounds here are proportions.

Run the [analysis](../README.md) with `--private-data-dir` to repeat the comparison. The local output `q/S5_Q_SNP_private.csv` contains individual identifiers and original labels. Keep it with the source data. The two aggregate files above omit individual records.
