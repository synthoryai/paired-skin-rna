# Paired bulk skin RNA in GSE154200

NTRK2 decreased in 80/88 psoriasis pairs. The mean change was −0.968 versus +0.008 in atopic dermatitis (AD), with AD's 99% interval spanning −0.243 to +0.260. The +0.976 interaction can arise from psoriasis alone. The predicted reversal remains inconclusive.

## Sample accounting

This Python analysis starts at processed [GSE154200](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154200) counts. It covers the original holdout for three predictions frozen internally after the [GSE121212](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121212) screen. It omits discovery, read processing and a new participant overlap assessment. The [source paper](https://www.mdpi.com/1422-0067/25/11/6158) describes 48 people with AD. The public metadata provide only 46 complete AD pairs under these rules.

* Verify the [MINiML archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154200/miniml/GSE154200_family.xml.tgz) and its sole XML member. The original archive SHA-256 was `b50ce114a2555010e21bf9477d593f8d9611418cc19f38d6f0d13bcc201ee9a2`. The repackaged archive in [inputs.json](inputs.json) has the same XML digest `f8aa3905bdcd10c49f3fdba3a1897805e9b4d47d5b71ce4ed93fc18d73920688`.
* Check 376 GSMs and titles, platform GPL20301, recorded no treatment, adult age, sex, batch, source, donor, diagnosis and distinct BioSample and SRA links. Pair within donor. Among 190 donors, exclude 52 with nummular eczema and four lesion-only records (two per eligible diagnosis). Retain 46 AD and 88 psoriasis (PSO) pairs.
* Join by exact title to the [count matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154200/suppl/GSE154200_countMat.txt.gz). Ignore 188 columns outside the roster and 108 ineligible biopsies within it. Sum nonnegative integer counts over 28,488 unique nontechnical rows per selected specimen. Exclude 27 ambiguous rows including date-like and duplicated labels. Use log₂(1 + counts per million retained counts).
* Require each exact gene symbol once and ≥1 CPM in ≥11 specimens in each disease and lesion stratum. All pass. Halt on failed coverage or sample checks. Fingerprints compare the roster, 268 library totals and three candidate counts per biopsy with the original records.

## Decision

Subtract nonlesion from lesion within person. Estimate each disease mean with a one-sample t interval and AD minus PSO with a Welch interval. [Results](expected.json) include 21 estimates and ordinary two-sided 95% intervals. Five components also have two-sided 99% intervals for nominal 95% Bonferroni family coverage.

| Prediction | Required 99% intervals and signs | Outcome |
|---|---|---|
| NTRK2, primary | Interaction above +0.50, AD above zero and PSO below zero | Inconclusive |
| ANKRD33B, secondary | Interaction above +0.50 and PSO point estimate negative | Supported |
| PGBD5, secondary | Interaction below −0.50 and PSO point estimate positive | Supported |

An interval must clear its entire boundary. A required interval wholly on the wrong side weakens the prediction. Support also requires the interaction sign to persist in 133 same-batch pairs and in a linear model restricted to six shared batches (33 AD and 87 PSO). Include an intercept, AD indicator, five batch indicators, age and recorded sex, with ordinary residual-based standard errors. NTRK2 additionally requires both disease signs in the same-batch subset. Other cases remain inconclusive. The margin has no clinical calibration.

A retrospective restriction to both libraries ≥1 million counts (38 AD, 74 PSO) shifted AD to −0.023 and retained a +0.962 NTRK2 interaction. This restriction does not alter the decision.

[Ennouri et al., Tables 1 and 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13055856/) list PGBD5 in the upregulated intersection for GSE34248, GSE41662 and GSE50790 and ANKRD33B in the downregulated GSE41662 set. Priority for the cross-disease interaction remains uncertain. Composition, site, severity and cell-specific changes could contribute. New site-matched pairs with lineage-resolved RNA and independent cell counts could distinguish these explanations.
