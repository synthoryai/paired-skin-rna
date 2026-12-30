# Paired skin RNA in psoriasis and atopic dermatitis

The psoriasis decrease alone could explain the NTRK2 contrast between diseases. Atopic dermatitis showed no clear increase, leaving the predicted reversal unresolved.

[Interactive article](https://synthoryai.github.io/paired-skin-rna/) · [Methods and decisions](METHODS.md) · [Full verification runs](https://github.com/synthoryai/paired-skin-rna/actions/workflows/verify.yml) · [CSV](docs/estimates.csv) · [JSON](docs/evidence.json)

## Study

After discovery in GSE121212, we tested GSE154200 using 46 adult AD and 88 adult psoriasis pairs. We subtracted the nonlesional value from the lesional value within each donor, then subtracted the psoriasis mean from the AD mean.

Of 88 psoriasis pairs, 80 had lower lesional NTRK2. The mean lesion difference was −0.968 log₂(CPM + 1). In 46 atopic dermatitis pairs it was +0.008 (99% CI −0.243 to +0.260). The between-disease difference was +0.976 (99% CI +0.662 to +1.290). The prediction required all three components. Both secondary interactions passed, ANKRD33B +1.829 and PGBD5 −1.883.

The psoriasis decrease alone can yield this interaction. Previous work reported the psoriasis directions for the secondary genes. The five intervals at 99% protect a family at 95%. They do not establish a cellular mechanism or priority.

## Reproduce

**Processed-data reproduction** · 134 donor pairs · 268 biopsies

The original holdout is reprocessed, including eligibility, same-batch and adjusted analyses. Discovery in GSE121212 and the earlier gene screen are outside this check.

The starting inputs are GSE154200 counts and MINiML metadata. [Manifest](inputs.json) · [Reference answers](expected.json) · [Study implementation](study.py)

Use 64-bit CPython 3.13.5. The example below uses Windows PowerShell.

```powershell
git clone https://github.com/synthoryai/paired-skin-rna.git
cd paired-skin-rna
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On Linux or macOS, use the same clone and directory, followed by

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt
.venv/bin/python reproduce.py
```

In an activated 3.13 environment the full command is `python reproduce.py`. Input transfer is 17.1 MB from public sources, plus the Python environment. Allow up to 2 GB of working disk space and 4 GB of available RAM as planning estimates. Runtime depends on download speed. Allow several minutes. No token or model API is required.

The command checks the inputs and calculates new results before reading out agreement. It compares keys, order, counts, categories and decisions exactly and uses absolute tolerance 1e-10 and relative tolerance 0 for floating-point estimates. It exits with a failure on drift. Field counts include metadata. They do not measure confidence in a biological conclusion.

Open `work/report/index.html` for your calculation and its CSV, JSON and verification receipt. Prior successful outputs are moved out of the current report on rerun. Downloaded files in `work/cache` are checked again before use. To run from empty storage use a new clone. The [published figure](https://synthoryai.github.io/paired-skin-rna/) reads only the reviewed reference data at build time.

## Test and inspect

Run `python -m unittest -v` for offline regression tests and `python build_page.py` to rebuild the published page. Check `git diff --exit-code -- docs`. GitHub Actions performs the full calculation on a fresh runner and stores only aggregate outputs. Open a successful run to download its reproduction artifact and see the exact source revision.

## Interpretation

Excluding pairs with either library below one million counts left 38 and 74 pairs. The atopic dermatitis mean changed to −0.023 and the interaction stayed positive at +0.962. This exploratory restriction illustrates the fragility of the proposed increase.

A new cohort with paired biopsies and cell-specific measurements could distinguish cell composition from within-cell changes.

Synthory conducted a secondary analysis with internal AI review. The numerical check does not validate the upstream research process or establish a clinical decision rule. Original investigators and data providers retain credit for the studies linked below. Follow each provider’s terms for access and reuse.

- [Tsoi et al. · RNA sequencing in atopic dermatitis and psoriasis](https://pubmed.ncbi.nlm.nih.gov/30641038/)
- [GSE121212 · Discovery cohort · paired skin biopsies](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121212)
- [Böhner et al. · inflammatory skin disease cohort](https://pubmed.ncbi.nlm.nih.gov/37119871/)
- [Wasserer et al. · IFNG-defined subgroups in atopic dermatitis](https://pubmed.ncbi.nlm.nih.gov/38892346/)
- [GSE154200 · Validation series · lesional and nonlesional skin](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154200)
- [Ennouri et al. · PGBD5 in Table 1, p. 5 and ANKRD33B in Table 2, p. 6](https://doi.org/10.2147/PTT.S580680)
