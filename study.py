"""GSE154200 holdout. One lesion minus nonlesion difference per adult donor."""
from collections import Counter, defaultdict
import gzip
import hashlib
import json
import re
import tarfile
from xml.etree import ElementTree as ET

import numpy as np
from scipy.stats import t

GENES = ("NTRK2", "ANKRD33B", "PGBD5")
DIAGNOSES = {"Atopic eczema": "AD", "psoriasis": "PSO"}
ROLES = ("lesional skin", "non-lesional skin")
DATE = re.compile(r"(?:[1-9]|[12]\d|3[01])-(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)", re.I)
TECHNICAL = {"N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"}

def require(ok, message):
    if not ok:
        raise ValueError(message)


def fingerprint(rows, expected):
    payload = json.dumps(sorted(rows), separators=(",", ":")).encode()
    require(hashlib.sha256(payload).hexdigest() == expected,
            "Reconstructed records differ from the frozen study")


def roster(path):
    with tarfile.open(path, "r:gz") as archive:
        member, = archive.getmembers()
        require(member.isfile() and member.name == "GSE154200_family.xml", "Unexpected MINiML member")
        raw = archive.extractfile(member).read()
    require(hashlib.sha256(raw).hexdigest() ==
            "f8aa3905bdcd10c49f3fdba3a1897805e9b4d47d5b71ce4ed93fc18d73920688", "Changed study XML")
    people, rows, identifiers = defaultdict(dict), [], set()
    for sample in ET.fromstring(raw).findall("./{*}Sample"):
        gsm, title = sample.get("iid"), sample.findtext("./{*}Title").strip()
        role = sample.findtext(".//{*}Source").strip()
        tags = sample.findall(".//{*}Characteristics")
        attrs = {e.get("tag"): e.text.strip() for e in tags}
        donor, dx = attrs["patient id"], attrs["diagnosis"]
        age, sex, batch = attrs["age"], attrs["gender"].lower(), attrs["batch id"]
        require(len(attrs) == len(tags) == 5 and float(age) >= 18 and sex in ("male", "female")
                and role in ROLES and role not in people[donor] and batch.isdigit()
                and sample.find("./{*}Platform-Ref").get("ref") == "GPL20301"
                and sample.findtext(".//{*}Organism").strip() == "Homo sapiens"
                and sample.findtext(".//{*}Treatment-Protocol").strip().lower() == "no treatment",
                "Unexpected or duplicate biopsy")
        ids = re.findall(r"(?:SAMN|SRX)\d+", " ".join(e.get("target") for e in sample.findall("./{*}Relation")))
        require(len(set(ids)) == 2 and identifiers.isdisjoint(ids), "Repeated sample link")
        identifiers.update(ids)
        people[donor][role] = (dx, age, sex, title, batch)
        rows.append([gsm, title, donor, dx, str(float(age)), sex, role, batch])
    titles = {r[1] for r in rows}
    require(len(rows) == len(titles) == len({r[0] for r in rows}) == 376, "Ambiguous sample map")
    fingerprint(rows, "5a640bc43e1bfc1f5e2c1248949d76fdae7e09e96019e87c80dbd6e82ffa478c")
    pairs, reasons = [], Counter()
    for donor, records in sorted(people.items()):
        lesion = records[ROLES[0]]
        dx, age, sex, title, batch = lesion
        if len(records) == 1:
            status = "unpaired"
        else:
            other = records[ROLES[1]]
            require(lesion[:3] == other[:3], "Conflicting donor metadata")
            status = "different diagnosis"
            if dx in DIAGNOSES:
                status = "eligible pair"
                pairs.append((title, other[3], DIAGNOSES[dx], batch, other[4], float(age), sex))
        reasons[dx + ": " + status] += 1
    require(Counter(p[2] for p in pairs) == {"AD": 46, "PSO": 88}, "Wrong eligible cohort")
    return titles, pairs, dict(biopsies=len(rows), donors=len(people), selected_biopsies=2*len(pairs),
                               disposition=dict(reasons))


def keep(key, frequency):
    return (frequency == 1 and bool(key) and not DATE.fullmatch(key)
            and not key.startswith("__") and key not in TECHNICAL)


def count_matrix(path, titles, pairs, info, progress):
    with gzip.open(path, "rt", encoding="utf-8-sig") as f:
        first, *columns = next(f).rstrip("\r\n").split("\t")
        require(first == "" and len(columns) == len(set(columns)) == 564
                and titles.issubset(columns), "Matrix title mismatch")
        freq = Counter(line.partition("\t")[0] for line in f)
    keys = {k for k, n in freq.items() if keep(k, n)}
    require(len(keys) == 28488 and set(GENES) <= keys, "Gene mapping failed")
    info.update(matrix_samples=len(columns), unlisted_samples=len(columns)-len(titles),
                retained_rows=len(keys), excluded_rows=freq.total()-len(keys))
    selected = [title for pair in pairs for title in pair[:2]]
    require(len(set(selected)) == 268, "Repeated specimen")
    idx = [columns.index(title)+1 for title in selected]
    depth, counts = np.zeros(len(idx), dtype=np.int64), {}
    with gzip.open(path, "rt", encoding="utf-8-sig") as f:
        next(f)
        for i, line in enumerate(f, 1):
            row = line.rstrip("\r\n").split("\t")
            require(len(row) == len(columns)+1, "Ragged count matrix")
            if row[0] in keys:
                x = np.asarray([row[j] for j in idx], dtype=np.int64)
                require((x >= 0).all(), "Negative gene count")
                depth += x
                if row[0] in GENES:
                    counts[row[0]] = x
            if i % 4000 == 0:
                progress(.15 + .55*i/freq.total(), f"Counted {i:,} of {freq.total():,} rows")
    require((depth > 0).all(), "Empty library")
    fingerprint([[title, int(depth[i]), *[int(counts[g][i]) for g in GENES]]
                 for i, title in enumerate(selected)],
                "573b84c3411763f1be2b774c32351caf9e7215e82db47060345f5a1a87ace3a5")
    return depth.reshape(-1, 2), {g: (1e6*x/depth).reshape(-1, 2) for g, x in counts.items()}


def effect(point, se, df, ad, pso, family=False):
    result = dict(AD_pairs=ad, PSO_pairs=pso, estimate=float(point))
    for percent in ([95, 99] if family else [95]):
        radius = t.ppf(.5 + percent/200, df) * se
        result[f"CI{percent}"] = [float(point-radius), float(point+radius)]
    return result


def compare(a, b, primary, ntrk):
    va, vb = a.var(ddof=1)/len(a), b.var(ddof=1)/len(b)
    df = (va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1))
    results = {}
    for name, x, var, na, nb in [("AD change", a, va, len(a), 0), ("PSO change", b, vb, 0, len(b))]:
        summary = effect(x.mean(), np.sqrt(var), len(x)-1, na, nb, primary and ntrk)
        if primary:
            summary.update(negative=int((x < 0).sum()), positive=int((x > 0).sum()), zero=int((x == 0).sum()))
        results[name] = summary
    results["AD minus PSO"] = effect(a.mean()-b.mean(), np.sqrt(va+vb), df, len(a), len(b), primary)
    return results


def decision(gene, main, same, adjusted):
    low, high = main["AD minus PSO"]["CI99"]
    pso = main["PSO change"]["estimate"]
    sign = -1 if gene == "PGBD5" else 1
    robust = same["AD minus PSO"]["estimate"]*sign > 0 and adjusted["estimate"]*sign > 0
    if gene == "NTRK2":
        ad_ci, pso_ci = main["AD change"]["CI99"], main["PSO change"]["CI99"]
        passed = low > .5 and ad_ci[0] > 0 and pso_ci[1] < 0
        weakened = high < .5 or ad_ci[1] < 0 or pso_ci[0] > 0
        robust = robust and same["AD change"]["estimate"] > 0 > same["PSO change"]["estimate"]
    elif gene == "ANKRD33B":
        passed, weakened = low > .5 and pso < 0, high < .5
    else:
        passed, weakened = high < -.5 and pso > 0, low > -.5
    verdict = "Supported" if passed and robust else "Weakened" if weakened else "Inconclusive"
    return dict(primary_criteria_pass=passed, sensitivity_signs_pass=robust, decision=verdict)


def run(files, progress):
    titles, pairs, info = roster(files["GSE154200_family.xml.tgz"])
    progress(.1, "Linked 376 biopsies and selected 134 donor pairs")
    depth, measurements = count_matrix(files["GSE154200_countMat.txt.gz"], titles, pairs, info, progress)
    ad = np.array([r[2] == "AD" for r in pairs])
    same = np.array([r[3] == r[4] for r in pairs])
    common = sorted(set(r[3] for r in pairs if r[2] == "AD" and r[3] == r[4]) &
                    set(r[3] for r in pairs if r[2] == "PSO" and r[3] == r[4]))
    shared = same & np.array([r[3] in common for r in pairs])
    design = np.array([[1, r[2] == "AD", *[r[3] == batch for batch in common[1:]],
                        r[5], r[6] == "male"] for r in pairs])[shared]
    require(design.shape == (120, 9) and np.linalg.matrix_rank(design) == 9
            and same.sum() == 133 and ad[shared].sum() == 33, "Changed batch design")
    progress(.75, "Verified all 268 library totals and the shared-batch design")
    deep = depth.min(axis=1) >= 1_000_000
    extra = {"AD": {"pairs": int((deep & ad).sum())}, "PSO": {"pairs": int((deep & ~ad).sum())},
             "interaction": {}}
    results = {}
    for i, gene in enumerate(GENES, 1):
        x = measurements[gene]
        counts = {group+"_"+role: int((x[mask, j] >= 1).sum())
                  for group, mask in (("AD", ad), ("PSO", ~ad))
                  for j, role in enumerate(("lesion", "nonlesion"))}
        require(min(counts.values()) >= 11, "Blocked by coverage criterion")
        delta = np.log2(x[:, 0]+1) - np.log2(x[:, 1]+1)
        ntrk = gene == "NTRK2"
        main = compare(delta[ad], delta[~ad], True, ntrk)
        matched = compare(delta[same & ad], delta[same & ~ad], False, ntrk)
        beta, rss, rank, _ = np.linalg.lstsq(design, delta[shared], rcond=None)
        df = len(design)-rank
        se = np.sqrt(rss[0]/df * np.linalg.inv(design.T @ design)[1, 1])
        adj = effect(beta[1], se, df, int(ad[shared].sum()), int((~ad[shared]).sum()))
        results[gene] = dict(priority="primary" if ntrk else "secondary", at_least_one_CPM=counts,
                             effects={"primary": main, "same-batch": matched,
                                      "shared-batch adjusted": {"AD minus PSO": adj}},
                             **decision(gene, main, matched, adj))
        extra["AD"][gene] = float(delta[deep & ad].mean())
        extra["PSO"][gene] = float(delta[deep & ~ad].mean())
        extra["interaction"][gene] = extra["AD"][gene] - extra["PSO"][gene]
        progress(.75+.25*i/3, f"Fitted paired changes and checked sensitivity for {gene}")
    return dict(unit="log2(CPM + 1)", roster=info, genes=results, exploratory_minimum_one_million_counts=extra)
