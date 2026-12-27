"""Table S1: sensitivity refits (sensitivity_checks.R) compared with the main results."""
from pathlib import Path

import pandas as pd

OUT = Path("figures/output/sensitivity")
MAIN = Path("figures/output/per_feature_results.csv")
TERMS = ["age", "overall_type", "typeRaw Puerh", "typeRipe Puerh", "typeBlack", "typeOolong",
         "typeWhite", "solventMeOH", "ripe_vs_raw"]
# variant -> baseline
VARIANTS = {"varsolv": "main", "puerh_only": "main"}


def load(name):
    path = MAIN if name == "main" else OUT / f"per_feature_results_{name}.csv"
    return pd.read_csv(path) if path.exists() else None


def est(res, term):
    s = res[res["term"] == term]
    return dict(zip(s["Compound"], s["estimate"]))


def sig(res, term):
    s = res[(res["term"] == term) & (res["fdr_pvalue"] < 0.05)]
    return dict(zip(s["Compound"], s["estimate"]))


rows = []
for variant, base_name in VARIANTS.items():
    res, base = load(variant), load(base_name)
    if res is None or base is None:
        continue
    for term in TERMS:
        if not (res["term"] == term).any():
            continue  # no green comparisons
        if variant.startswith("puerh_only") and term == "overall_type":
            continue  # overall = ripe vs raw with 2 types
        a, b = sig(base, term), sig(res, term)
        tested = set(res.loc[res["term"] == term, "Compound"]) & set(a)
        both = set(a) & set(b)
        same_sign = sum(1 for c in both if term == "overall_type" or (a[c] > 0) == (b[c] > 0))
        e = est(res, term)
        flipped = (None if term == "overall_type"
                   else sum(1 for c in a if c in e and (a[c] > 0) != (e[c] > 0)))
        union = set(a) | set(b)
        rows.append({"variant": variant, "baseline": base_name, "term": term,
                     "baseline_n": len(a), "variant_n": len(b), "tested": len(tested),
                     "both": len(both), "same_sign": same_sign, "sign_changed": flipped,
                     "kept_pct": round(100 * same_sign / len(a), 1) if a else None,
                     "jaccard": round(len(both) / len(union), 3) if union else None})
tab = pd.DataFrame(rows)
tab["sign_changed"] = tab["sign_changed"].astype("Int64")
tab.to_csv(OUT / "sensitivity_summary.csv", index=False)
pd.set_option("display.width", 200)
print(tab.to_string(index=False))
