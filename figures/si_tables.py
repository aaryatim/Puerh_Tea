"""Tables S1-S4 and Data S1, written to figures/output/tables."""
import csv
import io
import math
import sys
import urllib.parse
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from puerh_data import compound_lookup  # noqa: E402
from puerh_data import GNPS_STATS_CSV, REPO, RESULTS_CSV, feature_key  # noqa: E402

OUT_ROOT = REPO / "figures" / "output"
SENS = OUT_ROOT / "sensitivity"
OUT = OUT_ROOT / "tables"
SESSION = REPO / "molecular_networks" / "agenet.cys"
ALPHA = 0.05

TERM_LABELS = {
    "age": "Age (per year)",
    "overall_type": "Tea type (F test)",
    "typeRaw Puerh": "Raw pu-erh vs green tea",
    "typeRipe Puerh": "Ripe pu-erh vs green tea",
    "typeBlack": "Black vs green tea",
    "typeOolong": "Oolong vs green tea",
    "typeWhite": "White vs green tea",
    "solventMeOH": "Methanol vs water",
    "ripe_vs_raw": "Ripe vs raw pu-erh",
}


def n_pct(n, d):
    return f"{n:,} ({100 * n / d:.1f})"


# Table S1
def table_sensitivity():
    s = pd.read_csv(SENS / "sensitivity_summary.csv")
    main = pd.read_csv(RESULTS_CSV)
    rows = []
    for term, label in TERM_LABELS.items():
        base = int((main.loc[main["term"] == term, "fdr_pvalue"] < ALPHA).sum())
        row = {"Term": label, "Main analysis": f"{base:,}"}
        for v, tag in [("varsolv", "Separate solvent variances"), ("puerh_only", "Pu-erh teas only")]:
            r = s[(s["variant"] == v) & (s["term"] == term)]
            if r.empty:
                row.update({f"{tag}: significant": "—", f"{tag}: kept (%)": "—",
                            f"{tag}: sign changes": "—"})
                continue
            r = r.iloc[0]
            assert int(r["baseline_n"]) == base
            sc = int(r["sign_changed"]) if pd.notna(r["sign_changed"]) else None
            both_opp = int(r["both"] - r["same_sign"])
            row[f"{tag}: significant"] = f"{int(r['variant_n']):,}"
            row[f"{tag}: kept (%)"] = n_pct(int(r["same_sign"]), base)
            row[f"{tag}: sign changes"] = ("n/a" if sc is None else
                                           f"{sc} ({both_opp} significant)" if both_opp else str(sc))
            row[f"{tag}: not tested"] = int(base - r["tested"])
        rows.append(row)
    t = pd.DataFrame(rows)
    notes = {
        "untested": {tag: {r["Term"]: r.get(f"{tag}: not tested") for _, r in t.iterrows()
                           if pd.notna(r.get(f"{tag}: not tested")) and r.get(f"{tag}: not tested")}
                     for tag in ["Separate solvent variances", "Pu-erh teas only"]},
    }
    t = t[[c for c in t.columns if not c.endswith("not tested")]]
    return t, notes


# Table S3
def table_diagnostics():
    res = pd.read_csv(RESULTS_CSV)
    feats = res.drop_duplicates("Compound").set_index("Compound")
    scr = pd.read_csv(SENS / "per_feature_screen_and_gvif.csv").set_index("Compound").loc[feats.index]
    bp = pd.read_csv(OUT_ROOT / "bp_per_feature.csv").set_index("Compound")
    n = len(feats)
    q = lambda x, p: np.nanpercentile(x, p)  # noqa: E731
    rm = scr["n_before"] - scr["n_after"]
    dft = res.loc[res["term"] == "overall_type", "df"]
    icc = feats["icc"] * 100
    ref = feats["ref_type"].value_counts()
    rows = [
        ("Features modeled", f"{n:,}"),
        ("Extracts per feature in the final fit (n_obs)",
         f"median {feats['n_obs'].median():.0f} (IQR {q(feats['n_obs'], 25):.0f}–{q(feats['n_obs'], 75):.0f}; "
         f"range {feats['n_obs'].min()}–{feats['n_obs'].max()})"),
        ("Teas per feature in the final fit",
         f"median {feats['n_teas'].median():.0f} (IQR {q(feats['n_teas'], 25):.0f}–{q(feats['n_teas'], 75):.0f})"),
        ("Extracts removed by the influence screen (Cook’s distance ≥ 4/n)",
         f"{rm.sum():,} of {scr['n_before'].sum():,} ({100 * rm.sum() / scr['n_before'].sum():.1f}%); "
         f"median {rm.median():.0f} per feature (IQR {q(rm, 25):.0f}–{q(rm, 75):.0f})"),
        ("Denominator degrees of freedom of the tea-type F test (between teas)",
         f"median {dft.median():.0f} (IQR {q(dft, 25):.0f}–{q(dft, 75):.0f}; range {dft.min():.0f}–{dft.max():.0f})"),
        ("Share of residual variance between teas (random intercept)",
         f"median {np.nanmedian(icc):.0f}% (IQR {q(icc, 25):.0f}–{q(icc, 75):.0f}%)"),
        ("Studentized Breusch–Pagan test, per-feature OLS fit after the screen",
         f"p < 0.05: {(bp['bp_p'] < 0.05).sum():,} of {len(bp):,} ({100 * (bp['bp_p'] < 0.05).mean():.1f}%); "
         f"BH q < 0.05: {(bp['bp_q'] < 0.05).sum()} ({100 * (bp['bp_q'] < 0.05).mean():.1f}%)"),
    ]
    for c, lab in [("gvif_age", "age"), ("gvif_type", "tea type"), ("gvif_solvent", "solvent")]:
        x = scr[c]
        rows.append((f"GVIF^(1/(2Df)), {lab}",
                     f"median {x.median():.2f}; 95th percentile {q(x, 95):.2f}; maximum {x.max():.2f}"))
    rows += [
        ("Features without green tea observations after the screen (tea-type coefficients vs green tea not reported)",
         f"{n - ref.get('Green', 0)} (reference level black tea {ref.get('Black', 0)}, raw pu-erh {ref.get('Raw Puerh', 0)}, "
         f"oolong {ref.get('Oolong', 0)})"),
        ("Features with both pu-erh types after the screen (ripe–raw contrast tested)",
         f"{(res['term'] == 'ripe_vs_raw').sum():,}"),
    ]
    assert len(bp) == n
    return pd.DataFrame(rows, columns=["Quantity", "Value"])


# Table S2
def table_annotations():
    ap = pd.read_csv(OUT_ROOT / "appendix1_annotations.csv")
    ap = ap[ap["mass_check"] == "pass"]

    def name(n):
        n = str(n).strip().strip('"').strip()
        return n.split("|")[0].strip() if "|" in n else n

    def num(x):
        return ("%s" % x).rstrip("0").rstrip(".") if isinstance(x, float) else str(x)

    rows = []
    for _, r in ap.iterrows():
        sv = "" if pd.isna(r["Significant_Variables"]) else str(r["Significant_Variables"]).strip()
        tok = {"higher in ripe": "Ripe>Raw", "higher in raw": "Ripe<Raw"}.get(r["ripe_vs_raw"])
        if tok:
            sv = (sv + " " + tok).strip()
        rows.append({"Compound": r["Compound"], "m/z": num(r["m/z"]), "tR": num(r["tR"]),
                     "library_compound_name": name(r["library_compound_name"]), "Significant_Variables": sv})
    return pd.DataFrame(rows)


# Table S4: (name, feature, figures)
NAMED = [
    ("Theaflavin monogallate", "5.475_717.14465", "text"),
    ("Theaflavin digallate", "5.5_869.15479", "7"),
    ("Epigallocatechin gallate", "3.96_459.09207", "3, 4, 7"),
    ("Kaempferol-3-O-glucoside", "4.745_449.10745", "3, 4"),
    ("Puerins I-IV", "4.823_402.15393", "3, 4"),
    ("Ellagic acid", "3.54_303.01294", "3, 4"),
    ("Quercetin", "5.712_303.04965", "3, 4"),
    ("Kaempferol", "6.233_287.05426", "3, 4"),
    ("Myricetin", "5.094_319.04471", "3, 4"),
    ("Riboflavin", "3.861_377.14484", "3, 4"),
    ("Teadenol A", "4.73_277.0701", "3, 4"),
    ("Puerins I-IV", "4.255_402.15436", "6, 8"),
    ("Puerins V-VIII", "3.334_418.14902", "6, 8"),
    ("Puerins V-VIII gallate", "4.447_570.16077", "6, 8"),
    ("Isovitexin", "4.188_433.11264", "6, 7"),
    ("Vitexin-4''-O-glucoside", "4.191_595.16571", "6, 7"),
    ("Genistein-3''-O-pentosyl-8-C-glucoside", "4.599_565.15497", "6, 7"),
    ("Apigenin 6,8-di-C-pentoside", "4.462_535.14441", "6"),
    ("Corymboside", "4.03_565.15485", "6"),
    ("Aurantiamide", "6.821_403.2009", "7"),
    ("Aurantiamide acetate", "7.305_467.194", "7"),
    ("N-Benzoyl-L-phenylalaninol", "6.056_256.13293", "7"),
    ("Epicatechin gallate", "4.499_443.09702", "7"),
    ("Catechin", "3.042_291.08575", "7"),
    ("Epicatechin", "3.276_291.0856", "7"),
    ("Afzelechin", "4.893_275.09082", "7"),
    ("Tiliroside", "5.556_595.14447", "7"),
    ("Kaempferol 3-O-(4-O-p-coumaroyl)robinobioside-7-O-rhamnoside", "5.467_887.25964", "7"),
    ("Kaempferol 3-O-neohesperidoside-7-O-(2-O-p-coumaroyl)glucoside", "5.361_903.25562", "7"),
    ("LPC 18:3", "6.799_518.3241", "6"),
    ("LPC 18:1;O3", "5.549_570.34033", "6, 8"),
    ("Azelaoyl-LPC", "4.084_428.20364", "8"),
    ("Fuzhuanin A", "3.249_321.06003", "8"),
]
NAMED_TERMS = [("typeRaw Puerh", "Raw pu-erh vs green tea"), ("typeRipe Puerh", "Ripe pu-erh vs green tea"),
               ("typeBlack", "Black vs green tea"), ("ripe_vs_raw", "Ripe vs raw pu-erh"), ("age", "Age (per year)")]
SUPD = str.maketrans("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079")


def sig2(x):
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    v = round(x, -e + 1)
    e = math.floor(math.log10(abs(v)))     # 0.9999 -> 1.0, not 1.00
    v = round(v, -e + 1)
    if e >= 1:
        return f"{int(round(v)):,}"
    return f"{v:.{max(0, -e + 1)}f}"


def qfmt(q):
    if q >= 0.1:
        return f"q = {q:.2f}" if q < 0.995 else "q = 1.0"
    if q >= 0.01:
        return f"q = {q:.2g}"
    m, e = f"{q:.1e}".split("e")
    return f"q = {m} \u00d7 10{str(int(e)).translate(SUPD)}"


def table_named(res):
    rows = []
    for name, fid, figs in NAMED:
        sub = res[res["Compound"] == fid]
        assert len(sub), fid
        row = {"Compound": name, "Figures": figs, "Feature": fid}
        for t, lab in NAMED_TERMS:
            s = sub[sub["term"] == t]
            if not len(s):
                row[lab] = "n.e."
                continue
            s = s.iloc[0]
            if t == "age":      # two decimals for age
                fold, ci = f"{s.fold_est:.2f}", f"({s.fold_ci_low:.2f}\u2013{s.fold_ci_high:.2f})"
            else:
                fold, ci = sig2(s.fold_est), f"({sig2(s.fold_ci_low)}\u2013{sig2(s.fold_ci_high)})"
            row[lab] = f"{fold} {ci}; {qfmt(s.fdr_pvalue)}"
        rows.append(row)
    t = pd.DataFrame(rows)
    assert t["Feature"].is_unique
    return t


# Data S1
def feature_annotations():
    z = zipfile.ZipFile(SESSION)
    n = [x for x in z.namelist() if "SHARED_ATTRS-org.cytoscape.model.CyNode" in urllib.parse.unquote(x)][0]
    rows = list(csv.reader(io.StringIO(z.read(n).decode("utf8"))))
    tab = pd.DataFrame(rows[4:], columns=rows[1])
    tab["k"] = pd.to_numeric(tab["shared name"], errors="coerce")
    lib = tab.dropna(subset=["k"]).drop_duplicates("k").set_index("k")["library_compound_name"]
    st = pd.read_csv(GNPS_STATS_CSV, skiprows=4, low_memory=False)
    compound_of = compound_lookup()
    out = {}
    for k, rt, mz in st[["Alignment ID", "Average Rt(min)", "Average Mz"]].itertuples(index=False):
        f = compound_of.get(feature_key(rt, mz))
        if f is not None:
            out[f] = (int(k), lib.get(k, ""))
    return out


def data_xlsx(res, path):
    ann = feature_annotations()
    res = res.copy()
    res.insert(1, "mz", res["Compound"].str.split("_").str[1].astype(float))
    res.insert(2, "rt_min", res["Compound"].str.split("_").str[0].astype(float))
    res.insert(3, "network_node", res["Compound"].map(lambda f: ann.get(f, (None, ""))[0]))
    res.insert(4, "gnps_library_annotation", res["Compound"].map(lambda f: ann.get(f, (None, ""))[1]))
    res = res.rename(columns={"Compound": "feature", "fdr_pvalue": "q_BH"})
    rr = res[res["term"] == "ripe_vs_raw"].sort_values("q_BH")

    wide = None
    for v, tag in [("main", "main"), ("puerh_only", "puerh_only"), ("varsolv", "varsolv")]:
        r = pd.read_csv(RESULTS_CSV if v == "main" else SENS / f"per_feature_results_{v}.csv")
        r = r[r["term"].isin(["age", "ripe_vs_raw", "solventMeOH"])]
        p = r.pivot(index="Compound", columns="term", values=["estimate", "fdr_pvalue"])
        p.columns = [f"{t}_{'q' if m == 'fdr_pvalue' else 'estimate'}_{tag}" for m, t in p.columns]
        wide = p if wide is None else wide.join(p, how="outer")
    wide = wide[sorted(wide.columns, key=lambda c: (c.split("_")[0] if not c.startswith("ripe") else "ripe",
                                                     ["main", "puerh_only", "varsolv"].index(c.rsplit("_", 1)[1]
                                                                                             if not c.endswith("only")
                                                                                             else "puerh_only")))]
    wide = wide.reset_index().rename(columns={"Compound": "feature"})

    readme = pd.DataFrame({"Item": [
        "Contents", "Model", "Influence screen", "Terms", "ripe_vs_raw", "overall_type", "ref_type",
        "n_obs, n_teas, icc", "q_BH", "ci_low_link, ci_high_link", "fold_est, fold_ci_low, fold_ci_high",
        "Missing type rows", "Sheet ripe_vs_raw", "Sheet refits", "network_node, gnps_library_annotation"],
        "Description": [
        "Per-feature results of the mixed models (main analysis) for every feature and term; the ripe-raw contrast; "
        "and the age, solvent and ripe-raw estimates in the two sensitivity refits.",
        "log(abundance) ~ age + type + solvent + (1 | tea), nlme::lme (REML), fitted to the extracts in which the "
        "feature was detected; reference levels green tea and water; age = 2025 - production year. Red tea is "
        "grouped with black tea and Yan Cha with oolong.",
        "Before the fit, extracts with Cook's distance >= 4/n in an OLS fit of the same fixed effects were removed.",
        "(Intercept), age (per year), type<level> (difference from green tea), solventMeOH (methanol minus water), "
        "and two derived tests: ripe_vs_raw and overall_type. Estimates are on the natural-log scale.",
        "Ripe minus raw pu-erh from the same fit (L'b, SE = sqrt(L'VL), tea-level df); positive = higher in ripe.",
        "F test of all tea-type terms together (anova, type = marginal); statistic = F, df = denominator df; "
        "no estimate.",
        "Reference tea type of the fit (Green unless the feature had no green tea observations after the screen).",
        "Extracts and teas in the final fit; icc = share of the residual variance between teas.",
        "Benjamini-Hochberg-adjusted p-value across features, separately for each term.",
        "Wald 95% confidence interval on the natural-log scale (t quantile with the model df).",
        "exp() of the estimate and of its confidence limits: fold change.",
        "Tea-type coefficients (type<level>) are given only for fits with green tea as the reference level.",
        "The ripe_vs_raw rows, sorted by q_BH.",
        "estimate and q_BH of age, solventMeOH and ripe_vs_raw in the main fit (main), with raw and ripe pu-erh teas "
        "only (puerh_only) and with separate residual variances for water and methanol (varsolv). Both refits keep "
        "the influence screen.",
        "Molecular network node (GNPS cluster index = MS-DIAL alignment ID) and its GNPS spectral library annotation, "
        "if any (putative, MSI level 2 at best; see the MS/MS evidence in the SI)."]})
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        res.to_excel(xw, sheet_name="all_terms", index=False)
        rr.to_excel(xw, sheet_name="ripe_vs_raw", index=False)
        wide.to_excel(xw, sheet_name="refits", index=False)
        for name, ws in xw.sheets.items():
            ws.freeze_panes = "B2"
            ws.auto_filter.ref = ws.dimensions
            for col in ws.columns:
                width = min(60, max(len(str(c.value)) if c.value is not None else 0 for c in col[:200]) + 2)
                ws.column_dimensions[col[0].column_letter].width = width
            if name == "README":
                ws.column_dimensions["B"].width = 120
    return len(res), len(rr), len(wide)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = pd.read_csv(RESULTS_CSV)

    sens, sens_notes = table_sensitivity()
    ann = table_annotations()
    diag = table_diagnostics()
    named = table_named(res)
    for t, name in [(sens, "tableS1_sensitivity"), (ann, "tableS2_annotations"),
                    (diag, "tableS3_model_diagnostics"), (named, "tableS4_named_compounds")]:
        t.to_csv(OUT / f"{name}.csv", index=False, encoding="utf-8-sig")
    n_all, n_rr, n_wide = data_xlsx(res, OUT / "DataS1_per_feature_results.xlsx")

    ut = sens_notes["untested"]
    untested = "; ".join(f"{tag.lower()}: {', '.join(f'{k[0].lower() + k[1:]} {int(v)}' for k, v in d.items())}"
                         for tag, d in ut.items() if d)
    print(sens.to_string(index=False))
    print("untested:", untested)
    print(f"Table S2: {len(ann)} features")
    print(diag.to_string(index=False))
    print(named.to_string(index=False))
    print(f"Data S1: all_terms {n_all} rows; ripe_vs_raw {n_rr}; refits {n_wide} features")
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
