"""Check GNPS library annotations against each feature's m/z (Table S2 and the Figure 3 rows)."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

sys.path.insert(0, str(Path(__file__).resolve().parent))
from puerh_data import compound_lookup, load_nodes  # noqa: E402
from puerh_data import (GNPS_ANNOT_CSV, GNPS_STATS_CSV, REPO, RESULTS_CSV,  # noqa: E402
                        RESULTS_OLS_CSV, TYPE_TERMS, coelution_notes, feature_key,
                        load_abundance, load_feature_info)

RDLogger.DisableLog("rdApp.*")

ANNOTATION_TABLE = "noanalogue_a-5318ca7f7005467cb944b349e7dcf5c7-network_singletons.graphml+default+node"
FIG3_FEATURES = REPO / "figures" / "fig3_features.csv"
OUT = REPO / "figures" / "output" / "annotation_mass_check.csv"
HEATMAP_OUT = REPO / "figures" / "output" / "heatmap_annotations_verified.csv"
APPENDIX_OUT = REPO / "figures" / "output" / "appendix1_annotations.csv"
SHORT = {"Raw Puerh": "Raw", "Ripe Puerh": "Ripe", "Yan Cha": "YC"}   # Appendix I abbreviations

PROTON = 1.007276467
H_ATOM = 1.00782503207
ELECTRON = 0.00054858
WATER = 18.010565

# ion m/z from neutral mass M
IONS = {
    "[M+H]+": lambda m: m + PROTON,
    "[M+NH4]+": lambda m: m + 18.033826,
    "[M+Na]+": lambda m: m + 22.989221,
    "[M+K]+": lambda m: m + 38.963158,
    "[M+H-H2O]+": lambda m: m + PROTON - WATER,
    "[2M+H]+": lambda m: 2 * m + PROTON,
    "[M+2H]2+": lambda m: (m + 2 * PROTON) / 2,
}


def library_mol(inchi, smiles):
    mol = None
    if isinstance(inchi, str) and inchi.strip():
        s = inchi.strip()
        mol = Chem.MolFromInchi(s if s.startswith("InChI=") else "InChI=" + s)
    if mol is None and isinstance(smiles, str) and smiles.strip():
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    # keep largest fragment
    frags = Chem.GetMolFrags(mol, asMols=True)
    return max(frags, key=lambda f: f.GetNumHeavyAtoms())


def candidate_ions(mol):
    charge = Chem.GetFormalCharge(mol)
    mass = Descriptors.ExactMolWt(mol)
    formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
    neutral = mass - charge * H_ATOM if charge else mass
    ions = {name: f(neutral) for name, f in IONS.items()}
    if charge == 1:
        ions["[M]+"] = mass - ELECTRON
    return neutral, formula, ions


def best_match(mz, ions):
    ppm = {name: (mz - v) / v * 1e6 for name, v in ions.items()}
    name = min(ppm, key=lambda k: abs(ppm[k]))
    return name, ppm[name]


def model_columns():
    lme = pd.read_csv(RESULTS_CSV)
    wide = {}
    for term, prefix in [("ripe_vs_raw", "rvr"), ("age", "age")]:
        t = lme[lme["term"] == term].set_index("Compound")
        wide[f"{prefix}_estimate"] = t["estimate"]
        wide[f"{prefix}_q"] = t["fdr_pvalue"]
    wide["type_q"] = lme[lme["term"] == "overall_type"].set_index("Compound")["fdr_pvalue"]
    ols = pd.read_csv(RESULTS_OLS_CSV)
    wide["rvr_q_ols"] = ols[ols["term"] == "ripe_vs_raw"].set_index("Compound")["fdr_pvalue"]
    return pd.DataFrame(wide)


def significant_variables(alpha):
    lme = pd.read_csv(RESULTS_CSV)
    order = ["age", *TYPE_TERMS, "solventMeOH"]
    lme = lme[lme["term"].isin(order) & (lme["fdr_pvalue"] < alpha)].copy()
    lme["rank"] = lme["term"].map({t: i for i, t in enumerate(order)})
    lme["label"] = (np.where(lme["estimate"] > 0, "+", "-")
                    + lme["term"].str.replace(r"^type", "", regex=True).str.replace("solventMeOH", "MeOH"))
    return lme.sort_values("rank").groupby("Compound")["label"].agg(lambda s: ", ".join(["~", *s]))


def annotated_features():
    nodes = load_nodes(ANNOTATION_TABLE)
    nodes = nodes[nodes["library_compound_name"].fillna("").str.strip() != ""].drop_duplicates("k")
    st = pd.read_csv(GNPS_STATS_CSV, skiprows=4, low_memory=False).set_index("Alignment ID")
    own, prev = st.reindex(nodes["k"]), st.reindex(nodes["k"] - 1)
    compound_of = compound_lookup()
    a = pd.DataFrame({
        "k": nodes["k"].values,
        "feature": [compound_of.get(feature_key(r, m)) for r, m in zip(own["Average Rt(min)"], own["Average Mz"])],
        "mz": own["Average Mz"].values, "rt": own["Average Rt(min)"].values,
        "gnps_name": nodes["library_compound_name"].str.strip().values,
        "library_InChI": nodes["library_InChI"].values, "library_SMILES": nodes["library_SMILES"].values,
        "prev_feature": [compound_of.get(feature_key(r, m)) for r, m in zip(prev["Average Rt(min)"], prev["Average Mz"])],
    })
    main = load_nodes()
    a["component"] = a["k"].map(main.set_index("k")["component"]).fillna(-1).astype(int)
    return a


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ppm", type=float, default=10.0, help="mass tolerance for a match (default 10)")
    ap.add_argument("--alpha", type=float, default=0.05, help="q threshold for the heatmap rows (default 0.05)")
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()

    a = annotated_features()
    n_nodes = len(a)
    a = a[a["feature"].notna()].reset_index(drop=True)

    rows = []
    for rec in a.itertuples(index=False):
        mol = library_mol(rec.library_InChI, rec.library_SMILES)
        if mol is None:
            rows.append({"formula": None, "neutral_mass": np.nan, "best_ion": None,
                         "ppm_error": np.nan, "delta_vs_MH_Da": np.nan})
            continue
        neutral, formula, ions = candidate_ions(mol)
        ion, ppm = best_match(rec.mz, ions)
        rows.append({"formula": formula, "neutral_mass": round(neutral, 5), "best_ion": ion,
                     "ppm_error": round(ppm, 1), "delta_vs_MH_Da": round(rec.mz - ions["[M+H]+"], 4)})
    out = pd.concat([a, pd.DataFrame(rows)], axis=1)

    def verdict(r):
        if pd.isna(r["ppm_error"]):
            return "no structure"
        if abs(r["ppm_error"]) > args.ppm:
            return "mass mismatch"
        return "[M+H]+" if r["best_ion"] == "[M+H]+" else "other ion"

    out["mass_check"] = out.apply(verdict, axis=1)
    out["same_name_features"] = out.groupby(out["gnps_name"].str.lower())["feature"].transform("count")

    info = load_feature_info()
    out["coelution"] = [coelution_notes(info, rt, mz) for rt, mz in zip(out["rt"], out["mz"])]
    out["likely_fragment"] = out["coelution"].str.contains("fragment of") & ~out["coelution"].str.contains("adduct: ")

    out = out.merge(model_columns(), left_on="feature", right_index=True, how="left")
    out["ripe_vs_raw"] = np.select(
        [(out["rvr_q"] < args.alpha) & (out["rvr_estimate"] < 0),
         (out["rvr_q"] < args.alpha) & (out["rvr_estimate"] > 0)],
        ["higher in raw", "higher in ripe"], default="n.s.")
    out["raw_over_ripe"] = np.exp(-out["rvr_estimate"]).round(2)

    # feature the old heatmap showed under this name
    old = pd.read_csv(GNPS_ANNOT_CSV, low_memory=False)
    old_pairs = set(zip(old.iloc[:, 0], old["library_compound_name"].str.strip()))
    out["old_heatmap_feature"] = [
        f if (f, n) in old_pairs else (p if (p, n) in old_pairs else None)
        for f, p, n in zip(out["feature"], out["prev_feature"], out["gnps_name"])]

    if FIG3_FEATURES.exists():
        picks = pd.read_csv(FIG3_FEATURES)
        ids = {f: lab for lab, fs in zip(picks["label"], picks["feature"]) for f in str(fs).split("+")}
        out["fig3_label"] = out["feature"].map(ids)

    order = {"[M+H]+": 0, "other ion": 1, "mass mismatch": 2, "no structure": 3}
    out = out.sort_values(["mass_check", "rvr_q"], key=lambda c: c.map(order) if c.name == "mass_check" else c)
    cols = ["k", "feature", "mz", "rt", "gnps_name", "formula", "best_ion", "ppm_error", "delta_vs_MH_Da",
            "mass_check", "likely_fragment", "same_name_features", "ripe_vs_raw", "raw_over_ripe",
            "rvr_estimate", "rvr_q", "rvr_q_ols", "age_estimate", "age_q", "type_q", "component",
            "old_heatmap_feature", "coelution", "fig3_label", "library_InChI", "library_SMILES"]
    out = out[[c for c in cols if c in out.columns]]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)

    # heatmap input, old table layout
    ok = out[out["mass_check"].isin(["[M+H]+", "other ion"])]
    sel = ok[ok["type_q"] < args.alpha]
    ab = load_abundance()
    wide = ab.pivot_table(index="feature", columns="sample", values="abundance")
    samples = [c for c in old.columns if c[:1].isdigit()]
    hm = pd.DataFrame({"id": sel["feature"].values, "mz": sel["mz"].values, "rt": sel["rt"].values})
    hm = pd.concat([hm, wide.reindex(sel["feature"])[samples].reset_index(drop=True)], axis=1)
    hm["library_compound_name"] = sel["gnps_name"].values
    hm["library_InChI"] = sel["library_InChI"].values
    hm["library_SMILES"] = sel["library_SMILES"].values
    hm["Significant_Variables"] = sel["feature"].map(significant_variables(args.alpha)).fillna("~").values
    hm.columns = ["", "", "", *hm.columns[3:]]   # blank like the old file
    hm.to_csv(HEATMAP_OUT, index=False)

    # Table S2 input
    sig = out["feature"].map(significant_variables(args.alpha)).fillna("~")
    short = sig.str.replace("~", "").str.strip(", ").str.replace(", ", " ")
    for long, abbr in SHORT.items():
        short = short.str.replace(long, abbr)
    app = out[(short != "") | (out["ripe_vs_raw"] != "n.s.")]
    app = pd.DataFrame({
        "Compound": app["feature"], "m/z": app["mz"], "tR": app["rt"].round(3),
        "library_compound_name": app["gnps_name"],
        "Significant_Variables": short[app.index],
        "ripe_vs_raw": app["ripe_vs_raw"],
        "ion": app["best_ion"], "ppm_error": app["ppm_error"],
        "mass_check": np.where(app["mass_check"].isin(["[M+H]+", "other ion"]), "pass",
                               np.where(app["mass_check"] == "no structure", "no structure", "fail")),
        "likely_in_source_fragment": app["likely_fragment"],
    })
    app = app.sort_values("library_compound_name",
                          key=lambda s: s.str.lower().str.replace(r"^[^0-9a-z]+", "", regex=True))
    app.to_csv(APPENDIX_OUT, index=False)

    # summary
    print(f"{n_nodes} annotated nodes; {len(out)} matched to a modelled feature; tolerance {args.ppm:g} ppm\n")
    print(pd.crosstab(out["mass_check"], out["ripe_vs_raw"], margins=True, margins_name="total")
          .reindex(list(order) + ["total"]).dropna(how="all").astype(int).to_string())
    print(f"\nMass-consistent annotations: {len(ok)} features, "
          f"{ok['gnps_name'].str.lower().nunique()} distinct names; "
          f"{int(ok['likely_fragment'].sum())} look like in-source fragments")
    print(f"Heatmap rows (mass-consistent, type q < {args.alpha:g}): {len(sel)} features, "
          f"{sel['gnps_name'].str.lower().nunique()} names; ripe vs raw: "
          f"{dict(sel['ripe_vs_raw'].value_counts())}")
    print(f"Appendix I rows (any significant term): {len(app)} features; mass check "
          f"{dict(app['mass_check'].value_counts())}")
    was = out["old_heatmap_feature"].notna()
    print(f"First-submission heatmap rows found here: {int(was.sum())} of {len(old)}; "
          f"on the annotated feature itself: {int((out['old_heatmap_feature'] == out['feature']).sum())}, "
          f"on its m/z neighbour: {int((was & (out['old_heatmap_feature'] != out['feature'])).sum())}")
    if "fig3_label" in out.columns:
        f3 = out[out["fig3_label"].notna()]
        print("\nFigure 3 picks:")
        print(f3[["fig3_label", "feature", "gnps_name", "best_ion", "ppm_error", "mass_check",
                  "ripe_vs_raw", "raw_over_ripe"]].to_string(index=False))
    print(f"\nWrote {args.out}\n  {HEATMAP_OUT}\n  {APPENDIX_OUT}")


if __name__ == "__main__":
    main()
