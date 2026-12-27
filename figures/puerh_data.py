"""Shared read-in helpers for the scripts in figures/."""
import csv
import io
import urllib.parse
import zipfile
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
AVERAGED_CSV = REPO / "240903_teadata_averaged_with_year.csv"
GNPS_STATS_CSV = REPO / "GNPS_inputs" / "240903_teadata_gnps_with_stats_aligned.csv"
GNPS_ANNOT_CSV = REPO / "heatmap_gnps_stats_filtered.csv"
RESULTS_CSV = REPO / "figures" / "output" / "per_feature_results.csv"          # mixed model
RESULTS_OLS_CSV = REPO / "figures" / "output" / "per_feature_results_ols.csv"  # no random intercept
SESSION = REPO / "molecular_networks" / "agenet.cys"   # same node table in all three
NETWORK_TABLE = "noanalogue_a-5318ca7f7005467cb944b349e7dcf5c7-network.graphml+default+node"

TYPE_TERMS = {
    "typeRaw Puerh": "Raw Puerh",
    "typeRipe Puerh": "Ripe Puerh",
    "typeWhite": "White",
    "typeOolong": "Oolong",
    "typeBlack": "Black",
}

# red -> black, yan cha -> oolong
TEA_GROUP = {
    "Raw Puerh": "Raw Puerh",
    "Ripe Puerh": "Ripe Puerh",
    "Black": "Black",
    "Red": "Black",
    "Green": "Green",
    "Yan Cha": "Oolong",
    "Oolong": "Oolong",
    "White": "White",
}


def tea_group(tea_type):
    return TEA_GROUP.get(tea_type, tea_type)


def feature_key(rt, mz):
    return f"{float(rt):.3f}_{float(mz):.5f}"


def load_abundance(path=AVERAGED_CSV):
    head = pd.read_csv(path, header=None, nrows=3, dtype=str)
    years, types, samples = (head.iloc[i, 3:].tolist() for i in range(3))
    body = pd.read_csv(path, header=None, skiprows=3, low_memory=False)
    body.columns = ["feature", "mz", "rt", *samples]
    long = body.melt(id_vars=["feature", "mz", "rt"], var_name="sample", value_name="abundance")

    meta = pd.DataFrame({"sample": samples, "type": types,
                         "year": pd.to_numeric(pd.Series(years), errors="coerce")})
    meta["sample_id"] = meta["sample"].str.extract(r"^(\d+)_", expand=False).astype(int)
    meta["solvent"] = meta["sample"].str.extract(r"_(H2O|MeOH)$", expand=False)

    long = long.merge(meta, on="sample", how="left")
    long["abundance"] = pd.to_numeric(long["abundance"], errors="coerce")
    long["group"] = long["type"].map(tea_group)
    return long[["feature", "rt", "mz", "sample", "sample_id", "type", "group", "year", "solvent", "abundance"]]


def load_feature_info():
    feats = pd.read_csv(AVERAGED_CSV, header=None, skiprows=3, usecols=[0, 1, 2], low_memory=False)
    feats.columns = ["feature", "mz", "rt"]
    feats["key"] = [feature_key(r, m) for r, m in zip(feats["rt"], feats["mz"])]

    g = pd.read_csv(GNPS_STATS_CSV, skiprows=4, low_memory=False)
    g = g.rename(columns={
        "Alignment ID": "gnps_scan",
        "Original_Alignment_ID": "msdial_alignment_id",
        "Metabolite name": "msdial_name",
        "Adduct type": "msdial_adduct",
    })
    g = g.dropna(subset=["Average Rt(min)", "Average Mz"])
    g["key"] = [feature_key(r, m) for r, m in zip(g["Average Rt(min)"], g["Average Mz"])]
    g = g[["key", "gnps_scan", "msdial_alignment_id", "msdial_name", "msdial_adduct"]]

    a = pd.read_csv(GNPS_ANNOT_CSV)
    a = a.rename(columns={a.columns[0]: "feature", "library_compound_name": "gnps_name",
                          "Significant_Variables": "legacy_sig"})
    a = a[["feature", "gnps_name", "legacy_sig"]]

    info = feats.merge(g, on="key", how="left").merge(a, on="feature", how="left")
    return info.drop(columns="key")


def read_cytable(z, names, part):
    n = next(names[k] for k in names if part in k)
    rows = list(csv.reader(io.StringIO(z.read(n).decode("utf8"))))
    return pd.DataFrame(rows[4:], columns=rows[1])


def load_nodes(table=NETWORK_TABLE):
    # GNPS mz/rt node columns are one row off, use Average Mz / Average Rt(min)
    z = zipfile.ZipFile(SESSION)
    names = {urllib.parse.unquote(n): n for n in z.namelist()}
    shared = read_cytable(z, names, "SHARED_ATTRS-org.cytoscape.model.CyNode")
    local = read_cytable(z, names, table)
    nodes = shared[shared["SUID"].isin(local["SUID"])].copy()
    nodes["k"] = pd.to_numeric(nodes["shared name"], errors="coerce")
    nodes = nodes[nodes["k"].notna()].astype({"k": int})
    for c in ["mz", "rt", "component", "Average Mz", "Average Rt(min)"]:
        nodes[c] = pd.to_numeric(nodes[c], errors="coerce")
    return nodes


def compound_lookup():
    fid = pd.read_csv(AVERAGED_CSV, header=None, skiprows=3, usecols=[0, 1, 2])
    fid.columns = ["Compound", "mz", "rt"]
    return dict(zip([feature_key(r, m) for r, m in zip(fid["rt"], fid["mz"])], fid["Compound"]))


# mass differences between co-eluting ions
NEUTRAL_LOSSES = {"H2O": 18.010565, "CO2": 43.989829, "pentose": 132.042259,
                  "deoxyhexose": 146.057909, "galloyl": 152.010959, "hexose": 162.052824,
                  "hexuronic acid": 176.032088, "rutinose": 308.110733, "dihexose": 324.105647,
                  "galloylhexose": 332.074304, "hexosylrutinose": 470.163557}
ADDUCT_DELTAS = {"NH4 adduct / NH3 loss": 17.026549, "Na adduct": 21.981944, "K adduct": 37.955882}


def coelution_notes(features, rt, mz, rt_tol=0.02, mz_tol=0.005):
    near = features[(features["rt"] - rt).abs() <= rt_tol]
    notes = []
    for _, g in near.iterrows():
        d = g["mz"] - mz
        if abs(d) < mz_tol:
            continue
        for name, loss in NEUTRAL_LOSSES.items():
            if abs(d - loss) <= mz_tol:
                notes.append(f"fragment of {g['feature']} (-{name})")
            if abs(-d - loss) <= mz_tol and name != "H2O":
                notes.append(f"yields {g['feature']} (-{name})")
        for name, delta in ADDUCT_DELTAS.items():
            if abs(d - delta) <= mz_tol:
                notes.append(f"adduct: {g['feature']} ({name})")
            if abs(-d - delta) <= mz_tol:
                notes.append(f"is adduct of {g['feature']} ({name})")
    return "; ".join(notes)
