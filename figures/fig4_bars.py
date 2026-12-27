"""Figure 4: abundance by tea type of the features in fig3_features.csv (water extracts)."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb

import fig_style as fs
import puerh_data as pdat

OUT_DIR = pdat.REPO / "figures" / "output"
FEATURES = pdat.REPO / "figures" / "fig3_features.csv"
SOLVENT = "H2O"
TYPES = fs.TEA_ORDER
ROW_HEIGHT = 1.75   # inches


def tint(color, amount=0.6):
    r, g, b = to_rgb(color)
    return (r + (1 - r) * amount, g + (1 - g) * amount, b + (1 - b) * amount)


def read_features(path):
    f = pd.read_csv(path, dtype=str).fillna("")
    f["include"] = f["include"].str.strip().str.upper().isin(["TRUE", "YES", "Y", "1"])
    f = f[f["include"]].reset_index(drop=True)
    f["ids"] = f["feature"].str.split("+").map(lambda ids: [i.strip() for i in ids if i.strip()])
    return f


def panel_values(abundance, ids, solvent, groups):
    a = abundance[abundance["feature"].isin(ids) & (abundance["solvent"] == solvent)
                  & abundance["group"].isin(groups)]
    return a.groupby(["sample_id", "group"], as_index=False)["abundance"].sum()


def draw_panel(ax, d, types, rng):
    for i, t in enumerate(types):
        v = d.loc[d["group"] == t, "abundance"].to_numpy(dtype=float)
        if v.size == 0:
            continue
        color = fs.tea_color(t)
        ax.bar(i, v.mean(), width=0.72, color=tint(color), linewidth=0, zorder=1)
        if v.size >= 3:
            ax.errorbar(i, v.mean(), yerr=v.std(ddof=1), fmt="none", ecolor=fs.TEXT_COLOR,
                        elinewidth=0.6, capsize=1.6, capthick=0.6, zorder=2)
        jitter = rng.uniform(-0.2, 0.2, v.size) if v.size > 1 else np.zeros(1)
        light = fs.is_light(color)  # outline light colours
        ax.scatter(i + jitter, v, s=8, color=color, edgecolors=fs.EDGE_COLOR if light else "white",
                   linewidths=0.4 if light else 0.3, zorder=3, clip_on=False)
    ax.set_xlim(-0.6, len(types) - 0.4)
    ax.set_ylim(bottom=0)
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)
    ax.yaxis.get_offset_text().set_fontsize(mpl_size(-1.5))
    ax.margins(y=0.08)


def mpl_size(delta):
    return plt.rcParams["font.size"] + delta


def main():
    fs.apply_style()
    feats = read_features(FEATURES)
    abundance = pdat.load_abundance()
    info = pdat.load_feature_info().set_index("feature")
    missing = sorted({i for ids in feats["ids"] for i in ids} - set(info.index))
    if missing:
        raise SystemExit(f"Feature IDs not in the abundance table: {missing}")

    n = len(feats)
    ncols = int(np.ceil(n / np.ceil(n / 4)))  # up to 4 cols
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(fs.DOUBLE_COL, ROW_HEIGHT * nrows),
                             sharex=True, squeeze=False, layout="constrained")
    rng = np.random.default_rng(7)
    rows, summary = [], []

    for k, feat in feats.iterrows():
        ax = axes.flat[k]
        d = panel_values(abundance, feat["ids"], SOLVENT, TYPES)
        draw_panel(ax, d, TYPES, rng)
        ax.set_title(feat["label"], loc="left", fontsize=mpl_size(0), pad=9)
        if len(feat["ids"]) == 1:
            r = info.loc[feat["ids"][0]]
            sub = rf"$\mathit{{m/z}}$ {fs.round_half_up(r['mz'], 4):.4f}, {fs.round_half_up(r['rt'], 2):.2f} min"
        else:
            sub = f"sum of {len(feat['ids'])} features"
        ax.annotate(sub, xy=(1, 1), xycoords="axes fraction", xytext=(0, 2), ha="right",
                    textcoords="offset points", fontsize=mpl_size(-1.5), color=fs.MUTED_TEXT)
        if k % ncols == 0:
            ax.set_ylabel("Abundance")

        rows.append(d.assign(label=feat["label"], feature=feat["feature"]))
        for t in TYPES:
            v = d.loc[d["group"] == t, "abundance"]
            summary.append({"label": feat["label"], "feature": feat["feature"], "group": t,
                            "n": v.size, "mean": v.mean(), "sd": v.std(ddof=1),
                            "n_detected": int((v > 0).sum())})

    for ax in axes.flat[n:]:
        ax.set_visible(False)
    labels = [fs.TEA_LABELS.get(t, t) for t in TYPES]
    for k in range(n):
        ax = axes.flat[k]
        has_below = k + ncols < n
        ax.set_xticks(range(len(TYPES)))
        ax.tick_params(axis="x", labelbottom=not has_below)
        if not has_below:
            ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor")

    paths = fs.save_figure(fig, OUT_DIR / "fig4_bars")
    pd.concat(rows).to_csv(OUT_DIR / "fig4_bars_data.csv", index=False)
    pd.DataFrame(summary).to_csv(OUT_DIR / "fig4_bars_summary.csv", index=False)
    print(f"{n} panels, {SOLVENT} extracts. Wrote:")
    for p in paths:
        print("  ", p)


if __name__ == "__main__":
    main()
