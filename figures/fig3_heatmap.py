"""Figure 3: heatmap of the mass-verified annotated features. Run check_annotation_masses.py first."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Rectangle
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage

import fig_style as fs
import puerh_data as pdat
from fig2a_spearman import group_runs, sample_order

OUT_DIR = pdat.REPO / "figures" / "output"
ROWS = OUT_DIR / "heatmap_annotations_verified.csv"
FEATURES = pdat.REPO / "figures" / "fig3_features.csv"
SOLVENT = "H2O"
MW, MH = 3.0, 5.2   # heatmap width and height, inches


def spread(y, gap, lo, hi):
    y = np.array(y, dtype=float)
    for _ in range(500):
        moved = False
        for i in range(1, len(y)):
            d = y[i] - y[i - 1]
            if d < gap:
                shift = (gap - d) / 2
                y[i - 1] -= shift
                y[i] += shift
                moved = True
        y[0] = max(y[0], lo)
        y[-1] = min(y[-1], hi)
        if not moved:
            break
    return y


def main():
    rows = pd.read_csv(ROWS)
    rows = rows.rename(columns={rows.columns[0]: "feature"})
    feats = pd.read_csv(FEATURES, dtype=str).fillna("")
    feats = feats[feats["include"].str.upper().isin(["TRUE", "YES", "Y", "1"])]
    labels = dict(zip(feats["feature"], feats["label"]))
    missing = sorted(set(labels) - set(rows["feature"]))
    if missing:
        print("Note: features named in the text but not in the heatmap rows:", missing)

    a = pdat.load_abundance()
    a = a[(a["solvent"] == SOLVENT) & a["group"].isin(fs.TEA_ORDER)]
    wide = a.pivot_table(index="feature", columns="sample", values="abundance", aggfunc="first")
    wide = wide.reindex(rows["feature"]).fillna(0.0)
    meta = a.drop_duplicates("sample").set_index("sample")[["sample_id", "type", "group"]]

    X = wide.to_numpy(dtype=float)
    lo, hi = X.min(axis=1, keepdims=True), X.max(axis=1, keepdims=True)
    S = (X - lo) / np.where(hi > lo, hi - lo, 1)

    Z = linkage(S, method="average", metric="euclidean")
    row_order = leaves_list(Z)
    cols = sample_order(meta.loc[list(wide.columns)])
    S = pd.DataFrame(S, index=wide.index, columns=wide.columns).iloc[row_order][cols]
    groups = [meta.loc[c, "group"] for c in cols]
    ids = [str(meta.loc[c, "sample_id"]) for c in cols]
    n_rows, n_cols = S.shape

    # layout, inches
    fs.apply_style()
    dend, gap = 0.45, 0.03
    lab_w = 1.55
    strip, lab = 0.075, 0.17
    keys = 0.6
    left = 0.05 + dend + gap
    bottom = keys + lab + strip + 0.02
    W = left + MW + lab_w
    H = bottom + MH + 0.12
    fig = plt.figure(figsize=(W, H))
    fx = lambda x: x / W
    fy = lambda y: y / H

    ax = fig.add_axes([fx(left), fy(bottom), fx(MW), fy(MH)])
    im = ax.imshow(S.to_numpy(), cmap=fs.SEQUENTIAL_CMAP, vmin=0, vmax=1, aspect="auto",
                   interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

    # dendrogram
    ax_d = fig.add_axes([fx(0.05), fy(bottom), fx(dend), fy(MH)])
    with plt.rc_context({"lines.linewidth": 0.4}):
        dendrogram(Z, ax=ax_d, orientation="left", no_labels=True, color_threshold=0,
                   above_threshold_color=fs.MUTED_TEXT)
    ax_d.set_ylim(10 * n_rows, 0)
    ax_d.axis("off")

    # tea-type strip and sample numbers
    palette = [fs.TEA_COLORS[g] for g in fs.TEA_ORDER]
    code = np.array([fs.TEA_ORDER.index(g) for g in groups])
    ax_b = fig.add_axes([fx(left), fy(keys + lab), fx(MW), fy(strip)])
    ax_b.imshow(code[None, :], cmap=ListedColormap(palette), vmin=-0.5, vmax=len(palette) - 0.5,
                aspect="auto", interpolation="nearest")
    for g, i, j in group_runs(groups):
        if fs.is_light(fs.TEA_COLORS[g]):
            ax_b.add_patch(Rectangle((i - 0.5, -0.5), j - i + 1, 1, fill=False, ec=fs.EDGE_COLOR, lw=0.4))
    ax_b.set_yticks([])
    ax_b.set_xticks(range(n_cols), ids, fontsize=plt.rcParams["font.size"] - 1.5, rotation=90)
    ax_b.tick_params(length=0, pad=1.2)
    for sp in ax_b.spines.values():
        sp.set_visible(False)

    # labels for named rows
    named = [(i, labels[f]) for i, f in enumerate(S.index) if f in labels]
    ax_r = fig.add_axes([fx(left + MW), fy(bottom), fx(lab_w), fy(MH)])
    ax_r.set_xlim(0, lab_w)
    ax_r.set_ylim(n_rows - 0.5, -0.5)
    ax_r.axis("off")
    if named:
        row_h = MH / n_rows
        gap_rows = (plt.rcParams["font.size"] * 1.35 / 72) / row_h
        ys = spread([i for i, _ in named], gap_rows, 0, n_rows - 1)
        for (i, text), y in zip(named, ys):
            ax_r.plot([0.02, 0.12, 0.3], [i, i, y], color=fs.TEXT_COLOR, lw=0.5, solid_capstyle="butt")
            ax_r.text(0.34, y, text, va="center", ha="left", fontsize=plt.rcParams["font.size"])

    # colour bar and legend
    cb_w = 1.2
    cax = fig.add_axes([fx(left), fy(keys - 0.17), fx(cb_w), fy(0.085)])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label("Abundance (scaled per feature)", labelpad=2)
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(width=0.5, length=2, pad=1.5)
    cb.set_ticks([0, 0.5, 1])
    cb.ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
    handles = [Patch(facecolor=fs.TEA_COLORS[g], label=fs.TEA_LABELS[g],
                     edgecolor=fs.EDGE_COLOR if fs.is_light(fs.TEA_COLORS[g]) else "none", linewidth=0.4)
               for g in fs.TEA_ORDER if g in groups]
    fig.legend(handles=handles, loc="upper left", ncols=2,
               bbox_to_anchor=(fx(left + cb_w + 0.35), fy(keys + 0.02)),
               frameon=False, handlelength=0.9, handleheight=0.9, borderaxespad=0, labelspacing=0.3,
               columnspacing=0.8, handletextpad=0.4, fontsize=plt.rcParams["font.size"] - 1)

    out = str(OUT_DIR / "fig3_heatmap")
    paths = fs.save_figure(fig, out)
    info = rows.set_index("feature")
    out_rows = pd.DataFrame({
        "row": range(1, n_rows + 1),
        "feature": S.index,
        "mz": [info.loc[f].iloc[0] for f in S.index],
        "rt": [info.loc[f].iloc[1] for f in S.index],
        "library_compound_name": [info.loc[f, "library_compound_name"] for f in S.index],
        "label_in_figure": [labels.get(f, "") for f in S.index],
    })
    out_rows.to_csv(out + "_rows.csv", index=False)
    print(f"{n_rows} rows x {n_cols} {SOLVENT} samples; {len(named)} rows labelled")
    for i, t in named:
        print(f"  row {i + 1:3d}: {t}")
    print("Wrote:")
    for p in [*paths, out + "_rows.csv"]:
        print("  ", p)


if __name__ == "__main__":
    main()
