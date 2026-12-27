"""Figure 2A (water) and the methanol version (SI): Spearman correlation between samples."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Rectangle

import fig_style as fs
import puerh_data as pdat

OUT_DIR = pdat.REPO / "figures" / "output"
MATRIX = 3.0   # matrix side, inches (printed size)


def sample_order(meta):
    def key(row):
        priority = {"Raw Puerh": 0, "Ripe Puerh": 1}.get(row["group"], 2)
        return (priority, row["group"], row["sample_id"])
    return sorted(meta.index, key=lambda s: key(meta.loc[s]))


def group_runs(groups):
    runs, start = [], 0
    for i in range(1, len(groups) + 1):
        if i == len(groups) or groups[i] != groups[start]:
            runs.append((groups[start], start, i - 1))
            start = i
    return runs


def draw(abundance, solvent):
    out = str(OUT_DIR / f"fig2a_spearman_{solvent}")
    a = abundance[abundance["solvent"] == solvent]
    wide = a.pivot_table(index="feature", columns="sample", values="abundance", aggfunc="first").fillna(0)
    n_all = len(wide)
    wide = wide.loc[(wide > 0).any(axis=1)]
    meta = a.drop_duplicates("sample").set_index("sample")[["sample_id", "type", "group"]]
    order = sample_order(meta)
    rho = wide[order].corr(method="spearman")
    groups = [meta.loc[s, "group"] for s in order]
    ids = [str(meta.loc[s, "sample_id"]) for s in order]
    n = len(order)

    rho.to_csv(out + ".csv")
    print(f"{solvent}: {n} samples, {len(wide)} features ({n_all - len(wide)} never detected, dropped)")
    for g, i, j in group_runs(groups):
        print(f"  {fs.TEA_LABELS.get(g, g):12s} samples {', '.join(ids[i:j + 1])}")
    off = rho.to_numpy()[~np.eye(n, dtype=bool)]
    print(f"  off-diagonal rho {off.min():.2f} to {off.max():.2f}")

    # layout, inches
    fs.apply_style()
    M = MATRIX
    tick_size = plt.rcParams["font.size"] - 1
    strip, gap, lab = 0.075, 0.02, 0.17
    left = lab + strip + gap
    keys = 0.62
    bottom = keys + lab + strip + gap
    right, top = 0.06, 0.04
    W, H = left + M + right, bottom + M + top
    fig = plt.figure(figsize=(W, H))
    fx = lambda x: x / W
    fy = lambda y: y / H

    ax = fig.add_axes([fx(left), fy(bottom), fx(M), fy(M)])
    im = ax.imshow(rho.to_numpy(), cmap=fs.SEQUENTIAL_CMAP, vmin=0, vmax=1,
                   interpolation="nearest", aspect="auto")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

    # tea-type bars
    palette = [fs.TEA_COLORS.get(g, fs.OUTGROUP_COLOR) for g in fs.TEA_ORDER]
    code = np.array([fs.TEA_ORDER.index(g) for g in groups])
    cmap = ListedColormap(palette)
    ax_l = fig.add_axes([fx(lab), fy(bottom), fx(strip), fy(M)])
    ax_b = fig.add_axes([fx(left), fy(keys + lab), fx(M), fy(strip)])
    ax_l.imshow(code[:, None], cmap=cmap, vmin=-0.5, vmax=len(palette) - 0.5, aspect="auto",
                interpolation="nearest")
    ax_b.imshow(code[None, :], cmap=cmap, vmin=-0.5, vmax=len(palette) - 0.5, aspect="auto",
                interpolation="nearest")
    for g, i, j in group_runs(groups):  # outline light colours
        if fs.is_light(fs.TEA_COLORS.get(g, "#000000")):
            ax_l.add_patch(Rectangle((-0.5, i - 0.5), 1, j - i + 1, fill=False, ec=fs.EDGE_COLOR, lw=0.4))
            ax_b.add_patch(Rectangle((i - 0.5, -0.5), j - i + 1, 1, fill=False, ec=fs.EDGE_COLOR, lw=0.4))
    ax_l.set_xticks([])
    ax_l.set_yticks(range(n), ids, fontsize=tick_size)
    ax_b.set_yticks([])
    ax_b.set_xticks(range(n), ids, fontsize=tick_size, rotation=90)
    for a_ in (ax_l, ax_b):
        a_.tick_params(length=0, pad=1.2)
        for sp in a_.spines.values():
            sp.set_visible(False)

    # colour bar and legend
    cb_w = 1.15
    cax = fig.add_axes([fx(left), fy(keys - 0.17), fx(cb_w), fy(0.085)])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label(r"Spearman $\rho$", labelpad=2)
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(width=0.5, length=2, pad=1.5)
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1])
    cb.ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
    handles = [Patch(facecolor=fs.TEA_COLORS[g], label=fs.TEA_LABELS[g],
                     edgecolor=fs.EDGE_COLOR if fs.is_light(fs.TEA_COLORS[g]) else "none", linewidth=0.4)
               for g in fs.TEA_ORDER if g in groups]
    fig.legend(handles=handles, loc="upper left", ncols=2,
               bbox_to_anchor=(fx(left + cb_w + 0.3), fy(keys + 0.02)),
               frameon=False, handlelength=0.9, handleheight=0.9, borderaxespad=0, labelspacing=0.3,
               columnspacing=0.8, handletextpad=0.4, fontsize=plt.rcParams["font.size"] - 1)

    paths = fs.save_figure(fig, out)
    plt.close(fig)
    print("Wrote:")
    for p in [*paths, out + ".csv"]:
        print("  ", p)


def main():
    abundance = pdat.load_abundance()
    for solvent in ("H2O", "MeOH"):
        draw(abundance, solvent)


if __name__ == "__main__":
    main()
