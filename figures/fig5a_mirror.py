"""Figure 5A: significant features (q < 0.05) per predictor, by sign."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.transforms import ScaledTranslation, blended_transform_factory

import fig_style as fs
import puerh_data as pdat

OUT_DIR = pdat.REPO / "figures" / "output"
ALPHA = 0.05
WIDTH, HEIGHT = 3.4, 2.8   # inches
GROUP_GAP = 0.3  # in bar widths

# (group caption, [(term, tick label)])
GROUPS = [
    (None, [("age", "Age")]),
    ("vs green tea", [("typeRaw Puerh", "Raw\npu-erh"), ("typeRipe Puerh", "Ripe\npu-erh"),
                      ("typeWhite", "White"), ("typeOolong", "Oolong"),
                      ("typeBlack", "Black")]),
    ("vs water", [("solventMeOH", "MeOH")]),
    ("vs raw\npu-erh", [("ripe_vs_raw", "Ripe\npu-erh")]),
]


def count_terms(results, terms):
    r = results[results["term"].isin(terms)]
    r = r[~(r["term"].isin(pdat.TYPE_TERMS) & (r["ref_type"] != "Green"))]
    sig = r[r["fdr_pvalue"].notna() & (r["fdr_pvalue"] < ALPHA)]
    sig = sig.assign(sign=np.sign(sig["estimate"]).astype(int))
    c = sig.groupby(["term", "sign"])["Compound"].nunique().unstack(fill_value=0)
    tested = results[results["term"].isin(terms) & results["p.value"].notna()]
    out = pd.DataFrame({"term": terms})
    out["n_positive"] = out["term"].map(c.get(1, pd.Series(dtype=int))).fillna(0).astype(int)
    out["n_negative"] = out["term"].map(c.get(-1, pd.Series(dtype=int))).fillna(0).astype(int)
    out["n_tested"] = out["term"].map(tested.groupby("term")["Compound"].nunique()).fillna(0).astype(int)
    return out


def main():
    results = pd.read_csv(pdat.RESULTS_CSV)
    terms = [t for _, ts in GROUPS for t, _ in ts]
    counts = count_terms(results, terms)
    counts.insert(1, "label", counts["term"].map({t: lab.replace("\n", " ") for _, ts in GROUPS for t, lab in ts}))
    counts.to_csv(OUT_DIR / "fig5a_counts.csv", index=False)
    print(counts.to_string(index=False))
    by_term = counts.set_index("term")

    xs, ticks, spans = [], [], []
    x = 0.0
    for caption, group_terms in GROUPS:
        start = x
        for term, label in group_terms:
            xs.append(x)
            ticks.append(label)
            x += 1
        spans.append((caption, start, x - 1))
        x += GROUP_GAP
    pos = np.array(xs)
    up = by_term.loc[terms, "n_positive"].to_numpy()
    down = by_term.loc[terms, "n_negative"].to_numpy()

    fs.apply_style()
    fig, ax = plt.subplots(figsize=(WIDTH, HEIGHT), layout="constrained")
    ax.bar(pos, up, width=0.66, color=fs.POSITIVE_COLOR, linewidth=0, zorder=2)
    ax.bar(pos, -down, width=0.66, color=fs.NEGATIVE_COLOR, linewidth=0, zorder=2)
    ax.axhline(0, color=fs.TEXT_COLOR, linewidth=0.6, zorder=3)

    ax.set_ylim(-down.max() * 1.12, up.max() * 1.12)
    ax.set_xlim(pos.min() - 0.5, pos.max() + 0.5)
    pad = max(up.max(), down.max()) * 0.012
    for p, u, d in zip(pos, up, down):
        ax.text(p, u + pad, f"{u:,}", ha="center", va="bottom", fontsize=plt.rcParams["font.size"] - 1.5)
        ax.text(p, -d - pad, f"{d:,}", ha="center", va="top", fontsize=plt.rcParams["font.size"] - 1.5)

    ax.yaxis.set_major_locator(MaxNLocator(nbins=7, integer=True))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{abs(v):,.0f}"))
    ax.set_ylabel(f"Significant features (q < {ALPHA:g})")
    ax.spines["bottom"].set_visible(False)
    ax.set_xticks(pos, ticks, linespacing=1.05)
    ax.tick_params(axis="x", length=0, pad=3)
    for label in ax.get_xticklabels():
        label.set_verticalalignment("top")

    # group captions
    lines = max(t.count("\n") + 1 for t in ticks)
    drop = lines * plt.rcParams["xtick.labelsize"] * 1.2 + 7
    under = blended_transform_factory(ax.transData, ax.transAxes) + \
        ScaledTranslation(0, -drop / 72, fig.dpi_scale_trans)
    for caption, a, b in spans:
        if caption is None:
            continue
        ax.plot([a - 0.32, b + 0.32], [0, 0], transform=under, color=fs.MUTED_TEXT,
                linewidth=0.5, clip_on=False, solid_capstyle="butt")
        ax.text((a + b) / 2, 0, caption, transform=under + ScaledTranslation(0, -2 / 72, fig.dpi_scale_trans),
                ha="center", va="top", fontsize=plt.rcParams["font.size"] - 1, color=fs.MUTED_TEXT)

    ax.legend(handles=[Patch(color=fs.POSITIVE_COLOR, label="Positive coefficient"),
                       Patch(color=fs.NEGATIVE_COLOR, label="Negative coefficient")],
              loc="upper left", bbox_to_anchor=(0.03, 1.0), handlelength=1.0,
              handleheight=0.8, borderaxespad=0.2)

    for p in fs.save_figure(fig, OUT_DIR / "fig5a_mirror"):
        print("Wrote", p)


if __name__ == "__main__":
    main()
