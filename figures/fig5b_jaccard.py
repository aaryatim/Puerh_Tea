"""Figure 5B: Jaccard overlap of the significant-feature sets."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

import fig_style as fs
import puerh_data as pdat

OUT_DIR = pdat.REPO / "figures" / "output"
ALPHA = 0.05
ORDER = ["age", "typeRaw Puerh", "typeRipe Puerh", "typeWhite", "typeOolong", "typeBlack"]   # as in Fig. 5A
LABELS = {"age": "Age", "typeRaw Puerh": "Raw\npu-erh", "typeRipe Puerh": "Ripe\npu-erh",
          "typeWhite": "White", "typeOolong": "Oolong", "typeBlack": "Black"}
FONTSIZE = 8


def main():
    res = pd.read_csv(pdat.RESULTS_CSV)
    sets = {f: set(res.loc[(res["term"] == f) & (res["fdr_pvalue"] < ALPHA), "Compound"]) for f in ORDER}
    jac = pd.DataFrame([[len(sets[a] & sets[b]) / len(sets[a] | sets[b]) for b in ORDER] for a in ORDER],
                       index=ORDER, columns=ORDER)
    jac.to_csv(OUT_DIR / "fig5b_jaccard_matrix.csv", float_format="%.4f")

    labels = [LABELS[f].replace("\n", " ") for f in ORDER]
    shown = pd.DataFrame(jac.to_numpy(), index=labels, columns=labels)
    mask = np.triu(np.ones(shown.shape, dtype=bool), k=1)

    fs.apply_style(base_size=FONTSIZE)
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    sns.heatmap(shown, mask=mask, annot=True, fmt=".3f", cmap="rocket",
                vmin=0, vmax=1, center=0.5, square=True, ax=ax,
                annot_kws={"fontsize": FONTSIZE - 1},
                cbar_kws={"label": "Jaccard Similarity"})
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_xticklabels([LABELS[f] for f in ORDER], rotation=0, linespacing=1.05)
    ax.tick_params(axis="y", labelrotation=0)

    print(jac.where(~mask).round(3).to_string(na_rep=""))
    for p in fs.save_figure(fig, OUT_DIR / "fig5b_jaccard"):
        print("Wrote", p)


if __name__ == "__main__":
    main()
