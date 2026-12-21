"""
Projet 1 - Gut-to-Soil Axis : analyse exploratoire des metadonnees.

Usage :
    python metadata_analysis.py gut-to-soil-tutorial-sample-metadata.tsv results/

Entree : le fichier de metadonnees QIIME 2 (TSV) publie sur Zenodo
         (https://zenodo.org/records/15390940).
Sorties : tableaux CSV et figures PNG dans le dossier indique.

Dependances : Python >= 3.9, pandas, matplotlib, numpy.
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Parametres graphiques (palette categorielle validee, ordre fixe)
# ---------------------------------------------------------------------------
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
GRAY_LIGHT, GRAY_MID = "#e6e6e6", "#b3b3b3"
TEXT, TEXT2 = "#191919", "#666666"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.edgecolor": GRAY_MID,
    "axes.labelcolor": TEXT,
    "axes.titleweight": "bold",
    "axes.titlesize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": TEXT2,
    "ytick.color": TEXT2,
    "axes.grid": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})

COMPOST_TYPES = ["Human Excrement Compost", "Human Excrement Compost Pre-Roll"]
NUMERIC_VARS = {
    "Compost Temp C": "Température du compost (°C)",
    "Average Ambient Temp": "Température ambiante (°C)",
    "Compost pH": "pH du compost",
    "Compost Moisture Percent": "Humidité (sonde, %)",
    "Wt Compost Kg": "Masse du compost (kg)",
}
SEASON_COLORS = {"Automne": ORANGE, "Hiver": BLUE, "Printemps": AQUA, "Été": YELLOW}


def season_from_date(d):
    """Saison meteorologique (hemisphere nord) a partir de la date."""
    if pd.isna(d):
        return np.nan
    m = d.month
    if m in (12, 1, 2):
        return "Hiver"
    if m in (3, 4, 5):
        return "Printemps"
    if m in (6, 7, 8):
        return "Été"
    return "Automne"


def load_metadata(path):
    """Lit le TSV QIIME 2 en sautant les lignes de directives (#q2:types, #Description)."""
    raw = pd.read_csv(path, sep="\t", dtype=str)
    df = raw[~raw["sample-id"].str.startswith("#")].copy()
    for col in list(NUMERIC_VARS) + ["Composting Time Point", "Bucket", "Temp Top Bucket C",
                                     "Temp Bottom Bucket C", "Wt Bucket Compost Kg"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["Date"] = pd.to_datetime(df["Date"], errors="coerce")
    df["Season derived"] = df["Date"].apply(season_from_date)
    df["Sequenced 16S"] = df["Sequenced 16S"].fillna("N")
    return df


# ---------------------------------------------------------------------------
# Tableaux
# ---------------------------------------------------------------------------
def tables(df, out):
    # 1. Echantillons par type, sequences ou non
    t1 = (pd.crosstab(df["SampleType"], df["Sequenced 16S"])
          .rename(columns={"Y": "Séquencés 16S", "N": "Non séquencés"}))
    t1["Total"] = t1.sum(axis=1)
    t1 = t1.sort_values("Total", ascending=False)
    t1.to_csv(out / "table1_samples_by_type.csv")

    comp = df[df["SampleType"].isin(COMPOST_TYPES)]
    seq = comp[comp["Sequenced 16S"] == "Y"]

    # 2. Par seau : nombre d'echantillons sequences, periode, points de temps
    t2 = seq.groupby("Bucket").agg(
        n_sequences=("sample-id", "size"),
        premier_TP=("Composting Time Point", "min"),
        dernier_TP=("Composting Time Point", "max"),
        date_debut=("Date", "min"),
        date_fin=("Date", "max"),
    )
    he = df[(df["SampleType"] == "Human Excrement") & (df["Sequenced 16S"] == "Y")]
    t2["n_excrements_séquencés"] = he.groupby("Bucket").size()
    bulk = (df[df["SampleType"] == "Bulking Material"]
            .dropna(subset=["Bulking Material Detail"])
            .groupby("Bucket")["Bulking Material Detail"]
            .apply(lambda s: " / ".join(dict.fromkeys(s))))
    t2["materiau_structurant"] = bulk
    t2.index = t2.index.astype(int)
    t2.to_csv(out / "table2_buckets.csv")

    # 3. Valeurs manquantes (echantillons de compost sequences)
    cols = ["Composting Time Point", "Date", "Season", "Compost Temp C",
            "Average Ambient Temp", "Compost pH", "Compost Moisture Percent",
            "Wt Compost Kg", "Observed Sample Smell", "Observed Sample Color",
            "Bulking Material Detail"]
    t3 = (seq[cols].isna().mean() * 100).round(1).rename("pct_manquant").to_frame()
    t3["n_manquant"] = seq[cols].isna().sum()
    t3 = t3.sort_values("pct_manquant", ascending=False)
    t3.to_csv(out / "table3_missing_values.csv")

    # 4. Resume des variables physico-chimiques
    t4 = seq[list(NUMERIC_VARS)].describe().T.round(2)
    t4.index = [NUMERIC_VARS[c] for c in t4.index]
    t4.to_csv(out / "table4_physicochemical_summary.csv")

    # 5. Saison derivee x periode de compostage
    s = seq.dropna(subset=["Composting Time Point"]).copy()
    s["Période"] = pd.cut(s["Composting Time Point"], [0, 13, 26, 39, 52],
                          labels=["TP 1-13", "TP 14-26", "TP 27-39", "TP 40-52"])
    t5 = pd.crosstab(s["Période"], s["Season derived"])
    t5.to_csv(out / "table5_season_by_period.csv")

    return t1, t2, t3, t4, t5, seq


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def fig_sample_types(t1, out):
    d = t1.sort_values("Total")
    fig, ax = plt.subplots(figsize=(8, 5.2))
    y = np.arange(len(d))
    ax.barh(y, d["Séquencés 16S"], color=BLUE, height=0.7, label="Séquencés 16S")
    ax.barh(y, d["Non séquencés"], left=d["Séquencés 16S"] + 2, color=GRAY_LIGHT,
            height=0.7, label="Non séquencés")
    for yi, (s, tot) in enumerate(zip(d["Séquencés 16S"], d["Total"])):
        ax.text(tot + 12, yi, f"{s} / {tot}", va="center", fontsize=8, color=TEXT2)
    ax.set_yticks(y, d.index, fontsize=9)
    ax.set_xlabel("Nombre d'échantillons")
    ax.set_xlim(0, d["Total"].max() * 1.15)
    ax.set_title("Figure 1. Échantillons par type (séquencés 16S / total)", loc="left")
    ax.legend(frameon=False, loc="lower right")
    fig.savefig(out / "fig1_samples_by_type.png")
    plt.close(fig)


def fig_coverage(seq, out):
    """Grille seau x point de temps, coloree par saison : couverture + confusion temps/saison."""
    s = seq.dropna(subset=["Composting Time Point", "Bucket"])
    s = s.sort_values("Date").drop_duplicates(["Bucket", "Composting Time Point"], keep="first")
    buckets = sorted(seq["Bucket"].dropna().unique().astype(int))
    seasons = list(SEASON_COLORS)
    grid = np.full((len(buckets), 52), np.nan)
    for _, r in s.iterrows():
        i = buckets.index(int(r["Bucket"]))
        j = int(r["Composting Time Point"]) - 1
        grid[i, j] = seasons.index(r["Season derived"]) if pd.notna(r["Season derived"]) else -1
    cmap = mcolors.ListedColormap([GRAY_MID] + [SEASON_COLORS[k] for k in seasons])
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.set_facecolor("white")
    ax.pcolormesh(np.arange(53) + 0.5, np.arange(len(buckets) + 1) - 0.5,
                  np.ma.masked_invalid(grid), cmap=cmap, vmin=-1.5, vmax=3.5,
                  edgecolors="white", linewidth=1.2)
    ax.set_yticks(range(len(buckets)), [f"Seau {b}" for b in buckets], fontsize=8)
    ax.invert_yaxis()
    ax.set_xticks([1, 10, 20, 25, 30, 40, 52])
    ax.set_xlabel("Point de temps (semaine de compostage)")
    ax.set_title("Figure 2. Échantillons de compost séquencés par seau et par semaine, "
                 "colorés par saison de prélèvement", loc="left")
    handles = [plt.Rectangle((0, 0), 1, 1, color=SEASON_COLORS[k]) for k in seasons]
    handles.append(plt.Rectangle((0, 0), 1, 1, color="white", ec=GRAY_MID))
    ax.legend(handles, seasons + ["Pas d'échantillon"], frameon=False, ncol=5,
              loc="upper left", bbox_to_anchor=(0, -0.13), fontsize=9)
    for sp in ax.spines.values():
        sp.set_visible(False)
    fig.savefig(out / "fig2_sampling_coverage_season.png")
    plt.close(fig)


def fig_physchem(seq, out):
    """Petits multiples : mediane et intervalle interquartile entre seaux, par semaine."""
    s = seq.dropna(subset=["Composting Time Point"])
    fig, axes = plt.subplots(len(NUMERIC_VARS), 1, figsize=(9, 12), sharex=True)
    for ax, (col, label) in zip(axes, NUMERIC_VARS.items()):
        g = s.groupby("Composting Time Point")[col]
        med, q1, q3 = g.median(), g.quantile(0.25), g.quantile(0.75)
        ax.fill_between(med.index, q1, q3, color=BLUE, alpha=0.18, linewidth=0)
        ax.plot(med.index, med.values, color=BLUE, linewidth=2)
        ax.set_ylabel(label, fontsize=9)
        ax.grid(axis="y", color=GRAY_LIGHT, linewidth=0.8)
        ax.set_axisbelow(True)
    axes[-1].set_xlabel("Point de temps (semaine de compostage)")
    axes[-1].set_xlim(1, 52)
    axes[0].set_title("Figure 3. Variables physico-chimiques au cours du compostage\n"
                      "(ligne : médiane entre seaux ; bande : 1er-3e quartile)", loc="left")
    fig.savefig(out / "fig3_physicochemical_over_time.png")
    plt.close(fig)


def fig_missing(t3, out):
    d = t3.sort_values("pct_manquant")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.barh(range(len(d)), d["pct_manquant"], color=BLUE, height=0.65)
    for i, v in enumerate(d["pct_manquant"]):
        ax.text(v + 1, i, f"{v:.0f} %", va="center", fontsize=8, color=TEXT2)
    ax.set_yticks(range(len(d)), d.index, fontsize=9)
    ax.set_xlim(0, 110)
    ax.set_xlabel("Valeurs manquantes (% des échantillons de compost séquencés)")
    ax.set_title("Figure 4. Valeurs manquantes par variable", loc="left")
    fig.savefig(out / "fig4_missing_values.png")
    plt.close(fig)


def fig_temp_vs_ambient(seq, out):
    s = seq.dropna(subset=["Compost Temp C", "Average Ambient Temp"])
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.scatter(s["Average Ambient Temp"], s["Compost Temp C"], s=14, color=BLUE,
               alpha=0.45, edgecolors="none")
    lim = [0, 40]
    ax.plot(lim, lim, color=GRAY_MID, linewidth=1, linestyle="--")
    ax.text(34, 31, "y = x", color=TEXT2, fontsize=8)
    ax.axhline(45, color=ORANGE, linewidth=1)
    ax.text(1, 46, "Seuil thermophile approx. 45 °C", color=TEXT2, fontsize=8)
    r = s[["Average Ambient Temp", "Compost Temp C"]].corr(method="spearman").iloc[0, 1]
    ax.text(1, 37, f"Spearman rho = {r:.2f}, n = {len(s)}", fontsize=9, color=TEXT)
    ax.set_xlim(lim)
    ax.set_ylim(0, 50)
    ax.set_xlabel("Température ambiante moyenne (°C)")
    ax.set_ylabel("Température du compost (°C)")
    ax.set_title("Figure 5. Le compost suit la température ambiante\n"
                 "et ne devient jamais thermophile", loc="left")
    fig.savefig(out / "fig5_compost_vs_ambient_temp.png")
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    path, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    df = load_metadata(path)
    t1, t2, t3, t4, t5, seq = tables(df, out)
    fig_sample_types(t1, out)
    fig_coverage(seq, out)
    fig_physchem(seq, out)
    fig_missing(t3, out)
    fig_temp_vs_ambient(seq, out)
    print(f"{len(df)} échantillons lus, {len(seq)} échantillons de compost séquencés.")
    print(f"Résultats écrits dans {out}/")


if __name__ == "__main__":
    main()
