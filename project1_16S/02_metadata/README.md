# Partie 2 — Analyse des métadonnées (projet 1, Gut-to-Soil Axis)

Analyse exploratoire du plan d'étude et des métadonnées, faite avant l'analyse des séquences.

## Reproduire l'analyse

```bash
pip install pandas matplotlib numpy
python metadata_analysis.py gut-to-soil-tutorial-sample-metadata.tsv results/
```

- **Entrée :** `gut-to-soil-tutorial-sample-metadata.tsv`, téléchargé sur [Zenodo](https://zenodo.org/records/15390940). Ce fichier reprend tous les échantillons de `sample-metadata.tsv`, plus 12 réplicats et contrôles. Il correspond aux reads du tutoriel.
- **Versions testées :** Python 3, pandas 3.0.5, matplotlib 3.11.2, numpy 2.5.3.
- **Sorties :** 5 tableaux CSV et 5 figures PNG dans `results/`.

Sauf mention contraire, les analyses portent sur les **818 échantillons de compost séquencés en 16S** (types `Human Excrement Compost` et `Human Excrement Compost Pre-Roll`).

## Plan d'étude

| Élément | Valeur |
| --- | --- |
| Échantillons dans le fichier | 1 660 |
| Échantillons séquencés en 16S | 1 193 |
| Compost séquencé | 818, dans 15 seaux, TP-1 à TP-52 |
| Excréments humains (point de départ) | 52 |
| Références | 119 composts alimentaires, 12 composts de jardin, 41 sols |
| Contrôles de laboratoire | 57 |
| Période de prélèvement du compost | octobre 2021 à août 2023 |

Le **seau 8** n'a que 3 échantillons de compost, aucun n'est séquencé : il est donc absent de l'analyse. Cela explique qu'on compte 15 seaux et non 16.

## Résultats

**Figure 1 — Types d'échantillons.** Les échantillons « Pre-Roll », prélevés avant d'avoir mélangé le seau, ne sont presque jamais séquencés (34 sur 453). La quasi-totalité du compost séquencé est donc du compost prélevé après mélange. Les références (sol, compost alimentaire) sont beaucoup moins nombreuses que les échantillons de compost.

![Figure 1](results/fig1_samples_by_type.png)

**Figure 2 — Couverture temporelle et saison.** Les 15 seaux sont échantillonnés chaque semaine de TP-1 à TP-52, sans trou. En revanche, ils démarrent à des dates différentes : de l'automne 2021 pour la plupart des seaux à juillet 2022 pour les seaux 15 et 16. **Le temps de compostage et la saison sont donc fortement liés** : pour 13 seaux sur 15, les semaines 14 à 26 tombent au printemps et les semaines 27 à 39 en été (tableau 5).

![Figure 2](results/fig2_sampling_coverage_season.png)

**Figure 3 — Variables physico-chimiques.**
- Le pH médian baisse de 7,5 à TP-1 à 4,75 à TP-52 : le compost s'acidifie.
- La température du compost reste entre 7 et 27 °C, avec un pic vers TP-30 à TP-38, c'est-à-dire en été.
- L'humidité mesurée augmente au cours du temps.
- La masse baisse légèrement.

![Figure 3](results/fig3_physicochemical_over_time.png)

**Figure 4 — Valeurs manquantes.** Les mesures sont presque complètes (moins de 5 % de valeurs manquantes). Deux exceptions :
- `Season` est vide pour 84 % des échantillons. On l'a recalculée à partir de la date (saisons météorologiques de l'hémisphère nord).
- `Bulking Material Detail` n'est renseigné que pour les échantillons de matériau structurant. On l'a rattaché à chaque seau (tableau 2).

![Figure 4](results/fig4_missing_values.png)

**Figure 5 — Température du compost et température ambiante.** La température du compost suit la température ambiante (Spearman ρ = 0,89, n = 806) et reste toujours en dessous de 30 °C. Le compostage est donc entièrement mésophile, ce qui confirme la limite soulignée par les auteurs.

![Figure 5](results/fig5_compost_vs_ambient_temp.png)

## Facteurs de confusion, déséquilibres et limites

1. **Temps et saison sont confondus.** Un changement de communauté vers TP-25 à TP-35 peut venir du temps de compostage ou de la chaleur estivale. Les seaux 15 et 16, démarrés en été, sont les seuls à permettre de séparer en partie les deux effets.
2. **Temps et température sont confondus**, puisque la température dépend de la saison (figure 5).
3. **Le matériau structurant varie selon les seaux** (sciure, copeaux de pin, fibre de coco, paille), et change même en cours de route pour certains (seaux 1, 5, 6, 7 et 11). Avec 1 à 7 seaux par matériau, un effet propre au matériau sera difficile à tester.
4. **Les groupes sont déséquilibrés.** On a 818 échantillons de compost contre 52 d'excréments et 41 de sol. Les échantillons de compost successifs d'un même seau ne sont pas indépendants (mesures répétées). Il faudra en tenir compte dans les tests, par exemple avec des permutations par seau ou en comparant des points de temps précis.
5. **L'humidité est peu fiable.** La sonde donne 100 % pour 223 échantillons et 110 % pour un échantillon, ce qui ressemble à une saturation de l'appareil.
6. **Le pH est mesuré par bandelettes**, avec des valeurs souvent arrondies au quart ou au demi-point : c'est une mesure peu précise.
7. **12 personnes différentes ont fait les prélèvements** (participants et auteurs), ce qui peut ajouter de la variabilité.

## Tableaux produits

| Fichier | Contenu |
| --- | --- |
| `table1_samples_by_type.csv` | Échantillons par type, séquencés ou non |
| `table2_buckets.csv` | Par seau : nombre d'échantillons, dates, points de temps, matériau structurant |
| `table3_missing_values.csv` | Valeurs manquantes par variable |
| `table4_physicochemical_summary.csv` | Statistiques descriptives des variables physico-chimiques |
| `table5_season_by_period.csv` | Saison de prélèvement selon la période de compostage |
