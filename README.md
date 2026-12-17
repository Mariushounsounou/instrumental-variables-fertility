# Variables instrumentales et effet de la fécondité sur l'activité professionnelle des mères

Ce dépôt présente une étude économétrique de l'effet causal d'un troisième enfant sur l'activité professionnelle des mères. L'effet est estimé avec deux instruments : la composition par sexe des deux premiers enfants (`samesex`) et une naissance gémellaire à la seconde naissance (`multi2nd`). L'étude compare les MCO, les estimateurs IV à un instrument, le 2SLS conjoint et le GMM en deux étapes, examine les diagnostics qui les accompagnent, et s'appuie sur une simulation Monte Carlo de 27 configurations pour documenter le comportement des estimateurs et des tests lorsque les instruments sont valides, lorsque les effets locaux diffèrent et lorsque l'exclusion est violée.

La partie empirique suit Angrist et Evans (1998). La simulation constitue la contribution propre du travail. Le rapport complet du devoir (45 pages) est disponible dans [docs/rapport_variables_instrumentales.pdf](docs/rapport_variables_instrumentales.pdf).

## 1. Question de recherche

Les mères qui ont plus d'enfants travaillent en moyenne moins, mais cette relation n'est pas causale en soi. Des facteurs inobservés comme les préférences, la santé ou les perspectives sur le marché du travail peuvent influencer à la fois la décision d'avoir un troisième enfant et celle de travailler. La question est de savoir de combien un troisième enfant modifie la probabilité qu'une mère travaille, et si les instruments disponibles permettent d'identifier cet effet de façon crédible.

Le résultat principal est `worked`, la probabilité de travailler contre rémunération. Les variables `weeks` (semaines travaillées par an) et `hours` (heures par semaine) sont secondaires et servent à vérifier que les conclusions ne dépendent pas du résultat choisi. Comme elles sont nulles exactement lorsque `worked = 0`, elles combinent la décision de travailler et l'intensité du travail, et aucun modèle de ce mélange n'est estimé.

## 2. Cadre économétrique

Soit `D` la variable `morekids` (1 si la mère a plus de deux enfants), `Y` un résultat et `X` un vecteur de contrôles (âge, âge au carré, âge à la première naissance, éducation, indicatrices pour les mères noires et hispaniques). L'équation structurelle est

```
Y = X'b + beta * D + u
```

Les MCO sont non convergents pour `beta` lorsque `D` est corrélée à `u`. Deux instruments sont disponibles :

- `samesex` : les deux premiers enfants sont du même sexe. Les parents de deux enfants de même sexe ont plus souvent un troisième enfant.
- `multi2nd` : la seconde naissance est multiple, ce qui accroît mécaniquement la taille de la famille.

Chaque instrument doit être pertinent, indépendant des résultats potentiels conditionnellement à `X`, n'affecter `Y` qu'à travers `D`, et déplacer `D` dans le même sens pour tous (monotonie). Avec un instrument binaire, le coefficient IV est alors un effet moyen local pour les mères dont la taille de famille réagit à cet instrument (Imbens et Angrist, 1994). L'indépendance et l'exclusion ne peuvent pas être testées directement. L'équilibre des covariables observées (script 03) et la comparaison des deux instruments (script 05) n'apportent que des indications indirectes.

## 3. Stratégie empirique

1. **MCO et formes réduites.** MCO du résultat sur `morekids`, et régressions du résultat sur chaque instrument, avec erreurs-types HC1.
2. **IV à un instrument.** Une estimation par instrument. Elles visent des sous-populations de compliers différentes : les mères dont la taille de famille dépend de la composition par sexe, et celles qui n'auraient pas eu de troisième enfant sans naissance gémellaire. Si les effets sont hétérogènes, les deux estimands diffèrent dans la population même lorsque les deux instruments sont valides.
3. **2SLS conjoint.** Avec les deux instruments, la limite du 2SLS est une combinaison pondérée des deux estimands, `beta_2SLS = w_S * beta_S + w_T * beta_T`, avec des poids `w_j = pi_j * m_j / (pi'm)` qui dépendent du premier étage et de la covariance de chaque instrument avec `D` (`results/tables/late_weights.csv`). C'est un paramètre causal pour ce mélange de groupes, qui n'est pas nécessairement l'effet pour l'un ou l'autre groupe.
4. **GMM en deux étapes.** Pondération efficace par l'inverse de la matrice de covariance des moments non centrée. La statistique de Hansen teste la restriction de suridentification. Deux variances sont calculées : la variance usuelle, valide si les conditions de moments tiennent, et une variance qui reste valide lorsqu'elles ne tiennent pas ([docs/methodologie.md](docs/methodologie.md), section 4).
5. **Tests de spécification.** F robustes du premier étage ; équilibre des covariables observées ; tests de Hansen et de Sargan ; test d'égalité des deux estimations IV ; test d'endogénéité par fonction de contrôle ; test de Koenker.

Avec deux instruments et un régresseur endogène, la statistique de Hansen est numériquement identique à un test de Wald d'égalité des deux estimations à un instrument (le script fournit les deux). Un rejet peut donc refléter des effets locaux hétérogènes ou une violation de l'exclusion, et le test ne permet pas de les distinguer. Les formules sont détaillées dans [docs/methodologie.md](docs/methodologie.md).

## 4. Données

L'échantillon est la base `labsup` (31 857 mères), un sous-ensemble des données d'Angrist et Evans (1998) distribué dans le package R `wooldridge`. Le fichier n'est pas inclus dans le dépôt, ses conditions de redistribution n'étant pas clairement énoncées. [data/README.md](data/README.md) explique comment l'obtenir, la structure attendue par les scripts et les contrôles effectués au chargement.

Dans l'échantillon, 49,1 % des mères ont plus de deux enfants, 59,0 % ont travaillé, 276 mères ont eu une seconde naissance gémellaire (0,87 %) et 50,3 % ont deux enfants de même sexe. Les statistiques descriptives sont dans `results/tables/descriptive_statistics.csv`.

## 5. Étude Monte Carlo

La simulation répond à trois questions. Les erreurs-types et les intervalles de confiance des estimateurs ont-ils la bonne couverture ? Comment se comportent les tests de Hansen et de Sargan sous l'hypothèse nulle ? Que détectent-ils lorsque les deux instruments ne sont pas valides, et peuvent-ils distinguer les deux causes d'un rejet ?

**Processus générateur.** Les 31 857 lignes de contrôles sont fixées. Chaque réplication redessine `samesex`, `multi2nd`, un type latent de conformité (toujours traité, complier vis-à-vis de `samesex`, jamais traité) et le résultat. Les probabilités sont calibrées sur l'échantillon réel : le nombre attendu de naissances gémellaires est 276, `P(D = 1)` et le premier étage de `samesex` reproduisent les données, et le coefficient MCO de population égale le coefficient MCO empirique (-0,142), ce qui reproduit la sélection dans le traitement. L'effet cible est `tau = -0,106`, l'estimation 2SLS conjointe sur `worked`. Les constantes de types sont orthogonalisées afin que la condition de moment de `multi2nd` tienne exactement sous l'hypothèse nulle ([docs/methodologie.md](docs/methodologie.md), section 5).

**Configurations.** 27 configurations, 5 000 réplications chacune.

| Groupe | Écart par rapport à la référence |
|---|---|
| A | aucun (instruments valides, effet homogène) |
| B | effets locaux différents selon les types (`Delta` de 0,05 à 0,30) |
| C | effet direct des jumeaux sur le résultat, positif ou négatif (`gamma`) : l'exclusion échoue |
| D1, D2 | résultat binaire ; variance liée aux naissances gémellaires (`etaT`) |
| E3 | paires de configurations B et C appariées sur la non-centralité de Hansen |
| sensibilité | constantes de types fixes au lieu d'orthogonalisées |

**Évaluation.** Pour chaque estimateur et chaque configuration : biais par rapport à la pseudo-vraie valeur (la limite en probabilité exacte, calculée par énumération sans erreur de simulation) et par rapport à une cible structurelle, écart-type empirique, RMSE, rapport de l'erreur-type estimée moyenne à l'écart-type empirique, et couverture à 95 %. Pour les tests : taux de rejet de Hansen, de Sargan et du test d'égalité, comparés à la prédiction asymptotique `P(chi2(1, lambda) > 3,84)`.

## 6. Résultats principaux

Tous les chiffres ci-dessous proviennent de `results/`.

### Estimations empiriques

Effet de `morekids` sur `worked`, contrôles de référence (n = 31 857) :

| Estimateur | Estimation | Erreur-type robuste |
|---|---|---|
| MCO | -0,142 | 0,006 |
| IV, `samesex` seul | -0,184 | 0,092 |
| IV, `multi2nd` seul | -0,079 | 0,055 |
| 2SLS conjoint | -0,106 | 0,047 |
| GMM conjoint | -0,107 | 0,047 |

![Estimations](results/figures/estimates_comparison.png)

- Les deux instruments sont pertinents. Les statistiques F robustes du premier étage valent 121 pour `samesex` et 2 074 pour `multi2nd`. Le R carré partiel est faible (0,4 % et 1,1 %).
- Les poids du 2SLS conjoint sont 0,26 pour `samesex` et 0,74 pour `multi2nd`.
- La statistique de Hansen vaut 0,97 (p = 0,33). Les deux estimations à un instrument diffèrent de 0,105 (erreur-type 0,107, p = 0,33). La différence minimale détectable avec une puissance de 80 % est 0,30 : ce non-rejet n'exclut donc pas des écarts de la taille des estimations ponctuelles elles-mêmes.
- L'équilibre est acceptable pour `samesex`. Pour `multi2nd`, les différences standardisées des indicatrices des mères noires et hispaniques sont d'environ 0,2 en valeur absolue (p ajustée de Holm = 0,009), et le test conjoint sur les covariables observées rejette à 5 % (p = 0,039). Les naissances gémellaires ne sont donc pas indépendantes des caractéristiques maternelles observées, ce qui fragilise l'hypothèse d'indépendance pour cet instrument.
- Les tests par fonction de contrôle ne rejettent pas l'exogénéité de `morekids` (p entre 0,25 et 0,64 pour `worked`). Compte tenu des erreurs-types, cela ne prouve pas que les MCO soient sans biais.
- Pour `weeks` et `hours`, le 2SLS conjoint donne -5,39 semaines (erreur-type 2,11) et -4,04 heures (erreur-type 1,83) ; les p-values de Hansen sont 0,99 et 0,60.

Ces résultats sont des associations statistiques estimées sous les hypothèses ci-dessus. Ils n'établissent pas que ces hypothèses sont vérifiées.

### Monte Carlo

![Puissance du test de Hansen](results/figures/mc_hansen_power.png)

- **L'inférence est bien calibrée lorsque le modèle est correctement spécifié.** La couverture de l'intervalle à 95 % est comprise entre 94,0 % et 95,4 % pour le 2SLS conjoint, et entre 94,4 % et 95,4 % pour le GMM conjoint avec variance robuste, dans les 27 configurations. Le rapport de l'erreur-type moyenne à l'écart-type empirique est compris entre 0,97 et 1,01 pour le 2SLS. Aucune des 135 000 réplications n'a échoué.
- **Le test de Hansen a la bonne taille et suit sa puissance asymptotique.** Le taux de rejet de la configuration A est 4,7 % (tolérance Monte Carlo de 0,6 point). Dans les configurations mal spécifiées, les taux de rejet empiriques restent à moins de 1,8 point de la prédiction du khi-deux non centré.
- **Le test ne distingue pas l'hétérogénéité d'une violation de l'exclusion.** À non-centralité égale, une configuration à effets locaux hétérogènes (`B_030`) et une configuration à effet direct des jumeaux (`Cl_h_030`) rejettent dans 74,4 % et 73,2 % des cas.
- **Un non-rejet laisse subsister un biais important.** Dans `Cp_0.054`, un effet direct des jumeaux de 0,054 déplace la limite du 2SLS conjoint à -0,029 pour une cible de -0,106 (biais de 0,076). Le test de Hansen ne rejette que dans 16,4 % des réplications, et l'intervalle nominal à 95 % contient la cible dans 64 % d'entre elles.
- **Avec des effets hétérogènes, les estimateurs conjoints n'ont pas de cible unique.** Dans `B_030`, les limites à un instrument sont -0,106 (`samesex`) et 0,177 (`multi2nd`), et la limite du 2SLS conjoint est 0,104, une combinaison des deux.
- **Le test de Sargan n'est pas robuste à une hétéroscédasticité liée aux jumeaux.** Avec `etaT = 2`, son taux de rejet sous l'hypothèse nulle est 21,2 %, contre 4,6 % pour Hansen. Le GMM y est aussi plus précis que le 2SLS (écart-type empirique 0,080 contre 0,112).
- **La variance qui suppose une bonne spécification peut sous-couvrir.** Dans les configurations à résultat binaire à plus forte non-centralité, sa couverture tombe à 92,4 %, alors que la variance robuste reste entre 94,4 % et 95,4 %.

Les résultats par configuration figurent dans `results/simulation/estimator_performance.csv` et `test_performance.csv`.

## 7. Structure du dépôt

```
R/
  00_setup.R                     configuration, chemins, constantes
  01_data_preparation.R          chargement et contrôle de labsup
  02_descriptive_analysis.R      statistiques descriptives
  03_instrument_diagnostics.R    premier étage et équilibre des covariables
  04_iv_estimations.R            MCO, formes réduites, IV, 2SLS, tests d'endogénéité, poids
  05_gmm_estimation.R            GMM, Hansen et Sargan, test d'égalité, Koenker
  06_monte_carlo_design.R        calibrage, configurations, limites exactes
  07_monte_carlo_simulations.R   réplications
  08_simulation_results.R        synthèses et figures
  functions/                     estimateurs, diagnostics, code de simulation
data/                            consignes sur les données (README.md) ; fichiers bruts et traités non suivis
results/
  tables/                        tableaux empiriques (CSV)
  figures/                       figures (PNG)
  simulation/                    conception, limites exactes et synthèses Monte Carlo (CSV)
docs/                            methodologie.md, references.md, rapport du devoir (PDF)
```

## 8. Configuration requise

- R 4.3 ou plus récent. Les résultats de référence de `results/` ont été produits avec R 4.3.3.
- Indispensables : R de base et le package `parallel`, fourni avec R.
- Facultatifs : `ggplot2` (figures ; version 3.4.4 utilisée pour les figures du dépôt) et `wooldridge` (lecture de `labsup` sans fichier local). Sans `ggplot2`, les scripts s'exécutent et ignorent les figures.

Les scripts n'installent aucun package.

## 9. Reproductibilité

Exécuter les scripts depuis la racine du dépôt, dans cet ordre :

```bash
Rscript R/01_data_preparation.R
Rscript R/02_descriptive_analysis.R
Rscript R/03_instrument_diagnostics.R
Rscript R/04_iv_estimations.R
Rscript R/05_gmm_estimation.R
Rscript R/06_monte_carlo_design.R
MC_CORES=2 Rscript R/07_monte_carlo_simulations.R
Rscript R/08_simulation_results.R
```

Fournir d'abord les données (voir [data/README.md](data/README.md)). Les scripts 01 à 06 et 08 s'exécutent en quelques secondes. Le script 07, avec 5 000 réplications et 27 configurations, a duré environ 75 minutes avec deux processus (3,5 à 4,5 minutes par configuration). Les configurations terminées sont enregistrées dans `data/processed/replications/` et réutilisées. Options :

- `MC_CORES` : nombre de processus. Les résultats n'en dépendent pas.
- `MC_REPS` : nombre de réplications par configuration (5 000 par défaut).
- `MC_CELLS` : identifiants de configurations séparés par des virgules, par exemple `MC_CELLS=A,B_030`. Passer la même valeur au script 08.

**Vérifications effectuées.** Les scripts ont été exécutés intégralement. Les tableaux empiriques coïncident avec les sorties de l'analyse initiale du devoir à 2e-9 près en valeur relative (coefficients, erreurs-types, statistiques de test, p-values). La simulation complète (27 configurations, 5 000 réplications) a été rejouée et reproduit l'exécution initiale : couvertures et taux de rejet sont identiques, et les moyennes, écarts-types et limites exactes diffèrent d'au plus 5e-10. La variance GMM sans hypothèse de bonne spécification a été confrontée à une seconde implémentation de la même formule (écart sur la matrice de variance inférieur à 2e-8).

## 10. Limites

- L'indépendance et l'exclusion des instruments sont des hypothèses. L'équilibre sur les covariables observées ne renseigne que sur les variables observées, et l'instrument gémellaire présente un déséquilibre sur les indicatrices des mères noires et hispaniques.
- Les estimations à un instrument et conjointes identifient des effets pour des groupes de compliers différents. Les coefficients 2SLS et GMM conjoints ne doivent être lus ni comme l'effet pour toute la population ni comme l'effet pour l'un des groupes de compliers.
- Le test d'égalité et le test de Hansen ne séparent pas l'hétérogénéité des effets d'une exclusion invalide. Dans cet échantillon, la différence minimale détectable entre les deux estimations IV (0,30 sur `worked`) dépasse chacune des deux estimations, de sorte qu'un non-rejet apporte peu d'information.
- Seules 276 mères ont eu une seconde naissance gémellaire : les estimations de `multi2nd` reposent sur un petit groupe. La simulation redessine le nombre de jumeaux à chaque réplication (moyenne 276, 5e au 95e percentile : 248 à 305) et ne montre ni échec ni sous-couverture, mais cela concerne les plans simulés. Des analyses par sous-groupes de l'échantillon réel s'appuieraient sur bien moins de naissances gémellaires.
- La matrice de pondération du GMM en deux étapes est mal conditionnée dans l'échantillon réel (nombres de conditionnement entre 6e5 et 7,3e5 selon les spécifications pour la matrice des moments réduite). Les estimations GMM et 2SLS restent néanmoins très proches.
- Le plan Monte Carlo est calibré sur cet échantillon et sur un résultat précis (`worked`). Les conclusions décrivent le comportement des estimateurs dans ces configurations et ne s'étendent pas automatiquement à d'autres plans. La correction de petit échantillon de Windmeijer (2005) n'est pas appliquée.
- Les variables `weeks` et `hours` sont nulles pour les mères qui ne travaillent pas, et aucun modèle de cette censure n'est estimé.

## 11. Références

La liste complète figure dans [docs/references.md](docs/references.md). Principales sources :

- Angrist, J. D. et Evans, W. N. (1998). Children and their parents' labor supply: evidence from exogenous variation in family size. *American Economic Review*, 88(3), 450-477.
- Hall, A. R. et Inoue, A. (2003). The large sample behaviour of the generalized method of moments estimator in misspecified models. *Journal of Econometrics*, 114(2), 361-394.
- Hansen, L. P. (1982). Large sample properties of generalized method of moments estimators. *Econometrica*, 50(4), 1029-1054.
- Imbens, G. W. et Angrist, J. D. (1994). Identification and estimation of local average treatment effects. *Econometrica*, 62(2).
- Sargan, J. D. (1958). The estimation of economic relationships using instrumental variables. *Econometrica*, 26(3).

## Licence

Code publié sous licence MIT (voir `LICENSE`). Les données ne font pas partie du dépôt et conservent leurs propres conditions d'utilisation.
