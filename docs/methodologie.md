# Méthodologie

Cette note détaille les formules utilisées par les scripts. Elle complète le README sans reprendre les résultats empiriques.

## 1. Modèle et notations

Pour la mère *i*, `D` désigne `morekids` (plus de deux enfants), `Y` un résultat (`worked`, `weeks` ou `hours`), `X` le vecteur de contrôles (constante, `age`, `agesq`, `agefstm`, `educ`, `black`, `hispan`), `S` la variable `samesex` et `T` la variable `multi2nd`. L'équation structurelle est

    Y = X'b + beta D + u,    avec E[u | X] pas nécessairement nulle conditionnellement à D.

`beta` est le coefficient d'intérêt. Les MCO sont biaisés si `D` est corrélée à `u`, par exemple lorsque les mères qui ont un troisième enfant diffèrent par des déterminants inobservés de l'activité. Les instruments sont `S` et `T`, avec le premier étage

    D = X'a + pi_S S + pi_T T + v.

## 2. Conditions d'identification

Pour un instrument binaire `Z`, le coefficient IV identifie un effet moyen local (LATE) sous quatre conditions (Imbens et Angrist, 1994) : indépendance de `Z` vis-à-vis des résultats et des traitements potentiels conditionnellement à `X`, exclusion (`Z` n'affecte `Y` qu'à travers `D`), pertinence (`Z` modifie `D`) et monotonie (absence de défieurs). Ici :

- `samesex` : le sexe des deux premiers enfants est quasi aléatoire, mais l'exclusion peut échouer si la composition par sexe agit sur l'activité par d'autres canaux que la taille de la famille (par exemple les coûts de garde ou la composition du ménage).
- `multi2nd` : une naissance gémellaire accroît mécaniquement la taille de la famille (conformité à sens unique dans la simulation), mais les naissances gémellaires sont corrélées à des caractéristiques maternelles, et une naissance gémellaire peut alourdir la charge d'éducation au-delà de l'enfant supplémentaire. Le script 03 présente l'équilibre des covariables observées pour les deux instruments.

Aucune de ces conditions ne peut être testée directement. Les tests d'équilibre ne portent que sur l'indépendance vis-à-vis des covariables observées.

## 3. Estimands

Avec un seul instrument `j`, l'estimateur IV converge vers l'effet local `beta_j` des compliers de `j`. Les compliers de `samesex` (familles qui ont un troisième enfant seulement si les deux premiers sont du même sexe) et ceux de `multi2nd` (familles qui n'auraient pas eu de troisième enfant sans naissance gémellaire) forment des sous-populations différentes. Si les effets sont hétérogènes, `beta_S` et `beta_T` diffèrent dans la population même lorsque les deux instruments sont valides.

Après projection des contrôles `X`, soit `R = (S, T)` les instruments résiduels, `m = E[R D]`, `q = E[R Y]` et `pi = E[R R']^-1 m`. Alors `beta_j = q_j / m_j` et la limite du 2SLS conjoint est

    beta_2SLS = pi'q / pi'm = somme_j w_j beta_j,    w_j = pi_j m_j / (pi'm).

L'estimand du 2SLS conjoint est donc une combinaison pondérée des estimands à un instrument. C'est un paramètre causal pour un mélange particulier de groupes de compliers, pas nécessairement l'effet pour l'un ou l'autre groupe. Le script `R/04_iv_estimations.R` fournit `pi`, `m`, `beta_j`, les poids et la reconstruction `somme_j w_j beta_j`, qui égale le coefficient 2SLS à l'arrondi près (`results/tables/late_weights.csv`).

## 4. Estimateurs

Toutes les variances sont robustes à l'hétéroscédasticité.

**2SLS (`iv_hc1`).** Soit `Z` la matrice des contrôles et instruments et `Xh` les régresseurs ajustés du premier étage. On a `b = (Xh'X)^-1 Xh'y`, le résidu `u = y - X b` calculé avec `D` observée, et

    V = n/(n-K) (Xh'X)^-1 [somme u_i^2 xh_i xh_i'] (X'Xh)^-1.

**GMM en deux étapes (`gmm_two_step`).** Les conditions de moments sont `E[z_i u_i] = 0`. La première étape est le 2SLS. La seconde utilise la matrice de pondération `W = S^-1`, avec `S = (1/n) somme u_i^2 z_i z_i'` calculée à partir des résidus de la première étape (non centrée). La statistique de Hansen est `J = n g'Wg`, où `g` désigne les moments empiriques de la seconde étape. Elle suit asymptotiquement un khi-deux à `L - K` degrés de liberté si le modèle est bien spécifié. Aucune correction de petit échantillon de type Windmeijer n'est appliquée.

Deux variances sont calculées. `V_spec = (Gamma'W Gamma)^-1 / n` est valide lorsque les moments sont vérifiés. `V_robust` est la variance de l'estimateur sans supposer `E[z u] = 0` : elle provient de la fonction d'influence de la condition du premier ordre, avec les contributions des moments, de `Gamma = E[z x']` et de la matrice de pondération estimée, qui dépend elle-même de l'estimateur 2SLS de la première étape (voir Hall et Inoue, 2003, sur le GMM mal spécifié). La formule a été vérifiée numériquement sur les données empiriques par une seconde implémentation (écart sur la matrice de variance inférieur à 2e-8).

**Statistique de Sargan.** `n` fois le R carré non centré de la régression du résidu 2SLS sur `Z`. Elle n'est valide que sous homoscédasticité conditionnelle.

**Égalité des deux estimations IV (`equality_test`).** Avec deux instruments et un régresseur endogène, `L - K = 1`. Les deux estimations exactement identifiées sont comparées par un test de Wald dont la covariance utilise les fonctions d'influence conjointes, chaque estimateur avec son propre résidu. Avec le résidu commun du 2SLS, la même statistique de Wald est égale à la statistique de Hansen `J`. Le script fournit les deux, et elles coïncident numériquement. Dans ce cadre, `J` est donc un test de `beta_S = beta_T`. Un rejet peut provenir d'effets locaux hétérogènes ou d'une violation de l'exclusion, et le test ne les distingue pas. Un non-rejet n'est informatif qu'au regard de la puissance : `instrument_equality_test.csv` donne la différence minimale détectable avec une puissance de 80 % (`mde80`).

**Test d'endogénéité (`control_function_test`).** Coefficient du résidu du premier étage dans l'équation de résultat, avec variance robuste. Il hérite des hypothèses de validité des instruments utilisés.

**Test de Koenker et conditionnement.** `koenker_test` régresse le carré du résidu 2SLS sur les instruments non constants. `moment_conditioning` donne les valeurs propres de `S` avec les colonnes d'instruments réduites à variance unité, un diagnostic de la matrice de pondération.

## 5. Conception de la simulation Monte Carlo

Les 31 857 lignes de contrôles sont fixées. À chaque réplication, les instruments, un type latent et le résultat sont retirés.

**Types.** `G` prend les valeurs AT (toujours traité), CS (complier vis-à-vis de `samesex`) et NT (jamais traité), avec `P(G = AT | x) = expit(c'a + a0)` et `P(G dans {AT, CS} | x) = expit(c'a + a0 + gc)`, `gc > 0`. `S ~ Bernoulli(p_S)` et `T | x ~ Bernoulli(expit(c'theta))` sont indépendants de `G` conditionnellement à `x`. Le traitement est `D = T + (1 - T)[1{G = AT} + 1{G = CS} S]`.

**Calibrage.** `theta` provient d'un logit de `multi2nd` dont la constante est ajustée pour que le nombre attendu de naissances gémellaires soit égal aux 276 observées. La pente `a` provient d'un logit de `morekids` sur les contrôles et `samesex` parmi les naissances non gémellaires, et `(a0, gc)` sont résolus pour reproduire `P(D = 1)` et le coefficient du premier étage de `samesex`. La constante du résultat reproduit la moyenne de `worked`, et la constante du type toujours traité est résolue pour que le coefficient MCO de population égale le coefficient MCO empirique (-0,1417). `results/simulation/design_checks.csv` liste les contrôles de calibrage et leurs tolérances.

**Résultat.**

    Y = beta0 + x'delta + kappa_G(x) + tau_G D + gamma T + eps.

- Résultat gaussien : `eps ~ N(0, sigma^2 exp(etaT T) / normT)`, normalisé pour que la variance moyenne soit `sigma^2`.
- Résultat binaire : `Y(d, t) = 1{U <= p(d, t)}` avec `U` uniforme et `p` tronquée à [0,01 ; 0,99]. Les effets sont alors exprimés en probabilité.

**Constantes de types orthogonalisées.** Avec des constantes `kappa_G` fixes, la moyenne `somme_G P(G | x) kappa_G` n'est pas linéaire en les contrôles, et la condition de moment de `multi2nd` n'est vérifiée qu'approximativement. Le schéma utilise `kappa_G(x) - kbar(x) + P_c[kbar](x)`, où `kbar(x) = somme_G P(G | x) kappa_G` et `P_c` est la projection linéaire sur les contrôles. Le terme ajouté est commun à tous les types : les écarts entre types (source de l'endogénéité) sont inchangés, tandis que la moyenne sur les types devient linéaire et `beta_T*` égale exactement `tau` lorsque `gamma = 0`. La version à constantes fixes est conservée comme configuration de sensibilité `A_kcst` ; son écart est d'environ 1,8e-6.

**Configurations (27).**

| Groupe | Identifiants | Paramètre modifié |
|---|---|---|
| A | `A` | référence : instruments valides, effet homogène |
| B | `B_005`, `B_011`, `B_020`, `B_030` | hétérogénéité `Delta` des effets locaux (0,05 à 0,30) |
| C+ | `Cp_0.01`, `Cp_0.027`, `Cp_0.054`, `Cp_0.1`, `Cp_0.15` | effet direct des jumeaux `gamma > 0` (exclusion violée) |
| C- | `Cm_0.027`, `Cm_0.054`, `Cm_0.1` | `gamma < 0` |
| D1 | `D1` | résultat binaire |
| D2 | `D2_0.5`, `D2_1`, `D2_2` | hétéroscédasticité `etaT` |
| sensibilité | `A_kcst` | constantes de types fixes |
| E3 | `Cl_h_011`, `Cl_h_020`, `Cl_h_030`, `B_D1_011`, `Cd_D1_011`, `Cl_D1_011`, `B_D1_030`, `Cd_D1_030`, `Cl_D1_030` | paires hétérogénéité (B) et violation de l'exclusion (C) appariées sur `d*` ou sur la non-centralité `lambda` de Hansen |

**Limites exactes.** Pour chaque configuration, les limites des estimateurs (`beta_S*`, `beta_T*`, `beta_2SLS*`, `beta_GMM*`), leurs erreurs-types asymptotiques, `d* = beta_T* - beta_S*`, la non-centralité de Hansen `lambda = n d*^2 / Var(d_hat)` et la puissance prédite `P(chi2(1, lambda) > 3,84)` sont calculées en énumérant les 12 cellules `(S, T, G)` pour chaque ligne de contrôles, sans erreur de simulation (`exact_estimands.csv`).

**Évaluation.** Pour chaque estimateur et chaque configuration, le biais est mesuré par rapport à la pseudo-vraie valeur de l'estimateur (précision à distance finie) et par rapport à une cible structurelle (`tau` lorsqu'elle existe ; `tau_CS` pour `samesex` ; l'effet moyen des compliers pour `multi2nd` ; pas de cible pour les estimateurs conjoints en présence d'hétérogénéité). Autres statistiques : écart-type empirique, RMSE, rapport de l'erreur-type estimée moyenne à l'écart-type empirique, couverture de l'intervalle à 95 % avec son erreur-type Monte Carlo, et taux de rejet des tests de Hansen, de Sargan et d'égalité. Les réplications en échec sont comptées et leurs causes tabulées. Une configuration avec plus de 1 % d'échecs serait signalée comme non interprétable.

**Nombres aléatoires.** Le générateur est L'Ecuyer-CMRG, avec un flux par configuration et un sous-flux par réplication (graine 20261122). Les résultats ne dépendent pas du nombre de processus, et un contrôle au début de `R/07_monte_carlo_simulations.R` vérifie que des graines égales donnent des résultats égaux quel que soit l'ordre d'exécution.
