# Données

L'analyse utilise la base `labsup`, un échantillon de 31 857 mères extrait des données d'Angrist et Evans (1998). Le fichier n'est pas redistribué dans ce dépôt : il provient des données associées à un manuel publié et ses conditions de redistribution ne sont pas énoncées de façon à permettre sa copie ici.

## Origine

La base est distribuée dans le package R `wooldridge` (CRAN, licence GPL-3 pour le package) sous le nom `labsup`. Sa documentation la décrit comme un sous-ensemble des données sur les mères noires ou hispaniques utilisées par Angrist et Evans (1998), tiré des jeux de données de Wooldridge, *Introductory Econometrics: A Modern Approach*.

## Deux façons de la fournir

1. Installer le package. Le script `R/01_data_preparation.R` lit alors la base directement :

   ```r
   install.packages("wooldridge")
   ```

2. Ou enregistrer le data frame dans `data/raw/labsup.RData`, avec un seul objet nommé `labsup` :

   ```r
   labsup <- wooldridge::labsup
   save(labsup, file = "data/raw/labsup.RData")
   ```

Lorsque `data/raw/labsup.RData` existe, il est prioritaire sur le package.

## Structure attendue

`R/01_data_preparation.R` s'arrête avec un message explicite si l'un des contrôles suivants échoue :

| Contrôle | Valeur attendue |
|---|---|
| Nombre de lignes | 31 857 |
| Valeurs manquantes dans les variables d'analyse | 0 |
| Secondes naissances gémellaires (`multi2nd = 1`) | 276 |
| `agesq` | égal à `age^2` |
| `weeks` et `hours` | nuls exactement lorsque `worked = 0` |
| `samesex` | égal à 1 lorsque `boy1st` et `boy2nd` coïncident |

Les résultats des contrôles sont écrits dans `results/tables/data_checks.csv`.

## Variables utilisées

| Variable | Signification |
|---|---|
| `morekids` | 1 si la mère a plus de deux enfants |
| `samesex` | 1 si les deux premiers enfants sont du même sexe |
| `multi2nd` | 1 si la seconde naissance est multiple (jumeaux) |
| `worked` | 1 si la mère a travaillé contre rémunération l'année précédant l'enquête |
| `weeks` | semaines travaillées par an |
| `hours` | heures travaillées par semaine |
| `age`, `agesq` | âge de la mère et son carré |
| `agefstm` | âge à la première naissance |
| `educ` | années d'études |
| `black`, `hispan` | indicatrices de groupe de la mère |
| `boy1st`, `boy2nd` | 1 si le premier (second) enfant est un garçon |

Les autres variables de `labsup` ne sont pas utilisées.

## Fichiers générés

`R/01_data_preparation.R` écrit `data/processed/sample.rds` (les 14 variables ci-dessus). Tout le contenu de `data/processed/` est recréé par les scripts et exclu du suivi de version.
