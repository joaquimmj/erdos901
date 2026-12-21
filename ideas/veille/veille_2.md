# Veille 2 : propriété B, m(n), problème 901 (21/12/2026)

## À retenir

1. **m(5) >= 41 est annoncé depuis le 14/12/2026** (J. Aziz, <https://github.com/johnaziz23/property-b-41>, commit 1d8270b).
   La première veille l'avait manqué. L'encadrement devient **41 <= m(5) <= 51** si l'on accepte la preuve.
   L'objectif « m(5) >= 38 » (exclure 37 arêtes, v = 19 à 26) est **déjà dépassé**, à tous les ordres.
2. **Recalculé ici** avec un vérificateur écrit depuis l'énoncé, sans exécuter le code de l'auteur : les 8 ordres (21 à 28)
   passent, avec les 8 maxima exacts publiés. Aucune erreur trouvée. Non relu par des pairs.
3. **Asymptotique : rien de nouveau sur l'ordre de grandeur.** Toujours c 2^n sqrt(n/log n) <= m(n) <= C n^2 2^n.
4. **Bornes supérieures : rien sous la table 2 d'Aglave et al.** ; nos valeurs n = 8, 11, 13, 14, 16, 17 restent sans concurrent trouvé.

## m(5) >= 41 : la preuve et notre contrôle

**Réduction.** On identifie deux sommets jamais ensemble. À la fin toutes les paires sont couvertes, donc tout degré est
>= ceil((v-1)/4) ; à v >= 29 il faudrait 29*7 = 203 > 200 incidences. On complète à 40 arêtes distinctes, et à 21 sommets si v < 21.
Restent v = 21 (sans hypothèse de paires) et v = 22 à 28 (paires couvertes).

**Calcul.** Un LP sur les **quadruplets d'arêtes distinctes** (966 types, 14 951 ordonnés). Chaque test est un score de moyenne >= 0
sur un contre-exemple. Une combinaison positive, sommée sur les 24 ordres, est < 0 sur chacun des 966 types : contradiction.

| Famille | Contenu | v |
|---|---|---|
| `c`, `b` | trois arêtes fixées et une classe de coupes : la 4e doit la couvrir ; capacité d'un type de 5-partie | 21 à 28 |
| `point`, `both` | degré minimal et couverture des paires, conditionnés à trois arêtes | 22 à 28 |
| `pair`, `higher`, `v1` | carrés (sommes signées sur les arêtes) enracinés en deux arêtes ou en une arête et une coupe | tous (`higher`, `v1` : 24) |
| `local`, `old`, `guest` | carré × (nombre d'arêtes monochromes − 1), ou carré × (degré − minimum) | tous (`guest` : >= 22) |
| `path`, `panel` | coloration gloutonne : (erreurs aux bouts + pivots − 1) >= 0 pour chaque ordre, multiplié par un carré | 21 à 25 |

**Niveaux de preuve.**
- Énoncés des tests et réduction : relus à la main ici, corrects à mes yeux (point délicat : on moyenne d'abord sur la 4e arête,
  puis le carré apparaît ; ce n'est pas un produit de deux moyennes positives).
- Arithmétique : `check41.py` (fractions exactes, bibliothèque standard, certificats lus comme des données). Les 8 ordres sont
  strictement négatifs et exhaustifs (masse = nombre exact de quadruplets), en 8 à 25 s chacun. Maxima identiques aux leurs.
- Essai de réfutation, `test_covers.py` : sur de **vrais** hypergraphes non 2-coloriables, aucun test ne doit être négatif.
  v = 21, m = 51 : 527 tests sur 527 ; v = 21, m = 57 : 337 sur 527 ; v = 22, m = 69 : 222 sur 403 ; v = 24, m = 76 : 94 sur 428.
  **Aucun négatif.** Contrôle à 12 arêtes (2-coloriable) : 162 négatifs sur 527 à v = 21, 73 sur 115 à v = 28 : l'essai sait détecter.
  Non testé sur de vrais hypergraphes : v = 23 et 25 à 28 (v = 28 : temps dépassé). Un premier contrôle à 51 arêtes ne donnait
  aucun négatif : une seule coloration propre ne se voit pas dans ces moyennes.
- Lean (chez l'auteur) : 138 appels à `native_decide`, donc confiance dans le compilateur. **Non rejoué ici** (plusieurs heures).
  Leurs programmes Python n'ont pas été exécutés non plus : lancement refusé par la protection de la session.

**Commandes** (certificats non recopiés : pas de licence trouvée dans leur dépôt)

    git clone https://github.com/johnaziz23/property-b-41
    python3 -I check41.py property-b-41/review/four 28          # ordres 21 à 28
    python3 -I test_covers.py property-b-41/review/four 21 [control]

**Conséquences pour nos résultats**
- m(5, 17) et m(5, 18) >= 40 (`triples_lp`) sont dépassés : 41 vaut pour tout v.
- m(5, 13) >= 54, m(5, 14) >= 53, m(5, 15) >= 46, m(5, 16) >= 45 restent les meilleures valeurs trouvées (ils n'ont que 41 ;
  Ledesma Márquez : 52, 52, 42, 42).
- `quads_lp` concluait « pas de gain net sans degrés ni coupes gloutonnes » : c'est bien l'ajout des deux, conditionnés, qui paie.

**Vers m(5) >= 42.** Mêmes multiplicateurs avec 41 arêtes (`EDGES=41`) : le maximum devient **positif aux 8 ordres**, donc rien
n'est prouvé ; il faut de nouveaux certificats. À 41 arêtes, 29*7 = 203 <= 205 : l'ordre **v = 29 s'ajoute**
(30*8 = 240 > 205 exclut 30). Ne dit pas si le LP est faisable à 41 : à tester par génération de colonnes.
Idées non utilisées par leur preuve, disponibles chez nous : lignes d'intégralité f(f-1) >= 0 et (f-k)(f-k-1) >= 0 au niveau 4,
degrés entiers (à v = 29, somme des degrés 205 pour un minimum 203 : presque tout est de degré 7, donc presque un plan de paires).

## Autres nouveautés absentes de REPORT.md

| Date | Source | Résultat | Effet ici / technique à importer |
|---|---|---|---|
| 13/11, rapport de déc. 2026 | équipe MathRSI (S. Li et al.), <https://github.com/lisresearchgroup/math-rsi>, `case-studies/property-b` | m(5..12) >= 35, 67, 131, 267, 543, 1112, 2275, 4664 ; pour tout k >= 12, m(k) >= B_RS(k) + 1 + floor(sqrt(B_RS(k)) / (8(1+ln k))), annoncé en Lean complet ; 35 sans Lean complet | battu pour k = 5 à 12 par Ledesma Márquez (37, 70, 145, 300, 620, 1275, 2616, 5361). Le gain est d'ordre inférieur : même asymptotique, dit par eux |
| 20-21/12 | <https://github.com/Svyable/500/pull/235> | m(5) <= 51 vérifié par le noyau Lean ; règle exacte pour le bloc de 16 arêtes ; coeurs jusqu'à 8 sommets exclus par SAT (hors Lean) ; pas de 50 | recoupe nos joints |
| 05/10 | arXiv:2610.07379 | propriété B, hypergraphes aléatoires non uniformes | sans effet sur m(n) |
| 27/10 (n° arXiv) | arXiv:2610.27133 | colorations bipanchromatiques : contre-exemple à une conjecture | sans effet |
| 27/10 | arXiv:2610.37869 | difficulté de colorier les 3-graphes 2-coloriables | sans effet |
| 05/11 | arXiv:2611.07856 | hypergraphes 3-critiques, connexité par arêtes locale maximale 2 | autre notion ; titre seul lu |
| 30/06 | arXiv:2606.31702 | panorama dynamique sur la coloration par listes | utile pour K_{n,n} ; aucun lien nouveau vers m(n) relevé ; titre seul lu |
| 12/12 | Wu-Peng, colorations équitables, dépôt `hypergraph-equitable-coloring-optimal-order` | rang fixé, conjectures de Kierstead-Mubayi | sans effet ; README seul |
| 21/08 | Campos, Fox, Schildkraut, arXiv:2608.20824 (preuve lue) | van der Waerden à deux couleurs : w(k) >= (1-o(1)) k 2^(k-1) | coloration algébrique (corps F_{2^p}, sous-espaces) propre aux progressions : ne donne rien pour un hypergraphe quelconque |
| 09 à 11/2026 | arXiv:2609.31798, 2610.32000, 2611.22205, 2611.41715 | autres bornes de van der Waerden et Hales-Jewett | extraits seuls lus ; sans lien vu avec m(n) |
| 12/2026 | arXiv:2612.09852 (transversaux, Erdős-Tuza) ; 2603.00664 (transversaux) | nombre de transversalité | résumés seuls lus ; pas de lien vu avec 37 arêtes |
| 2026 | Grill-Linzmayer, « An Overview of Property B », Springer (Sum(m)it280), p. 173-181 | panorama | texte non accessible |
| 02 à 12/2026 | formalisations : `matheusmonteiro15/property-b-three` (m(3) = 7), `jtraverso/lovasz-local-lemma`, DeepMind formal-conjectures #1011 et #2363 (fermé le 15/12), Lean4Human (m(n)/2^n) | énoncés ou résultats connus | sans effet |
| 09/2026 | `vibemathing/problem-um-ep-901-...` | espace de travail, aucun résultat affiché | |

**Pages de référence (lues le 21/12).** erdosproblems.com/901 : ouvert, modifiée le 28/12/2025, un seul commentaire (21/12/2025,
bibliographique), aucune « proof claim ». Base publique : ouvert. OEIS A392185 : encore 29 <= a(5) <= 51.
Aucune annonce trouvée d'une solution du 901 par un laboratoire.

## Techniques à importer

1. **Pour n = 5** : le LP à 4 arêtes ci-dessus. Le problème « 37 arêtes à v = 21 à 25 » est résolu par ces certificats.
   Pour nos programmes, l'écart venait surtout de : `both` conditionné à trois arêtes, `guest`, et `panel`
   (carré multiplié par l'inégalité gloutonne pour chaque ordre, pas en moyenne). C'est une lecture, pas une mesure par ablation.
2. **Pour n = 6** (m(6) >= 70 publié) : le même LP est transposable ; non chiffré. Leurs programmes sont écrits pour n = 5.
3. **Pour l'asymptotique** : rien d'importable trouvé. Un gain de niveau fixe (4 arêtes) améliore des constantes à n fixé ;
   aucun argument vu qui change l'ordre sqrt(n/log n).

Couverture par sujet : m(n, v), panchromatique, listes sur K_{a,b}, hypergraphes simples, algèbres de drapeaux ou Lasserre pour la
propriété B, recoloriage glouton, van der Waerden, transversaux, sources russes, chinoises et hongroises : aucune nouveauté
de 2026 utile à m(n) trouvée en dehors des tableaux. Une ou deux requêtes par sujet, donc non exhaustif.

## Non accessible ou non fait

- Page du 13/11 de l'équipe MathRSI et son site github.io : hôtes bloqués (dépôt GitHub lu à la place : README, extraits du lecteur).
- Manuscrit Linzmayer-Grill « Some upper bounds [...] by heuristic search » (2024) : seulement cité, introuvable.
- Chapitre Springer, prépublication ResearchGate « m(5) >= 33 », web.archive.org, Semantic Scholar (quota) : non lus.
- Issue fidelitylib #285 (audit du 41) : lue via un résumé ; elle n'apporte pas de validation. Fil X de l'auteur : non lu.
