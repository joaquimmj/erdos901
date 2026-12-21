# Rapport de calibrage — groupes arbitraires, n = 4

*18 novembre 2026.*

## En bref

- La recherche CEGAR accepte maintenant n'importe quel groupe de permutations (`--group-file`) et sait reprendre un
  lancement (`--state`).
- Le témoin à 23 arêtes de m(4) (fichier OEIS A392185) est vérifié : pas de 2-coloration, **144 automorphismes**,
  orbites de sommets {0,1,2,3}, {4,5,6}, {7,8,9,10}.
- **Deux groupes définis a priori retrouvent 23 en moins d'une seconde**, sans connaître le témoin. Les deux
  contiennent un S₄ qui agit en même temps sur deux blocs de 4 sommets.
- Aucun produit direct S_{b₁} × … × S_{b_k} (sans action diagonale) ne descend sous 27.

## Ce qui a été ajouté

| Fichier | Rôle |
|---|---|
| `search/orbits.py` | lecture des groupes JSON, orbites des n-sous-ensembles (union-find, cache dans `.cache/`), automorphismes d'un hypergraphe, groupes à blocs |
| `search/cegar.py` | options `--group-file` et `--state` ; le cas cyclique passe par le même code |
| `search/calibrate.py` | lance CEGAR sur tous les groupes à blocs pour n et v donnés |
| `groups/*.json` | PSL(2,7) (Fano), groupe d'ordre 144 du témoin, et les deux groupes a priori qui trouvent 23 |
| `constructions/seymour_toft.txt` | le témoin à 23 arêtes |
| `verify/check_pysat.py` | troisième vérificateur : contrôles de forme, puis Glucose avec un autre encodage |

## Tests (dans `make test`)

| Test | Résultat |
|---|---|
| Témoin à 23 arêtes non 2-coloriable | oui |
| Automorphismes du témoin | 144, orbites 4 + 3 + 4 |
| CEGAR, n = 3, v = 7, PSL(2,7) | optimum 7 |
| CEGAR, n = 4, v = 11, groupe d'ordre 144 du témoin | optimum 23 |
| CEGAR, n = 4, v = 11, `blocks_3_4d4` (a priori) | optimum 23 |
| CEGAR, n = 4, v = 11, cyclique (non-régression, lancé à la main, hors `make test`) | 33, comme avant |

## Calibrage : n = 4, v = 11

Groupes testés : toutes les partitions de 11 en au plus 4 blocs, avec S_b sur chaque bloc, plus les variantes
« diagonales » où un seul S_b agit en même temps sur plusieurs blocs de taille b. Dans les noms, `4d4` veut dire
« un seul S₄ pour ces deux blocs de 4 ». Cela fait 39 groupes. Tous les lancements finissent avec le statut
« optimal » : le nombre donné est le minimum exact parmi les hypergraphes invariants sous le groupe.

| groupe | ordre | minimum invariant | itérations | secondes |
|---|---|---|---|---|
| `blocks_1_2_4d4` | 48 | 23 | 1 | 0.1 |
| `blocks_3_4d4` | 144 | 23 | 1 | 0.0 |
| `blocks_2_3d3_3` | 72 | 25 | 2 | 0.1 |
| `blocks_2_3d3d3` | 12 | 25 | 3 | 0.5 |
| `blocks_2_3_3_3` | 432 | 27 | 1 | 0.1 |
| `blocks_1_3d3_4` | 144 | 29 | 1 | 0.1 |
| `blocks_2_2_3_4` | 576 | 29 | 1 | 0.2 |
| `blocks_2d2_3_4` | 288 | 29 | 1 | 0.1 |
| `blocks_1_3_3_4` | 864 | 33 | 3 | 0.3 |
| `blocks_1_1_2_7` | 10080 | 35 | 1 | 0.1 |
| `blocks_1_1_3_6` | 4320 | 35 | 1 | 0.1 |
| `blocks_1_1_4_5` | 2880 | 35 | 1 | 0.1 |
| `blocks_1_2_2_6` | 2880 | 35 | 1 | 0.1 |
| `blocks_1_2_3_5` | 1440 | 35 | 1 | 0.2 |
| `blocks_1_2_4_4` | 1152 | 35 | 4 | 0.3 |
| `blocks_1_2d2_6` | 1440 | 35 | 1 | 0.1 |
| `blocks_1_3_7` | 30240 | 35 | 1 | 0.1 |
| `blocks_1_4_6` | 17280 | 35 | 1 | 0.1 |
| `blocks_1_5d5` | 120 | 35 | 1 | 0.0 |
| `blocks_2_2_2_5` | 960 | 35 | 1 | 0.2 |
| `blocks_2_2_7` | 20160 | 35 | 1 | 0.1 |
| `blocks_2_4_5` | 5760 | 35 | 1 | 0.1 |
| `blocks_2d2_2_5` | 480 | 35 | 1 | 0.2 |
| `blocks_2d2_7` | 10080 | 35 | 1 | 0.1 |
| `blocks_2d2d2_5` | 240 | 35 | 1 | 0.1 |
| `blocks_3_3_5` | 4320 | 35 | 1 | 0.1 |
| `blocks_3_4_4` | 3456 | 35 | 3 | 0.2 |
| `blocks_3d3_5` | 720 | 35 | 1 | 0.1 |
| `blocks_4_7` | 120960 | 35 | 1 | 0.1 |
| `blocks_1_5_5` | 14400 | 55 | 2 | 0.1 |
| `blocks_2_3_6` | 8640 | 55 | 2 | 0.1 |
| `blocks_1_1_1_8` | 40320 | 70 | 2 | 0.1 |
| `blocks_1_2_8` | 80640 | 70 | 2 | 0.1 |
| `blocks_3_8` | 241920 | 70 | 1 | 0.1 |
| `blocks_5_6` | 86400 | 75 | 2 | 0.1 |
| `blocks_1_1_9` | 362880 | 126 | 2 | 0.1 |
| `blocks_2_9` | 725760 | 126 | 1 | 0.1 |
| `blocks_1_10` | 3628800 | 210 | 2 | 0.1 |
| `blocks_11` | 39916800 | 330 | 1 | 0.1 |

**Les deux groupes qui trouvent 23 :**
- `blocks_3_4d4` : S₃ sur un bloc de 3, S₄ en diagonale sur deux blocs de 4 (ordre 144). C'est, à renumérotation
  près, le groupe du témoin.
- `blocks_1_2_4d4` : un sommet fixe, S₂ sur un bloc de 2, S₄ en diagonale sur deux blocs de 4 (ordre 48). C'est un
  sous-groupe du précédent.

Les deux hypergraphes trouvés ont 144 automorphismes et des orbites de tailles 3, 4 et 4. D'après Östergård, le
témoin est le seul à au plus 11 sommets : ce sont donc des copies renumérotées du témoin (l'isomorphisme explicite
n'a pas été calculé).

## Certification

Les trois hypergraphes à 23 arêtes produits (groupe du témoin, `blocks_3_4d4`, `blocks_1_2_4d4`) passent les trois
contrôles : force brute en C, CaDiCaL avec preuve DRAT vérifiée par drat-trim, et Glucose avec un autre encodage.
Les certificats sont dans `results/calibrage_n4/`.

## Lecture pour n = 5

1. **L'action diagonale est l'ingrédient qui compte.** Sans elle, le meilleur produit direct donne 27
   (`blocks_2_3_3_3`). Avec elle, on a 23 et 25.
2. Le critère de réussite du plan est atteint : une famille définie a priori retrouve 23, et en moins d'une
   seconde. La famille à transposer est « un S_b diagonal sur deux blocs de taille b, plus un petit bloc central ».
3. Pour n = 5, les candidats naturels sont donc les partitions de v avec deux (ou trois) blocs égaux en action
   diagonale, v de 11 à 25. `calibrate.py --n 5 --v …` les énumère déjà.
4. Les optima à 35 sont le 4-hypergraphe complet sur 7 sommets : le groupe est alors trop gros pour laisser
   autre chose.

## Limites

- Pour un groupe de plus de 500 éléments, les images des colorations sont prises sur 500 éléments proches de
  l'identité, pas sur tout le groupe. Le résultat reste exact, la convergence peut seulement être plus lente.
- Variantes non testées : échange de deux blocs égaux, A_b ou groupes cycliques par bloc, partitions en 5 blocs
  ou plus.
- Le workflow GitHub Actions `search.yml` ne prend pas encore de fichier de groupe.
- La mise à jour OEIS (piste 0) n'est pas faite.

---

# Suite — attaque de m(5) ≤ 51 (état au 18 novembre 2026)

## En bref

- Le 51 d'Abbott–Hanson est reproduit et **il est arête-critique** : pas de gain par simple suppression.
- **Aucune construction sous 51 n'a été trouvée.**
- Les groupes à blocs qui marchent pour n = 4 ne donnent rien pour n = 5 sur 11 à 14 sommets, mais pour une
  raison presque arithmétique : leurs orbites d'arêtes sont trop grosses pour tenir sous 51.
- m(5, 10) = 126.

## Le 51

Construction (`hg.abbott_hanson`, fichier `constructions/aht51.txt`) : les 7 sommets de Fano, plus 5 paires
(aᵢ, bᵢ). Arêtes : chaque droite de Fano avec chaque paire (35 arêtes), et les 16 transversales des paires qui
prennent un nombre pair de aᵢ. La description est reconstruite à partir de la preuve, pas recopiée d'Aglave et al. ;
la non-2-colorabilité est vérifiée par calcul.

| Propriété | Valeur |
|---|---|
| Sommets, arêtes | 17, 51 |
| 2-coloriable | non |
| Arête-critique | oui (51 arêtes sur 51) |
| Automorphismes | 322 560 = 168 × 1 920 |
| Orbites de sommets | les 7 de Fano ; les 10 des paires |
| Orbites d'arêtes | 35 et 16 |

## Recherches n = 5, cible ≤ 50 arêtes

| Recherche | Résultat |
|---|---|
| v = 17, groupe complet du 51 | optimum 51 : rien de mieux avec toute cette symétrie |
| v = 17, 24 sous-groupes du groupe du 51 (ordres 35 à 322 560) | tous infaisables sous 51 |
| v = 11 à 14, groupes à blocs et variantes diagonales (220 groupes) | tous infaisables sous 51 |

Ces « infaisable » sont des preuves : le maître ILP est infaisable, donc aucun hypergraphe invariant sous le
groupe n'a 50 arêtes ou moins. Elles ne sont pas triviales pour tous les groupes. Tailles d'orbites des
5-sous-ensembles, sur un échantillon :

| groupe | orbites | taille médiane | orbites de taille ≤ 50 |
|---|---|---|---|
| groupe complet du 51 (v = 17) | 16 | 160 | 4 |
| Z₇ × Z₅ dans le groupe du 51 | 224 | 35 | 224 |
| groupe des paires seul, ordre 1 920 | 193 | 10 | 156 |
| `blocks_3_3_4d4` (v = 14) | 66 | 18 | 54 |
| `blocks_2_4d4d4` (v = 14) | 119 | 12 | 119 |

Pour les groupes à blocs, beaucoup de petites orbites étaient disponibles et le résultat reste négatif. **La
famille qui retrouve 23 pour n = 4 ne se transpose donc pas telle quelle à n = 5 sur 11 à 14 sommets.**

### Recherches à faible symétrie : non concluantes

Le conteneur de calcul a redémarré pendant ces lancements. Ce qui a pu être relevé :

| Recherche (v = 17, cible ≤ 50) | Budget | Résultat |
|---|---|---|
| Z₂ (un double échange de paires), 4 030 orbites | 25 min | 4 itérations, dernier coût du maître 40, non conclu |
| Z₂², 2 612 orbites | 25 min | 4 itérations, dernier coût du maître 45, non conclu |
| Z₂⁴, 1 718 orbites | 25 min | 4 itérations, aucune solution du maître à la fin |
| Z₇, Z₅, Z₃ (trois variantes), Z₃ × Z₃ | — | perdus au redémarrage, non relancés |
| LNS depuis le 51, voisinages de 2 sommets (26 ou 27 arêtes libérées), 170 s chacun | 3 voisinages | 3 timeouts |
| LNS, voisinages de 2 à 3 sommets, 400 s chacun | 1 h prévue | perdu au redémarrage |

Aucune de ces lignes ne prouve quoi que ce soit. Le blocage est le maître ILP : avec peu de symétrie il a des
milliers de variables et chaque résolution atteint sa limite de temps (4 itérations en 25 minutes, là où il en
faudrait des centaines). **Sous cette forme, CEGAR à faible symétrie et LNS ne sont pas praticables pour n = 5** ;
plus de minutes sur GitHub Actions ne suffiront pas sans changer le maître (par exemple une heuristique de
couverture à la place de la résolution exacte, qui ne servirait qu'à la fin).

## m(5, v) exact

- **m(5, 10) = 126.** Borne inférieure : chacune des 126 bipartitions 5 + 5 impose de prendre une de ses deux
  moitiés. Borne supérieure : hypergraphe à 126 arêtes trouvé par CEGAR sans symétrie, certifié par les trois
  contrôles (`results/m5_v10/`). Grill–Linzmayer ne donnent pas cette valeur, mais l'argument est élémentaire :
  ne pas la présenter comme nouvelle sans vérifier.
- m(5, 11) : pas de convergence en 4 minutes sans cassage de symétrie (dernier coût du maître 63, non optimal).
  La valeur est de toute façon connue d'après de Vries : la borne C₆/2 = 66 est atteinte exactement quand un
  système de Steiner existe, et S(4, 5, 11) existe. Donc m(5, 11) = 66 (déduction de ma part, non recalculée).

## Outils ajoutés

- `search/cegar.py` : `--fixed` (arêtes imposées) et `--touch` (nouvelles arêtes limitées à celles qui touchent
  des sommets donnés).
- `search/lns.py` : recherche locale à grand voisinage. On libère les arêtes qui touchent 2 à 4 sommets tirés au
  hasard, et CEGAR cherche un remplacement strictement plus petit.
- `search.yml` : entrées `group_files` (liste de fichiers de groupe) et `state_from` (reprise d'un lancement).
  **Non testé sur GitHub.**

## Non fait

- `search/exact_mnv.py` avec cassage de symétrie et preuve DRAT d'infaisabilité à k − 1 arêtes.
- AGL(1, p) et PSL(2, q) : non testés.
- Groupes à blocs pour v = 15 à 25 : non lancés.

## Littérature (recherche du 18 novembre 2026)

- Grill–Linzmayer, arXiv:2403.05674 v3, Théorème 1 : m(5) ≥ 32, m(6) ≥ 64, m(7) ≥ 128, m(8) ≥ 263, m(9) ≥ 538.
  Les chiffres du plan sont confirmés. Leur tableau donne toujours 51 et 147 comme meilleures bornes supérieures.
- Aucun article trouvé qui améliore m(5) ≤ 51 ou m(6) ≤ 147.
- **À vérifier :** une fiche ResearchGate récente s'intitule « A new lower bound for property B: m(5) ≥ 33 ».
  La page n'a pas pu être lue d'ici (auteurs, date et contenu inconnus). Si c'est confirmé, la mise à jour OEIS
  doit citer 33 et non 32.
  Seconde recherche (19 nov. 2026) : un dépôt GitHub `AyushAg1002/property-b-m5-lower33` annonce un certificat exact
  pour m(5) ≥ 33, non relu par des pairs, non vérifié ici. Toujours aucune source sous 51.
- La recherche s'est limitée à deux requêtes web : ce n'est pas une revue complète.

---

# Recherche locale directe (19 novembre 2026)

`search/anneal.py` abandonne le maître ILP. L'état est un ensemble de K arêtes ; le coût est le nombre exact de
2-colorations propres (toutes les 2^(v−1) colorations sont suivies). À chaque pas on prend une coloration propre au
hasard, on ajoute une arête qui la tue, et on retire l'arête la moins utile.

| Essai | Résultat |
|---|---|
| n = 3, v = 7, K = 7 | trouvé, immédiat |
| n = 4, v = 11, K = 23, départ aléatoire, sans symétrie | **trouvé en 2,5 s** (deux graines sur deux), certifié par les trois contrôles |
| n = 5, v = 17, K = 51, départ aléatoire, 2 graines × 280 s | 1 trouvé ; l'autre bloqué vers 2 100 colorations propres |
| n = 5, v = 17, K = 50, départ = le 51 moins une arête, 250 s | non trouvé ; 448 colorations propres au départ, 325 au mieux |

C'est la première méthode du repo qui retrouve 23 sans symétrie ni indice. Pour n = 5 elle retrouve aussi un
hypergraphe à 51 arêtes depuis un départ aléatoire (non comparé au 51 connu), mais rien à 50 en quelques minutes.

**Campagne longue lancée le 19 novembre** (workflow `anneal.yml`, déclenché par une branche `run/...`) : n = 5,
K = 50, v = 13 à 20, 20 machines × 4 graines, environ 5 h 30 chacune. Quatre machines partent du 51. Tout succès
est certifié et écrit sur la branche `results`.

## Campagne de nuit du 19 nov. 2026 (n = 5, 50 arêtes)

Run GitHub Actions `44473660998` : 88 recherches de 5 h 30 (v = 13 à 20), plus 12 recherches locales de 2 h.
**Aucun hypergraphe à 50 arêtes trouvé.** Détail : branche `results`, `anneal_44473660998/SUMMARY.md`
(copie dans `results/night_local/`).

| v | Départ | Meilleur nombre de 2-colorations propres restantes |
|---|---|---|
| 13 | aléatoire | 261 |
| 14 | aléatoire | 375 (281 en local) |
| 15 | aléatoire | 353 ; 369 atteint par 6 graines sur 8 |
| 16 | aléatoire | 673 |
| 17 | aléatoire | 325, atteint par 5 graines sur 8 |
| 17 | le 51 moins une arête | 325, jamais amélioré (8 graines) |
| 18, 19 | le 51 moins une arête | 650, 1300 (= 325 × 2, × 4 : sommets libres) |
| 18, 19, 20 | aléatoire | environ 4 000, 7 700, 14 400 |

Observation : à v = 17, la recherche partie du hasard retombe sur le 51 connu privé d'une arête.
Vérifié sur une graine locale (`state_n5_v17_K50_s200.txt`) : une seule arête complète l'état en un
hypergraphe non 2-coloriable à 51 arêtes, 15-régulier, avec 322 560 automorphismes et des orbites de
sommets 10 + 7, comme la construction d'Abbott–Hanson–Toft. L'isomorphisme n'est pas prouvé formellement
(mêmes invariants seulement).

Lecture (interprétation, pas un résultat) : le 51 est un attracteur très fort de cette recherche à v = 17,
et « 51 moins une arête » un minimum local dont elle ne sort pas. Cela ne dit rien sur l'existence d'un 50
d'une autre forme : la recherche n'est pas exhaustive. À v = 15, l'état à 412 colorations testé n'est
complétable par aucune arête unique ; les états à 369 de la campagne n'ont pas pu être examinés
(artefacts non téléchargeables d'ici).

## Constructions « jointes » : Abbott–Hanson généralisé, optimisé exactement (19 nov. 2026)

`search/join.py`. On prend une base B, hypergraphe (n−r)-uniforme sans propriété B à c arêtes, et un ensemble W de
sommets neufs. On choisit R (des r-parties de W) et F (des n-parties de W). Arêtes : e ∪ s pour e ∈ B et s ∈ R, plus F.
Coût : c·|R| + |F|. Le tout est sans propriété B dès que, pour toute partie I de W, R a un élément dans I ou F a une
arête monochrome. C'est un ILP de couverture, résolu exactement par HiGHS.

Cette famille contient les deux records :
- **n = 4 :** l'optimum à |W| = 8 avec base triangle est 23 = 3·4 + 11, trouvé en 5 s. Le témoin de Seymour–Toft est donc
  « triangle + 4 paires + 11 arêtes », l'analogue pair d'Abbott–Hanson.
- **n = 5 :** l'optimum à |W| = 10 avec base Fano est 51 = 7·5 + 16, trouvé et prouvé optimal en 22 s.

Résultats (« infaisable » = prouvé par l'ILP qu'aucune construction de la famille ne fait mieux que le record) :

| n | base (r) | \|W\| | résultat |
|---|---|---|---|
| 5 | Fano (r = 2) | 8, 9, 10 | optimum 67, 66, 51 |
| 5 | Fano (r = 2) | 11 | infaisable à ≤ 50 |
| 5 | Fano (r = 2) | 12 | pas de réponse en 40 min |
| 5 | triangle (r = 3) | 7, 8 | optimum 126, 96 |
| 5 | triangle (r = 3) | 9, 10, 11 | infaisable à ≤ 50 |
| 6 | triangle (r = 4), Fano (r = 3), Seymour–Toft (r = 2) | 8 à 12 (8 à 10 pour r = 2) | infaisable à ≤ 146 |
| 7 | Fano (r = 4) | 10 à 13 | infaisable à ≤ 420 |

Non fait : n = 7 avec base le 51 et des paires (|W| = 14, la forme d'Abbott–Hanson elle-même).
Réserve : ces preuves reposent sur HiGHS seul, sans certificat indépendant.

## Groupes classiques pour n = 5 (19 nov. 2026)

`groups/gen.py` engendre Z_p ⋊ Z_d (dont AGL(1,p)), PSL(2,p) sur p + 1 points, leurs versions avec 1 ou 2 points
fixes, et des produits avec le groupe de Fano. 48 groupes, v = 11 à 21, cible ≤ 50 arêtes (`results/classical_n5/`).

- **47 groupes : infaisable à ≤ 50**, en moins de 30 s chacun sauf un. Les groupes transitifs (Frobenius, PSL) ont des
  orbites trop grosses : avec 50 arêtes on ne peut prendre que 2 ou 3 orbites.
- **Symétrie de Fano sur 7 points, 10 autres sommets libres (v = 17, 693 orbites, tous les profils d'arêtes permis) :
  le minimum est exactement 51** (optimum prouvé en 146 s ; ≤ 50 prouvé infaisable en 318 s).
  Même conclusion (infaisable à ≤ 50) pour 8 et 9 sommets libres.
- Fano + 11 sommets libres (v = 18) : **infaisable à ≤ 50**, prouvé en 27 min. Fano + 12 (v = 19) : pas de réponse en
  1 h 50, relancé sur GitHub Actions (lot `batch`) avec Fano + 13.

Lecture : tout hypergraphe à 50 arêtes sur au plus 17 sommets devrait renoncer à la symétrie de Fano sur 7 sommets.
Avec la recherche locale qui retombe sur le 51, cela fait deux indices indépendants que 51 est difficile à battre à
17 sommets ou moins ; ce n'est pas une preuve de m(5) = 51.

## Bornes supérieures de m(5, v)

`search/descend.sh` baisse K tant que la recherche locale réussit. Campagne GitHub Actions `mnv`
(run 44524361427, v = 10 à 18, 4 graines, 5 h 30) en cours ; v = 10, 11 et 17 servent de calibrage (126, 66, 51 attendus).

Calibrage de la descente sur n = 4 (7 min, une graine, en local) : m(4,8) ≤ 35, m(4,9) ≤ 26, m(4,10) ≤ 25,
m(4,11) ≤ 23, m(4,12) ≤ 23, m(4,13) ≤ 23. Les valeurs exactes connues sont retrouvées : 35 (bipartitions équilibrées),
26 (Lewkowicz), 23 (Seymour–Toft, Östergård). La valeur exacte de m(4,10) n'a pas été cherchée dans la littérature
(Östergård donne seulement ≥ 24).

## Littérature : un travail concurrent (lu le 19 nov. 2026)

Dépôt public `AyushAg1002/property-b-m5-lower33` (Ayush Agarwal, 24 août 2026, DOI 10.5281/zenodo.22070117) :
- annonce **m(5) ≥ 33** par certificat exact (rationnels, sans énumération) ; non relu par des pairs ; son vérificateur
  n'a pas été exécuté ici ;
- côté borne supérieure, il reconstruit le 51 et prouve qu'aucune des 7 824 675 « réparations de rayon 1 » à 50 arêtes
  ne marche ; rayon 2 non conclu. Aucune amélioration de 51 annoncée ;
- sa revue de littérature signale un **risque de collision** : un travail non publié de Linzmayer et Grill (2024),
  « Some upper bounds for property B for small values of n by heuristic search ». Avant de présenter comme nouvelles des
  bornes de m(5, v), il faut leur écrire ;
- réduction utile : on peut identifier deux sommets qui ne sont jamais dans une même arête, donc un contre-exemple
  minimal couvre toutes les paires de sommets.

Conséquences : le terrain n'est pas libre, contrairement à ce que dit le plan. La mise à jour OEIS doit mentionner 32
(publié) et signaler 33 comme annoncé.

## Suite du 19 nov. 2026 : outils open source

- **Isomorphisme (`search/iso.py`, igraph/BLISS).** Tous les hypergraphes à 51 arêtes obtenus par quatre méthodes
  différentes (recherche locale depuis le hasard, CEGAR avec symétrie de Fano, optimiseur de joints, CEGAR avec le
  groupe complet) sont **isomorphes** au 51 d'Abbott–Hanson–Toft. Tous les 23 trouvés pour n = 4 (v = 11, 12, 13) sont
  isomorphes au témoin de Seymour–Toft, ce qui recoupe l'unicité d'Östergård. Des recherches supplémentaires à
  51 arêtes (v = 16 et 17) tournent pour voir s'il existe un second 51.
- **Joints mixtes** (Fano + paires et triangle + triples sur le même W, n = 5) : optimum 67 à |W| = 8, 51 à |W| = 10
  (sans aucun triple), infaisable à ≤ 50 pour |W| = 9 et 10. Script d'essai non versionné.
- **Solveur exact générique (OR-Tools CP-SAT) pour m(n, v) : abandonné.** Il n'a pas su prouver m(4,8) = 35 en 5 min
  (borne inférieure 1). `exact_mnv.py` n'existe donc pas ; les bornes inférieures de m(5, v) restent hors de portée ici.
- **Lot GitHub Actions `batch` (run 44531901519, 30 calculs de 5 h 30)** : joints pour n = 7 (base le 51, paires,
  |W| = 11 à 15 ; bases Fano et triangle), n = 8 (bases 147, Seymour–Toft, Fano, triangle), n = 5 et 6 à |W| plus
  grand, et symétrie de Fano à 18, 19, 20 sommets. Raison d'essayer n ≥ 7 : Aglave et al. battent Abbott–Hanson pour
  n = 11 avec 9 paires au lieu de 11, donc la forme optimale du joint n'est pas toujours celle d'Abbott–Hanson.

## Recherche locale compilée (19 nov. 2026, après-midi)

`search/anneal.py` utilise maintenant numba et une mise à jour incrémentale (par arête, on ne touche que les
2^(v−n) colorations qu'elle rend monochromes). Mesuré : 14 500 coups/s à v = 17 contre 385 avant, 1 800 contre 50 à
v = 20, soit environ 37 fois plus rapide. Tests inchangés et verts ; les 23 trouvés restent isomorphes à Seymour–Toft.

Lancé avec cette version :
- campagne GitHub Actions `anneal` (run 44547585180) : n = 5, 50 arêtes, v = 14 à 22, plusieurs réglages de bruit ;
- en local, 2 h : n = 6 à 146 arêtes depuis le produit à 147 (`constructions/product147.txt`, 21 sommets), et
  n = 5 à 50 arêtes pour v = 17 et 21.

## Produits pondérés : bornes sous les valeurs publiées (19/11, non relu, non annoncé)

**Famille.** Composantes C₁…C_p sur des sommets disjoints, C_i étant u_i-uniforme et non 2-coloriable avec m(u_i) arêtes (u_i = 1 : un sommet). On choisit une famille G de parties S de {1…p} de poids total au moins n ; les arêtes sont, pour chaque S, toutes les unions d'une arête de chaque C_i (i dans S), coupées à n sommets. Coût : somme sur S des produits des m(u_i). Si G est non 2-coloriable sur {1…p}, l'hypergraphe l'est aussi : chaque composante a une arête monochrome d'une certaine couleur, et une partie S monochrome pour ces couleurs donne une arête monochrome. Abbott–Moser, Abbott–Hanson–Toft, le multi-cœur et les blocs d'Aglave et al. sont des cas particuliers. `search/wprod.py` calcule le G optimal pour des poids donnés (ILP de couverture, HiGHS) ; il retrouve 23, 51, 147 et 1212.

| n | Publié (Aglave et al.) | Ici | Poids des composantes |
|---|---|---|---|
| 8 | 1212 | **1163** | 5, 3, 3 et six sommets |
| 11 | 25449 | **21568** | 5, 5, 3, 3, 3, 3 et deux sommets |
| 13 | 200889 | **158061** | 5, 5, 5, 5, 3, 3, 3, 3 et trois sommets (recherche sur les poids, lot `batch/n`) |
| 14 | 528218 | **426775** | 9, 5, 5, 3, 2 et sept sommets |
| 16 | 3308499 | **3076791** | 6, 5, 5, 5, 5, 3, 3, 3, 3, 3 et un sommet (recherche sur les poids, lot `batch/o`) |
| 17 | 10375782 | **8614403** | 9, 6, 5, 5, 3, 3, 3, 3, 2 et quatre sommets (recherche sur les poids, lot `batch/o`) |
| 19 | aucune (69295337 par leurs récurrences) | **57378724** | 9, 9, 5, 5, 5, 5, 3, 3, 3 et quatre sommets (lot `batch/p`) |
| 22 | aucune (1605775675 par leurs récurrences) | **1227253898** | 13, 9, 9, 4, 3, 2 et sept sommets (lot `batch/p`) |
| 23 | aucune (4128022710 par leurs récurrences) | **2762815277** | 9, 9, 9, 9, 5, 5, 5, 5, 3, 2 et deux sommets (lot `batch/q`) |
| 24 | aucune (6986938812 par leurs récurrences) | **6704463563** | Abbott–Moser m(3)⁸·m(8) |
| 26 | aucune | **68165636028** | 15, 11, 6, 6, 5, 5, 4, 3, 3, 2 et trois sommets (lot `batch/p`) |
| 31 | aucune (11008689486571 par leurs récurrences) | **9024192916272** | 16, 15, 6, 6, 5⁶, 3, 3 (lot `batch/q`) |
| 32 | aucune (30493315563999 par leurs récurrences) | **22883271841992** | 14, 14, 9⁴, 3, 2, 2 et trois sommets (lot `batch/q`) |
| 29 | aucune (1325927957008 par leurs récurrences) | **1152782738670** | 11, 11, 9, 9, 9, 9, 7, 4, 4, 3 et trois sommets (lot `batch/p`) |

Balayages : jusqu'à 6 composantes de poids ≥ 2 et jusqu'à 10 sommets isolés ; lignes retenues dans `results/wprod/merged.txt`. Second tour (`r2_*.txt`) : jusqu'à 8 composantes lourdes pour n ≤ 10 et 7 pour n ≤ 16, sans autre amélioration. n = 5, 6, 7, 9, 10, 12, 15, 16 : pas d'amélioration dans cette plage. Les bornes pour n = 13, 14, 17 utilisent m(8) ≤ 1163.

**Vérification.** `verify/check_wprod.py` (code indépendant de l'optimiseur) refait, pour chaque ligne : poids de chaque partie ≥ n, non-2-colorabilité de G par énumération des 2^p colorations, coût. n = 8 : hypergraphe explicite `constructions/wprod1163.txt` (37 sommets), CaDiCaL + DRAT vérifié par drat-trim + Glucose, et preuve à la main. n = 11 : hypergraphe explicite `constructions/wprod21568.txt` (64 sommets), mais CaDiCaL n'a pas conclu en 900 s. Pour n ≥ 11 la preuve est donc le lemme ci-dessus plus la vérification de G, sans certificat SAT.

**Réserves.** Nouveauté non établie : rien sous ces valeurs dans arXiv 2024–2026, mais le travail non publié de Linzmayer–Grill n'a pas pu être consulté. Les optimums reposent sur HiGHS ; seules les bornes supérieures sont vérifiées indépendamment.

## Bornes supérieures de m(5, v) (campagne `mnv` 44524361427 et descentes locales)

Nombre minimal d'arêtes trouvé pour un hypergraphe 5-uniforme non 2-coloriable sur au plus v sommets. Chaque valeur est certifiée (force brute + DRAT + Glucose pour la campagne ; force brute pour v = 15, descente locale `results/night_local/mnv_fast/`).

| v | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---|---|---|---|---|---|---|---|---|
| m(5, v) ≤ | 126 | 66 | 66 | 65 | 65 | 61 | 57 | 51 | 51 |

Calibrage : 126 (exact, toutes les 5-parties) et 66 (valeur connue) sont retrouvés par les 4 graines ; 51 à v = 17 par 2 graines sur 4. Ce sont des bornes supérieures heuristiques ; aucune borne inférieure n'est calculée ici, et Linzmayer–Grill (non publié) ont peut-être déjà ces valeurs.

## Réparations exactes autour des records (30/11)

`search/repair.py` : on supprime k + 1 arêtes d'un hypergraphe non 2-coloriable H (à automorphisme près) et on cherche k nouvelles n-parties qui rendent le tout de nouveau non 2-coloriable, donc avec |H| − 1 arêtes. Les colorations propres restantes sont énumérées par force brute, puis une recherche exacte de couverture (colorations comme bits) teste toutes les façons d'en ajouter k. Contrôles : retrouve l'arête redondante de « Fano + une droite » (rayon 0) et 21 réparations au rayon 2 sur le même exemple ; au rayon 1 sur le 51, retrouve le résultat d'Agarwal (aucune réparation ; 6 orbites de paires d'arêtes sous le groupe d'ordre 322 560).

| Hypergraphe | Rayon | Orbites testées | Réparations |
|---|---|---|---|
| 51 (n = 5) | 1 | 6 | 0 (confirme Agarwal) |
| 51 (n = 5) | **2** | 19 | **0** ; aussi avec un sommet nouveau commun aux deux arêtes ajoutées (les 20 825 triplets) |
| 23 (n = 4) | 2 | 55 | 0 (attendu : m(4) = 23) |
| 51 (n = 5) | **3** | 65 | **0** (sur les 17 sommets) |
| 51 (n = 5) | **4** | 214 | **0** (sur les 17 sommets ; 16 machines GitHub, run 46333993182) |
| 147 (n = 6) | 1 | 4 | 0 |
| 147 (n = 6) | 2 | 20 | 0 |
| 147 (n = 6) | 3 | 117 | 0 (sur ses 21 sommets ; 4 machines GitHub) |

Conséquence : **aucun hypergraphe 5-uniforme non 2-coloriable à 50 arêtes n'est à distance 2 du 51**, et aucun à distance 3 ou 4 qui garde ses 17 sommets (3 arêtes enlevées, 2 ajoutées, sur ses 17 sommets ou avec un sommet de plus). Agarwal n'avait pas conclu au rayon 2. Une arête ajoutée qui contient seule un sommet nouveau ne sert à rien (on colore ce sommet contre elle), d'où la restriction sans perte.

`search/prune.py` (élagage par noyau UNSAT) : le 23, le 51, le 147 et le 1163 sont arête-critiques (aucune arête superflue), et aucun n'a de paire de sommets jamais ensemble (pas de fusion à la Agarwal possible).

Échanges exacts sur les meilleurs états à 50 arêtes de la recherche locale (v = 14 et 15, 2 arêtes enlevées puis 2 ajoutées, tous les choix) : aucun ne devient non 2-coloriable.

**m(n, v) exact par ILP de couverture** (`search/exact_cover.py`) : retrouve m(4, 8) = 35, m(4, 9) = 26, m(5, 11) = 66. m(5, 12) = 66 (borne inférieure par comptage : une 5-partie n'est monochrome que dans 14 des 924 colorations 6-6 ; borne supérieure certifiée plus haut).

**Lot ILP exact (run 46334705416, 5 h 25 par cas, HiGHS seul, sans certificat indépendant)** :

| Cas | Résultat |
|---|---|
| m(4, 10) | **= 25** (optimal prouvé ; la descente donnait ≤ 25) |
| m(4, 11) | = 23 |
| m(4, 12) | ∈ [21, 23] |
| m(5, 12) | = 66 (confirme le comptage) |
| m(5, 13) | **≥ 50** (borne sup. 65) |
| m(5, 14) | ≥ 49 (borne sup. 65) |
| m(5, 15), m(5, 16) | ≥ 39 seulement |
| m(6, 13), m(6, 14) | ≥ 218, ≥ 215 |

Conséquence de m(5, 13) ≥ 50 : un hypergraphe 5-uniforme non 2-coloriable à moins de 50 arêtes a au moins 14 sommets. Passer à 51 pour v = 13 dirait qu'un 50 a au moins 14 sommets ; il faudrait plus de 6 h ou un meilleur encodage (cassage de symétrie). Nouveauté non vérifiée : Grill–Linzmayer donnent des bornes inférieures de m(5, v) pour d'autres v.

**Découpage par degré minimal (« cubes »)** : pour prouver m(n, v) > K, on traite séparément chaque valeur d du plus petit degré (le sommet v − 1 a degré d, tous les autres au moins d), avec la contrainte « toutes les paires couvertes » (valide quand m(n, v − 1) > K). Calibrage : m(4, 10) > 24 prouvé cube par cube, d = 2 à 9, chaque cube infaisable en 1 à 5 min (seconde preuve de m(4, 10) = 25 ; l'ILP non découpé n'avait pas conclu en 10 min). Lancé pour m(5, 13) > 50 (d = 3 à 19, lot `batch/g`).

### m(5, 13) ≥ 51 (30/11–01/12 : prouvé par deux solveurs indépendants, HiGHS et SCIP)

**Énoncé.** Tout hypergraphe 5-uniforme non 2-coloriable à au plus 50 arêtes a au moins 14 sommets.

**Preuve.** Soit H un tel hypergraphe sur au plus 13 sommets. Comme m(5, 12) = 66 > 50 (comptage sur les colorations 6-6), H a exactement 13 sommets. Si deux sommets ne sont jamais dans une même arête, on les identifie : les arêtes restent de taille 5, leur nombre ne croît pas, et toute 2-coloration du nouvel hypergraphe donne une 2-coloration de H (réduction d'Agarwal), donc on obtient un hypergraphe non 2-coloriable à au plus 50 arêtes sur 12 sommets : impossible. Donc toutes les paires sont couvertes. L'ILP (`search/exact_cover.py --n 5 --v 13 --K 50 --pairs` : une variable par 5-partie, une contrainte par 2-coloration, au plus 50 arêtes, toutes les paires couvertes) est **infaisable** : HiGHS le prouve en 89 min (run 46400373705).

Sans la contrainte des paires, HiGHS n'avait atteint que la borne 50 en 5 h 25. Variante avec degrés triés : pas de réponse en 5 h 25 ; SAT (CaDiCaL, totalisateur) : pas de réponse.

**Seconde preuve, en cours (HiGHS, autre formulation)** : découpage par degré minimal d (run 46404865032) : les cubes d = 3 à 17 et d = 19 sont infaisables (la plupart en moins d'une minute, d = 17 en 12 min, d = 19 en 21 min) ; d = 18 n'a pas conclu en 5 h 25 ; découpé par nombre exact d'arêtes (47 à 50 ; avec degré minimal 18, 5|E| ≥ 13 × 18 impose |E| ≥ 47), les quatre cas sont infaisables (1 à 22 min, lot `batch/j`). **Seconde preuve complète** (même solveur, formulation différente). Relance du calcul en un bloc sur une autre machine : de nouveau infaisable (lot `batch/i`). CP-SAT (`verify/exact_cpsat.py`) n'a conclu ni sur m(5, 13) > 50 ni même sur le calibrage m(4, 10) > 24 en 5 h 15 : inutilisable ici. Vérification indépendante relancée avec SCIP, cube par cube (`verify/exact_scip.py`, calibré sur m(4, 10)) : au 01/12 4 h 50, les cubes d = 0 à 16, 18 et 19 sont infaisables (0 s à 2 h 32 ; d = 18 : 2 h 32, d = 19 : 1 h 33) ; d = 17 découpé par nombre exact d'arêtes (45 à 50) : 45 à 49 infaisables (45 s à 14 min) ; 50 arêtes : expiré en un bloc, découpé par deuxième plus petit degré e (17 à 19) : e = 17, 18 et 19 infaisables (1 h 36, 44 min, 5 h 08). **Tous les cas sont fermés : SCIP confirme m(5, 13) ≥ 51** (lots `batch/k`, `batch/l`, `batch/m`).

Arbre des cas SCIP : d = 0 à 16, 18, 19 en un bloc ; d = 17 par nombre exact d'arêtes 45 à 49, et pour 50 arêtes par deuxième plus petit degré 17, 18, 19. Chaque découpage est exhaustif (le sommet de plus petit degré, puis celui de deuxième plus petit degré, sont renumérotés v − 1 et v − 2 ; avec degré minimal 17 il faut au moins 45 arêtes ; le deuxième degré est au plus ⌊(250 − 17)/12⌋ = 19). Contrôles positifs sur m(4, 10) = 25 pour chaque option. m(5, 14) > 50 et m(5, 13) > 51 en un bloc : pas de réponse en 5 h 25. m(5, 14) > 50 découpé par degré minimal (d = 4 à 17, HiGHS, lot `batch/k`) : au moins 12 des 14 cubes sans réponse en 5 h 25 ; **piste abandonnée** à 14 sommets avec ces outils.

**À faire avant d'y croire** : seconde implémentation indépendante (`verify/exact_cpsat.py`, OR-Tools CP-SAT, lancé sur GitHub) et découpage par degré minimal (`batch/g`). Nouveauté non vérifiée.

## Article (brouillon)

`paper/main.tex` : article scientifique (en anglais) qui reprend tout le travail, mis à jour au fil des résultats. Le PDF est compilé par le workflow `paper` et déposé sur la branche `results` (`paper/main.pdf`). Brouillon : non relu, non soumis.

## Workflow multi-agents « breakthrough-hunt » (03-04/12) : six angles, aucun gain

Code et journaux dans `ideas/`. Aucune amélioration ; vérification adverse sans objet.

- **Composantes qui se chevauchent** (`ideas/overlap`) : fusionner deux sommets d'un record (23, 51, 147, 1163) avec n'importe quel rembourrage reste 2-coloriable (toutes les paires testées) ; Fano partagés pour n = 6 : au mieux 199 ; identifier des composantes entières : gain nul sur les 27 squelettes ; variante « face liée » prouvée correcte mais jamais meilleure.
- **Grand voisinage exact** (`ideas/lns_window`) : sur 1163 et 147, la borne LP du remplacement d'un bloc d'arêtes dans une fenêtre de ≤ 19 sommets égale toujours le nombre d'arêtes retirées (23 et 14 fenêtres) : optimalité locale prouvée.
- **Squelettes généralisés** (`ideas/genskel`) : les composantes 2-coloriables à une classe sont inutiles (preuve), et le produit généralisé n'est jamais moins cher que le produit pondéré aplati ; gadgets testés n = 6..12 : rien.
- **Symétries nouvelles** (`ideas/symgroups`) : n = 5 ≤ 50 : 219 (groupe, v) infaisables sur 249 (dont Z_v v = 14..20, D_v v = 14..21) ; n = 6 ≤ 146 : 149 infaisables sur 193. HiGHS seul.
- **Designs et codes** (`ideas/designs`) : seuls les 168 hyperovales de PG(2,4) sont non 2-coloriables (n = 6) ; codes QR/BCH/RM de poids 7, S(4,7,23), Hamming : 2-coloriables. n = 7 ≤ 420 : infaisable sous PSL(3,2) sur les 21 drapeaux et sous Z23⋊Z11.
- **Littérature** : aucune borne publiée sous la table 2 d'Aglave et al. (arXiv jusqu'à oct. 2026, OEIS A392185, Wikipedia) ; le manuscrit de Linzmayer–Grill reste introuvable (seul un résumé de conférence Sum(m)it280) ; m(4,10) = 25 et m(5,13) ≥ 51 non trouvés dans la littérature (meilleure borne publique pour m(5,13) : 48 par comptage, thèse de Linzmayer 2018).
- **Relecture de l'article** : 23 remarques ; corrections appliquées (poids inutilisés retirés du tableau, baseline des récurrences expliquée, argument de distance 2 complété, justification des découpages, références et citations, chiffres de la recherche locale : 80 runs, minimum 261 à v = 13).

**m(5, 13) ≥ 52 (en cours, HiGHS, lot `batch/s`)** : cubes de degré minimal d = 3 à 12, 14, 15 infaisables à 51 arêtes ; d = 19 expiré, relancé découpé par nombre exact d'arêtes (50, 51), ainsi que d = 17 (45..51) et d = 18 (47..51) par précaution (lot `batch/v`) ; d = 13, 16, 17, 18 en cours.

## Arrêt demandé (04/12/2026, ~13 h UTC)

Tout a été arrêté à la demande : workflow multi-agents `breakthrough-hunt-2` interrompu, lots GitHub `batch/r`, `s`, `u`, `v` annulés, aucun processus local.

- **m(5,13) ≥ 52 (lot `batch/s`, HiGHS, K = 51, paires, cubes par degré minimal d)** : d = 3..17 tous infaisables (d = 13, 16, 17 conclus avant l'arrêt). **Restent ouverts : d = 18 (non conclu) et d = 19 (temps dépassé).** Résultat non établi ; aucun DRAT, pas de deuxième vérificateur. Logs partiels : `results/batch_s_partial/`.
- `batch/v` (découpage de d = 17..19 par nombre d'arêtes), `batch/r`, `batch/u` : annulés avant résultat.
- Workflow round 2 : travaux partiels des agents copiés tels quels dans `ideas/{manycomp,bigwindow,neighbourhood,cheapfaces,cegar_maxsat}/` (non relus, non vérifiés, aucune amélioration revendiquée).

Pour reprendre m(5,13) ≥ 52 : relancer d = 18 et d = 19 découpés par nombre d'arêtes (configuration de `batch/v`).

## Veille du 21/12/2026 : nos résultats n = 5 sont dépassés

| Source | Résultats | Effet ici |
|---|---|---|
| Ledesma Márquez, 18/12, doi 10.5281/zenodo.25370871 (v2 : 25378480), Lean dans `AbrahamCete/erdos-901-lean` | m(5) ≥ 37, m(6) ≥ 70, m(7) ≥ 145, m(8) ≥ 300, ..., m(12) ≥ 5361 ; m(5,13) et m(5,14) ≥ 52 ; m(5,15) et m(5,16) ≥ 42 ; aucun 50 ne garde 36 arêtes ou plus du 51 | dépasse m(5,13) ≥ 51 et nos réparations du 51 (distances 2 à 4) ; mêmes bornes sup. que nous pour v = 11 à 16 |
| Wu-Peng, 11/12, doi 10.5281/zenodo.25062560 | m(5) ≥ 35, m(6) ≥ 69, m(7) ≥ 140 | |
| Iordanis, 04/12, doi 10.5281/zenodo.24813592 | aucun 50 ne garde 44 arêtes du 51 ; aucun 50 invariant sous 1 470 types de cycles, 13 à 25 sommets | recoupe nos recherches par groupes |
| Goyal, 13/12, doi 10.5281/zenodo.25143688 | constructions explicites, k ≥ 2^21 | sans effet pour n petit |

Lu : résumés, README Lean, début du manuscrit de Ledesma Márquez. Les preuves Lean n'ont pas été rejouées ici.
Aucune borne supérieure sous la table 2 d'Aglave et al. trouvée pour n = 8, 11, 13, 14, 16, 17 : nos bornes restent, à ce jour, sans concurrent connu. Non lus : Linzmayer-Grill (heuristique) et le corps du chapitre « An Overview of Property B » (Springer).
Le calcul m(5,13) >= 52 est abandonné (déjà démontré). Reste de l'essai du jour : à 51 arêtes et 13 sommets, toute paire est dans au moins 6 arêtes, donc tout degré est au moins 18 (comptage 7(51-λ)+28λ >= 462, puis λ = 5 exclu par SAT sur 3 configurations, sans certificat).

## Nouvelles bornes inférieures de m(5, v) (21/12) : LP sur les triples d'arêtes

Méthode, code et certificats exacts : `ideas/triples_lp/` (voir son README).

| v | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|
| Comptage simple | 48 | 48 | 39 | 39 | 34 | 34 | 31 | 31 |
| Ledesma Márquez (18/12/2026) | 52 | 52 | 42 | 42 | 37 (global) | 37 | 37 | 37 |
| **Ici** | **54** | **53** | **46** | **45** | **40** | **40** | 37 | 37 |

Chaque valeur en gras est vérifiée par `check_cert.py` (fractions exactes, sans solveur). Contrôles : le LP ne dépasse aucune
valeur connue (m(3,7) = 7 et m(4,8) = 35 retrouvés exactement ; 24 <= m(4,9) = 26 ; 24 <= m(4,10) = 25 ; 20 <= m(4,11) = 23),
et 531 lignes sont comparées à leur définition par force brute (lignes cubiques comprises). Non relu ; nouveauté établie seulement contre les sources
de la veille du 21/12.

Vers m(5) ≥ 38 : il reste à exclure 37 arêtes pour v = 19 à 26. État détaillé, y compris une fausse exclusion trouvée et retirée
(v = 21 et 23, lignes de bruit numérique) : `ideas/triples_lp/NOTES.md`.

**Relecture hostile du 21/12** (`ideas/referee/`) : les six bornes tiennent (second et troisième vérificateurs écrits à part, mêmes lignes en
fractions exactes). Le premier vérificateur acceptait en revanche des certificats falsifiés (lignes mal formées, `python -O`) ; aucun des
23 certificats n'utilisait ces failles, qui sont corrigées. Ce n'est pas une relecture par des pairs.
**37 arêtes exclues à v = 19, 20 et 26** (certificats exacts, `ideas/root_exact/`, relecture en cours) : m(5) >= 38 se ramène à v = 21 à 25.

## 21/12, tard : m(5) >= 41 est public depuis le 14/12 (J. Aziz)

<https://github.com/johnaziz23/property-b-41> : LP sur les quadruplets d'arêtes, 8 ordres (v = 21 à 28), preuve écrite et version Lean. Manqué par notre
première veille. Arithmétique des 8 certificats recalculée ici avec notre propre programme (`ideas/veille/check41.py`) ; Lean non rejoué ; non relu
par des pairs. Conséquences :
- l'objectif m(5) >= 38 est abandonné ; nos exclusions de 37 arêtes (v = 19, 20, 26) et m(5,17), m(5,18) >= 40 sont dépassées ;
- **restent les meilleures valeurs trouvées : m(5,13) >= 54, m(5,14) >= 53, m(5,15) >= 46, m(5,16) >= 45** ;
- nouvelle cible : m(5) >= 42 (41 arêtes, v = 21 à 29). Détails de la veille : `ideas/veille/veille_2.md`.

**Correction (21/12) : nos bornes pour n = 22, 23, 24, 26, 29, 31, 32 ne sont pas des records.** Le tirage aléatoire d'Erdős (1964) donne mieux dès
n = 22 (894 851 971 contre 1 227 253 898 ; facteur 11 à n = 32) : `ideas/upper_next/NOTES.md`, recalculé séparément. Elles restent des
constructions explicites. Pour n <= 21 les produits restent meilleurs. **m(16) <= 3 059 984** était déjà dans `ideas/manycomp/` sans être reporté.
**n = 6 et 7** (`ideas/lower_n67/`) : bornes à ordre fixé en cours de vérification, à ne pas citer.
**Asymptotique** (`ideas/asymptotic/`) : aucune borne générale améliorée ; un théorème pour une classe restreinte, confirmé à la relecture.
