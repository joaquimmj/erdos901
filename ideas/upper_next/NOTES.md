# Brin « upper » : bornes supérieures (21/12/2026)

Rien n'est relu. Niveaux : **prouvé** (argument complet), **certifié** (calcul exact), **flottant**, **heuristique**.

## 1. Les lignes n = 22, 23, 24, 26, 29, 31, 32 de RECORDS.md sont battues par la borne aléatoire d'Erdős

Borne d'Erdős (1964), rien de nouveau : on tire m n-ensembles au hasard parmi v sommets ; l'espérance E du nombre de
colorations propres vaut somme_a C(v,a) q_a^m (q_a = 1 - (C(a,n)+C(v-a,n))/C(v,n)). Les colorations propres vont
par paires complémentaires, donc si E < 2 il existe un tirage sans coloration propre : m(n) <= m. Variante avec
altération : un tirage a au plus E/2 paires propres ; on ajoute une arête monochrome par paire :
m(n) <= m + floor(E/2). Les deux sont **prouvées** (premier moment). Le m final est **certifié** : q^m <= exp(-m p)
(inégalité exacte), m p en fraction exacte, exp au module decimal à 60 chiffres, marge 1e-30 par terme
(`erdos_random.py`, `alter_run.py`). La recherche de v et de m est flottante (n'affecte que l'optimalité, pas la validité).
Contrôle : n = 3..8 donne 20, 82, 276, 833, 2331, 6249, tous au-dessus des valeurs connues.

| n | ici (produit, RECORDS) | aléatoire + altération (certifié) | rapport |
|---|---|---|---|
| 17 | 8 614 403 | 16 274 590 | produit meilleur |
| 18 | 17 294 403 (Abbott–Moser) | 36 771 496 | produit |
| 19 | 57 378 724 | 82 415 176 | produit |
| 20 | 155 599 623 (Abbott–Moser) | 183 337 839 | produit |
| 21 | 346 711 603 (Abbott–Moser) | 406 139 450 | produit |
| **22** | 1 227 253 898 | **894 851 971** | aléatoire 1,37x meilleur |
| **23** | 2 762 815 277 | **1 964 421 028** | 1,41x |
| **24** | 6 704 463 563 | **4 291 489 579** | 1,56x |
| **26** | 68 165 636 028 | **20 257 166 782** | 3,4x |
| **29** | 1 152 782 738 670 | **202 878 933 035** | 5,7x |
| **31** | 9 024 192 916 272 | **930 931 668 128** | 9,7x |
| **32** | 22 883 271 841 992 | **1 987 351 650 053** | 11,5x |

Toutes les valeurs : `alteration.txt` (sans altération : `erdos_random_13_32.txt`). Conséquence : pour n >= 22 les lignes
de RECORDS ne sont pas des records de m(n), seulement des bornes **explicites** (constructives). « Rien de publié pour
n >= 18 » est trompeur : le théorème d'Erdős donne une valeur numérique pour tout n. À corriger dans RECORDS.md,
REPORT.md et l'article (pas fait ici : hors de mon répertoire). Pour n <= 21 les produits restent meilleurs que
l'aléatoire (facteur 1,17 à 2,1).

Hybride « squelette aléatoire sur composantes lourdes » (même premier moment sur les 2^p colorations des composantes) :
**heuristique négative**. Un ensemble à j composantes de poids u coûte m(u)^j pour une probabilité de monochromie
~2^{-j(u-1)} fois celle d'un ensemble de singletons ; m(u)/2^{u-1} = 1,5 ; 1,75 ; 2,9 ; 3,2 pour u = 2..5, et le
gain sur la pénalité de recouvrement n'est que d'un facteur ~exp(2j(u-1)/n). Valeurs flottantes (u = 2..5,
squelettes purs) toutes pires : colonne `u=` de `erdos_random.py`.

## 2. m(16) <= 3 059 984 existe déjà dans le dépôt mais n'est pas reporté

`ideas/manycomp/found_n16.txt`, dernière ligne (poids 5,5,5,5, huit 3, un sommet ; 36 ensembles). Repassé ici par
`verify/check_wprod.py` (code indépendant, énumération des 2^13 colorations) : **OK, coût recalculé 3 059 984**.
RECORDS.md et REPORT.md donnent 3 076 791. Aucun impact en cascade trouvé (n = 32 via 3·m(16)^2 reste au-dessus).

## 3. n = 5 : ce que le LP sur les triples impose à un exemple à 38..50 arêtes (flottant)

LP couvert par paires (`../triples_lp/lp3.py 5 v 1 K0 --pairs`), plus petit K non exclu, **flottant** sauf v <= 18
(certificats existants) :

| v | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| K >= | 46 | 45 | 40 | 40 | 37 | 37 | 35 | 35 | 34 | 34 | 34 | 38 | 39 | 41 | 43 | 48 | 50 (degrés) |

(v = 13, 14 : 54, 53 certifiés. v >= 32 : impossible pour K <= 50, car degré >= ceil((v-1)/4) et 5K >= somme.)
Donc un 5-uniforme non 2-coloriable à K arêtes a : K = 46..50 : 15 <= v <= 31 (K = 50) ; K = 45 : 16..29 ;
K = 41..44 : 17..28/29 ; K = 40 : 17..27 ; K = 38, 39 : 19..26/27 (v = 19 exclu pour K = 37 seulement, NOTES de triples_lp).

Profil des intersections (`lp_profile.py`, N_i = paires ordonnées d'arêtes avec |e & e'| = i) : à K = 50, v = 17, le LP
laisse chaque N_i libre de 0 à son maximum (le 51 : N1 = 2040, N3 = 510, N0 = N2 = N4 = 0). Près de la borne il
contraint : v = 17, K = 41 : N1 dans [903, 1321], N2 dans [22, 462], N3 dans [82, 354], N0 <= 120, N4 <= 84.
Degrés (`deg_scan.sh`, LP enraciné `rlp.py`) : K = 50, v = 15 : degrés 6..27 permis (4, 5, 28..32 exclus, marges
<= 4e-4, donc douteuses) ; v = 16 : tout degré 4..30 permis. **Conclusion négative** : à 45..50 arêtes le LP ne fixe
que la plage d'ordres ; il ne guide pas une recherche au-delà. Seule information exploitable : pour K <= 44, v >= 17,
et pour K <= 39, v >= 19.

## 4. Pistes regardées et écartées sans calcul lourd

- Gadgets « critique moins une arête, sommets de l'arête en ports » : se ramènent à des squelettes sur des sommets
  isolés (toute famille de morceaux s'aplatit en singletons), déjà couverts par les balayages exacts (<= 10 sommets
  isolés) et par `ideas/genskel`.
- Troncature avec choix par n-uplet du sommet retiré (généralise les faces de `ideas/cheapfaces`) : pour des
  composantes linéaires (Fano, AHT) un n-ensemble tronqué détermine le n-uplet ; aucun gain possible.
- Remplacement d'un ensemble du squelette (fenêtre A+B de 1163, 24 sommets) : déjà prouvé sans gain par LP
  (`ideas/bigwindow/logs/l1163.jsonl`).

## Fichiers
`erdos_random.py` (borne aléatoire certifiée), `alter_run.py` (altération), `alteration.txt`, `erdos_random_13_32.txt`,
`lp_profile.py`, `deg_scan.sh`, `deg_scan_K50.log`, `lp_pairs_scan2.log`, `jobs.txt` (lot proposé, non lancé).
