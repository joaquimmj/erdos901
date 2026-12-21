# Table de référence : bornes sur m(n)

Bornes supérieures publiées : Aglave, Amarnath, Shannigrahi, Singh, arXiv:1602.00218v4 (Australas. J. Combin. 76 (2020)), table 2, relue en entier le 19/11/2026. Bornes inférieures : Grill–Linzmayer, arXiv:2403.05674v3. Rien de publié pour n ≥ 18.
Colonne « ici » : **non relu, non annoncé**. Voir `REPORT.md` pour le détail et le niveau de certification.

| n | Borne sup. publiée | Construction publiée | Borne inf. | Ici |
|---|---|---|---|---|
| 3 | 7 (exact) | Fano | 7 | |
| 4 | 23 (exact) | Seymour / Toft | 23 (Östergård) | |
| 5 | 51 | Abbott–Hanson : 2⁴ + 5·m(3) | 32 (33 annoncé par Agarwal, non relu) | |
| 6 | 147 | Abbott–Moser : m(2)·m(3)² | 64 | |
| 7 | 421 | Abbott–Hanson : 2⁶ + 7·m(5) | 128 | |
| 8 | 1212 | Aglave et al., multi-cœur k = 5 | 263 | **1163** : produit pondéré, `constructions/wprod1163.txt`, CaDiCaL + DRAT + Glucose |
| 9 | 2401 | Abbott–Moser : m(3)⁴ | 538 | |
| 10 | 7803 | Abbott–Moser : m(2)·m(5)² | | |
| 11 | 25449 | Mathews et al. : 15·2⁸ + 9·m(9) | | **21568** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 12 | 55223 | Abbott–Moser : m(3)⁴·m(4) | | |
| 13 | 200889 | Aglave et al., bloc modifié k = 4 | | **158061** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 14 | 528218 | Aglave et al., multi-cœur k = 5 | | **426775** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 15 | 857157 | Abbott–Moser : m(3)⁵·m(5) | | |
| 16 | 3308499 | Aglave et al., bloc modifié k = 5 | | **3059984** : produit pondéré (`ideas/manycomp/found_n16.txt`), vérifié par `verify/check_wprod.py` |
| 17 | 10375782 | Aglave et al., multi-cœur k = 7 | | **8614403** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 19 | aucune (69295337 par les récurrences publiées) | | | **57378724** : produit pondéré, vérifié |
| 22 | **894851971** (tirage aléatoire, Erdős 1964, premier moment + altération) ; récurrences : (1605775675 par les récurrences publiées) | | | **1227253898** : produit pondéré, vérifié ; explicite seulement, PAS un record |
| 23 | **1964421028** (tirage aléatoire, Erdős 1964, premier moment + altération) ; récurrences : (4128022710 par les récurrences publiées) | | | **2762815277** : produit pondéré, vérifié ; explicite seulement, PAS un record |
| 24 | **4291489579** (tirage aléatoire, Erdős 1964, premier moment + altération) ; récurrences : (6986938812 par les récurrences publiées) | | | **6704463563** : Abbott–Moser m(3)⁸·m(8) avec le nouveau m(8) ; explicite seulement, PAS un record |
| 26 | **20257166782** (tirage aléatoire, Erdős 1964, premier moment + altération) ; récurrences : (74418941476 par les récurrences publiées avec les bornes d'ici) | | | **68165636028** : produit pondéré, vérifié ; explicite seulement, PAS un record |
| 29 | **202878933035** (tirage aléatoire, Erdős 1964, premier moment + altération) ; récurrences : (1325927957008 par les récurrences publiées) | | | **1152782738670** : produit pondéré, vérifié ; explicite seulement, PAS un record |
| 31 | **930931668128** (tirage aléatoire, Erdős 1964, premier moment + altération) ; récurrences : (11008689486571 par les récurrences publiées) | | | **9024192916272** : produit pondéré, vérifié ; explicite seulement, PAS un record |
| 32 | **1987351650053** (tirage aléatoire, Erdős 1964, premier moment + altération) ; récurrences : (30493315563999 par les récurrences publiées) | | | **22883271841992** : produit pondéré, vérifié ; explicite seulement, PAS un record |

Source : `results/wprod/merged.txt` (toutes les lignes passent `verify/check_wprod.py`). Les bornes pour n = 13, 14, 17 utilisent m(8) ≤ 1163. Balayages plus larges en cours.

**Structure d'un éventuel contre-exemple pour n = 5** : m(5, 12) = 66 (comptage), **m(5, 13) ≥ 54, m(5, 14) ≥ 53, m(5, 15) ≥ 46, m(5, 16) ≥ 45** ; pour tout v, 41 ≤ m(5) (J. Aziz, 14/12/2026, public, non relu) (nos valeurs : LP sur les triples d'arêtes, certificats exacts, `ideas/triples_lp/`) ; avant cela m(5, 13) ≥ 51 par ILP (HiGHS et SCIP) : un hypergraphe 5-uniforme non 2-coloriable à 50 arêtes a au moins 14 sommets, et aucun n'est à distance 2 du 51 (à distance 3 et 4 sur ses 17 sommets).
