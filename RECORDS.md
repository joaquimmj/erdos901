# Table de référence : bornes sur m(n)

Bornes supérieures publiées : Aglave, Amarnath, Shannigrahi, Singh, arXiv:1602.00218v4 (Australas. J. Combin. 76 (2020)), table 2, relue en entier le 19/11/2026. Bornes inférieures : Grill–Linzmayer, arXiv:2403.05674v3. Rien de publié pour n ≥ 18.
Colonne « ici » : **non relu, non annoncé**. Voir `REPORT.md` pour le détail et le niveau de certification.

| n | Borne sup. publiée | Construction publiée | Borne inf. | Ici |
|---|---|---|---|---|
| 3 | 7 (exact) | Fano | 7 | |
| 4 | 23 (exact) | Seymour / Toft | 23 (Östergård) | |
| 5 | 51 | Abbott–Hanson : 2⁴ + 5·m(3) | 32 (37 annoncé par Ledesma Márquez, non relu) | |
| 6 | 147 | Abbott–Moser : m(2)·m(3)² | 64 (70 annoncé par Ledesma Márquez, non relu) | |
| 7 | 421 | Abbott–Hanson : 2⁶ + 7·m(5) | 128 (145 annoncé par Ledesma Márquez, non relu) | |
| 8 | 1212 | Aglave et al., multi-cœur k = 5 | 263 (300 annoncé par Ledesma Márquez, non relu) | **1163** : produit pondéré, `constructions/wprod1163.txt`, CaDiCaL + DRAT + Glucose |
| 9 | 2401 | Abbott–Moser : m(3)⁴ | 538 (620 annoncé par Ledesma Márquez, non relu) | |
| 10 | 7803 | Abbott–Moser : m(2)·m(5)² | | |
| 11 | 25449 | Mathews et al. : 15·2⁸ + 9·m(9) | | **21568** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 12 | 55223 | Abbott–Moser : m(3)⁴·m(4) | | |
| 13 | 200889 | Aglave et al., bloc modifié k = 4 | | **158061** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 14 | 528218 | Aglave et al., multi-cœur k = 5 | | **426775** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 15 | 857157 | Abbott–Moser : m(3)⁵·m(5) | | |
| 16 | 3308499 | Aglave et al., bloc modifié k = 5 | | **3076791** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 17 | 10375782 | Aglave et al., multi-cœur k = 7 | | **8614403** : produit pondéré, vérifié par `verify/check_wprod.py` |
| 19 | aucune (69295337 par les récurrences publiées) | | | **57378724** : produit pondéré, vérifié |
| 22 | aucune (1605775675 par les récurrences publiées) | | | **1227253898** : produit pondéré, vérifié |
| 23 | aucune (4128022710 par les récurrences publiées) | | | **2762815277** : produit pondéré, vérifié |
| 24 | aucune (6986938812 par les récurrences publiées) | | | **6704463563** : Abbott–Moser m(3)⁸·m(8) avec le nouveau m(8) |
| 26 | aucune (74418941476 par les récurrences publiées avec les bornes d'ici) | | | **68165636028** : produit pondéré, vérifié |
| 29 | aucune (1325927957008 par les récurrences publiées) | | | **1152782738670** : produit pondéré, vérifié |
| 31 | aucune (11008689486571 par les récurrences publiées) | | | **9024192916272** : produit pondéré, vérifié |
| 32 | aucune (30493315563999 par les récurrences publiées) | | | **22883271841992** : produit pondéré, vérifié |

Source : `results/wprod/merged.txt` (toutes les lignes passent `verify/check_wprod.py`). Les bornes pour n = 13, 14, 17 utilisent m(8) ≤ 1163. Balayages plus larges en cours.

**Structure d'un éventuel contre-exemple pour n = 5** : m(5, 12) = 66 (comptage) et **m(5, 13) ≥ 53** (certificat exact, `ideas/triples_lp` ; m(5, 13) ≥ 51 aussi par ILP). Avec m(5, 14) ≥ 52 (Ledesma Márquez, non relu), un hypergraphe 5-uniforme non 2-coloriable à 50 arêtes a au moins 15 sommets, et aucun n'est à distance 2 du 51 (à distance 3 et 4 sur ses 17 sommets).
