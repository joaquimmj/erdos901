# Recherche exhaustive pour v = 21..25, K = 37 : estimation, et une inégalité bien plus forte que prévu

Statuts : [P] prouvé, [N] appuyé numériquement (flottant ou échantillonné), [C] conjectural.

## 1. Inégalité à racines exactes
T = ensemble de t sommets, F = arêtes touchant T, r = K - |F|, n = v - t, P5(n) = (C(a,5)+C(n-a,5))/C(n,5), a = n//2.
Une coloration de V\T est « prolongeable » si T peut être colorié sans arête monochromatique dans F.

- (A) [P] Si H n'est pas 2-coloriable, les r arêtes évitant T frappent toute coloration prolongeable. Donc pour toute loi w sur les
  colorations prolongeables, r >= 1 / max_e P_w(e monochromatique). Le meilleur w donne tau(F) (LP) et il faut r >= tau(F).
- (B) [P] Cas simple (loi équilibrée uniforme) : U(T) = r P5(n) + P(non prolongeable) >= 1 pour TOUT T.
- (C) [P] Moyenne sur T : il existe T de taille t avec r <= floor(K C(v-5,t)/C(v,t)).
  t = 5, K = 37 : r <= 7, 8, 9, 10, 10, 11 pour v = 21..26. t = 4 : 11, 12, 12, 13, 14, 14.
- (D) [P] Mesure produit : si L a m blocs de taille k, P(un bloc rouge et un bloc bleu) <= (1-(1-2^-k)^m)^2. Preuve : « aucun bloc rouge »
  est décroissant, « aucun bloc bleu » croissant ; Harris deux fois. Faux en général pour la loi équilibrée : ne pas transposer.

Tests : (A) sur Fano, K_5^3, Seymour-Toft (23 arêtes, n = 4), tous les T de taille 1, 2, 3 (`test_game.py`) : jamais violé, égalité à 1e-2
près. (B) sur Fano, Seymour-Toft (exact) et `constructions/aht51.txt` (échantillonné ; U = 0,999 à t = 5, 6, bruit) : `phi.cpp`, `tst51.py`.
(D) : 300 cas aléatoires. `adv.cpp` recoupé exactement à v = 14.

## 2. Conjecture centrale [C], appuyée par recherche locale [N]
Pour K = 37, v = 21..26, t = 5 : toute famille F avec r <= borne (C) vérifie U < 1. Elle entraîne à elle seule qu'il n'y a pas de
contre-exemple à ces ordres. Contraintes imposées à l'adversaire : seulement r et la couverture des paires de T (aucun degré).

max U trouvé (`RFIX=r ./adv v 37 secondes graine 1 1 1 1 1`, 4 à 6 s, 1 graine sauf mention) :

| v | 21 | 22 | 23 | 24 | 25 | 26 |
|---|---|---|---|---|---|---|
| t = 4 (r de (C)) | 0,832 | 0,877 | 0,912 (r = 13) | 0,937 | 0,983 (3 graines : 0,975 à 0,983) | 1,006 |
| t = 5 (r de (C)) | 0,781 | 0,801 | 0,845 | 0,879 | 0,912 | 0,942 |

À v = 25, t = 4, U baisse avec r (r = 12, 8, 3 : 0,953, 0,900, 0,817). À t = 5, seul le r maximal a été sondé.
Si de plus les degrés sont ceux des sommets de plus haut degré et les codegrés sont 1 ou 2 : t = 4, U <= 0,64 à v = 21, 0,71 à v = 23
(codegré 1), 0,79 à v = 25. K = 40, t = 5 : 0,864 (v = 21), 0,921 (v = 23), 0,987 (v = 25).

ATTENTION : la recherche locale MINORE le maximum. Ce n'est pas une preuve. Il manque une MAJORATION certifiée de max U.
L'extrémal trouvé à t = 4 ressemble souvent à une étoile (presque toutes les arêtes par un sommet de T).

## 3. Filtre LP tau(F) (`game.cpp`)
Descente miroir ; toute loi w donne une minoration valable de tau, mais calcul en float32, non certifié.
- v = 21, d = 9, une racine : tau >= 28,00 (il faut > 28) pour 3 liens aléatoires sur 3, 0,5 s. 6 liens structurés : 29,96 à 30,12, 3 s
  (plafond 30,76). d = 10..15 : 15 sur 15 exclus.
- Deux racines, H aléatoires couvrants : v = 21 : 29,6 contre 20 et 23 arêtes ; v = 22 : 29,5 contre 21 et 23 ; v = 24 : 26,8 contre 21
  et 24. Trois racines, v = 21 : 32,4 contre 15 et 17.
- v = 25, x de degré 6 (couplage parfait), y dans un bloc de x : degrés (6,6) : 26,07 contre 26 ; (6,7) : 25,97 contre 25 ;
  (6,8) : 25,89 contre 24. Un cas chacun, 20 à 26 s.
- Couplage parfait seul (LP par orbites, `resid.py`) : v = 25 : 27,375 avec couverture des paires, contre 31 : insuffisant.

## 4. Nombre de cubes
Classes d'isomorphie de m blocs de taille 4 (Burnside, `count.py`, blocs quelconques, couverture non imposée donc majorant), 21 points :
m = 5 : 5 532 ; 6 : 200 583 ; 7 : 1,2e7 ; 8 : 9,8e8 ; 9 : 1,1e11 ; 10 : 1,6e13 ; 12 : 6,3e17.

| ordre | cubes | nombre (ordre de grandeur) | temps / cube | total |
|---|---|---|---|---|
| 21 | lien d'un sommet de degré 9 | <= 1e11 | 0,5 s | ~1e9 min |
| 22, 23 | idem, plafond 28,5 contre 28 | <= 1e11 | > 5 s | > 1e10 min |
| 24 | deux liens (15 arêtes) | > 1e15 | 4 s | hors de portée |
| 25 | (6,6) | >= 155 | 20 s | ~1 h, mais ne couvre pas tous les cas |
| 25 | (6,7) | ~1e7 (estimation grossière) | 25 s | ~4e6 min |

Conclusion : l'énumération brute (SAT/ILP + cubes) n'est faisable à aucun ordre, ni en 600 ni en 5 000 minutes. L'ordre le plus
accessible est v = 21 (plus grande marge de U et de tau, colorations les moins nombreuses), puis 22, 23, 24, 25.
Il faut majorer max U sans énumérer F.

## 5. Vers un certificat de max U
Borne découplée [P] : P(non prolongeable) <= somme des p(L_x) + somme sur les paires des conflits + chemins de conflits.
Pièces maximales trouvées (`pmax.cpp`, `piece.cpp`, minorants), codegrés 1, hors chemins : t = 3 : v = 21 : 0,382 + 0,559 = 0,94 ;
v = 22 : 0,98. t = 4 : v = 21 : 1,00 ; v = 25 : 1,06. Donc presque suffisant ; les chemins et les codegrés > 1 restent à traiter.
Gains possibles : loi w inclinée au lieu de la loi uniforme (1 à 4 arêtes gagnées au § 3), retrancher P(e mono et non prolongeable).

## 6. Travaux proposés (aucun lancé)
1. Campagne `adv` t = 5, v = 21..26, chaque r de 0 à la borne (61 couples), 10 graines de 60 s : 610 min. Teste la conjecture ; un seul
   U >= 1 la réfute (il faudrait alors ajouter les degrés).
2. Max exact de p(L) sur toutes les classes : m = 5 : < 1 min ; m = 6 : ~10 min ; m = 7 : ~400 à 700 min (2 à 3 ms par classe, estimé).
3. Max exact des pièces (L_x, L_y, C) : ~1e13 classes, infaisable tel quel ; demande un élagage non encore conçu.
