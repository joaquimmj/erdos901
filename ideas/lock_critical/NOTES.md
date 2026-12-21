# Angle « criticité » (lock_critical) — 21/12

But : voir si la criticité d'un contre-exemple à 37 arêtes donne de nouvelles lignes pour le LP sur les triples
(v = 21..25). Réponse courte : **non**. Les conséquences de la criticité se traduisent bien en lignes linéaires,
toutes testées par force brute, mais elles sont **inactives** aux optima des LP actuels, et un argument simple
explique pourquoi. En revanche, on obtient un résultat utile sur la dépendance à la borne non arbitrée (§1).

Statuts : [P] prouvé, [N] soutenu numériquement (flottant), [C] conjectural.

## 1. Dépendance à la borne publiée m(5) >= 37 (non arbitrée)

- [P] Une H non 2-coloriable à 37 arêtes est arête-critique **si** m(5) >= 37 (H - e a 36 arêtes).
- [P] **La chaîne LP actuelle n'a pas besoin de m(5) >= 37**, à condition de ne pas utiliser la criticité.
  Soit H non 2-coloriable avec au plus 37 arêtes. (a) On identifie deux sommets jamais ensemble tant qu'il en existe
  (H reste 5-uniforme et non 2-coloriable ; des arêtes peuvent se confondre, |E| ne fait que baisser) : toutes les
  paires deviennent couvertes. (b) Alors v <= 26 (à v >= 27, tout degré est >= 7 et 7v > 185). (c) On ajoute des
  arêtes jusqu'à 37 exactement : la couverture des paires et la non-2-colorabilité sont conservées. (d) Les LP
  « K = 37 exactement, paires couvertes » pour v = 19..26 et les certificats m(5, v) >= 40.. pour v <= 18 concluent.
  Donc un succès complet donnerait m(5) >= 38 **et** redémontrerait m(5) >= 37 au passage.
- [P] Si l'on veut des lignes de criticité, il faut un contre-exemple minimal en arêtes : K0 <= 37 arêtes, critique.
  L'argument (c) ne marche plus (ajouter une arête détruit la criticité). Il faut alors exclure séparément chaque
  K0 entre la borne déjà acquise à ce v et 37. Coût modeste : à v = 21 le LP non enraciné (`lp3.py 5 21 1 --pairs`)
  donne déjà K0 >= 35 [N], donc K0 ∈ {35, 36, 37}. Mais vu §3, ce n'est pas utile.
- Recommandation : **ne pas** mettre de lignes de criticité dans les certificats ; la preuve reste alors
  indépendante de la borne non arbitrée.

## 2. Énoncés obtenus (H critique, 5-uniforme ; témoin de e = coupe (R, B), e ⊂ R seule arête monochrome)

- [P] L1 (verrou) : pour tout e et tout u ∈ e il existe e' avec e ∩ e' = {u} (et e' − u ⊂ B_e).
  Preuve : basculer u dans B ne peut pas donner une coloration propre.
- [P] L2 (témoin) : B_e est indépendant, R_e ne contient que e. Si |R_e| est maximal parmi les témoins de e, tout
  z ∈ B a une arête g avec g ∩ B = {z} (donc n_4 >= |B| arêtes de type 4|1). Si |B_e| est maximal, tout
  w ∈ R − e a une arête g avec g ∩ R = {w}.
- [P] L3 (échange u ∈ e, z ∈ B) : #{g : g ∩ B = {z}, u ∉ g} + #{e' : e' ∩ R = {u}, z ∉ e'} >= 1.
  Mais c'est f(R − u + z) >= 1 : **déjà impliqué** par « f >= 1 partout ». Plus généralement, toute condition
  « du second ordre » autour d'un témoin est de la forme f(S) >= 1 : la criticité n'ajoute que l'**existence**
  d'une coupe avec f = 1 et arête monochrome prescrite, pour chaque arête.
- [P] L4 (lien) : dans le lien L_u (4-ensembles), tout membre a un membre disjoint ; d(u) >= 2. À v = 21 les parties
  extérieures des 5 arêtes-verrous de e sont 5 quadruplets dans les 16 sommets hors de e : chevauchement total >= 4,
  et leur réunion ne contient aucune arête.
- [P] L5 (sommet) : H − u (sommet et arêtes) est 2-coloriable, et toute coloration propre de H − u rend monochrome
  un membre rouge ET un membre bleu de L_u. La seconde partie est impliquée par f >= 1 ; la première est existentielle.
- [P] L6 (Seymour, classique) : toute partie X touche au moins |X| arêtes, donc K >= v. Inutile ici (37 > 26).
- [P] L7 (comptage global des témoins) : #{S : f(S) = 1} >= K. Inutile : pour **toute** H non 2-coloriable à
  37 arêtes (critique ou non), comme f est entier >= 1, 1[f = 1] >= 2 − f, donc sur les coupes équilibrées
  P(f = 1) >= 2 − E f, avec E f = 37 · (C(r,5) + C(v−r,5)) / C(v,5) :
  v = 21 : E f = 1.298, P(f=1) >= 0.70 (>= 2.4e5 coupes) ; v = 23 : 1.379, >= 0.62 ; v = 25 : 1.448, >= 0.55.
  Il y a donc des milliers de coupes à f = 1 par arête en moyenne : l'existence de témoins est « gratuite » en
  moyenne, et c'est précisément le régime v = 21..25 (E f ≈ 1.3–1.45) où le LP échoue.

## 3. Lignes linéaires et tests

Toutes les lignes viennent de produits de facteurs >= 0 : (a_e(u) − 1), x_g, avec a_e(u) = #{e' : e' ∩ e = {u}}.

| Fichier | Lignes | Test force brute | Effet |
|---|---|---|---|
| `lock3.py` (LP non enraciné de `lp3.py`) | A : P_1 >= nK ; B : Σ_e Σ_{u≠w} (a_e(u)−1)(a_e(w)−1) >= 0 ; R_j / O_j : (a_e(u)−1) x_g, u dans / hors de e ∩ g | `test_lock3.py` : triangle, Fano, K_5^3, K_7^4, Seymour–Toft 23 ; valeurs identiques au calcul direct | [N] v = 21 : plus petit K ouvert = 35 avec et sans (aucun multiplicateur non nul) |
| `rlock.py` (LP enraciné de `rlp.py`) | mêmes lignes séparées par le masque racine, + verrou en la racine (AX, BX, CX) | `test_rlock.py` : Fano, K_5^3, K_7^4, Seymour–Toft, toutes racines ; témoin négatif non critique violé (−12) | [N] v = 21, d = 9, avec coupes `blue2` : somme bleue toujours 1.0000, non exclu ; aucun multiplicateur de criticité |
| `wlp1.py` | LP de niveau 1 enraciné en un témoin (R, B), types (|g∩e|, |g∩(R−e)|, |g∩B|), modes N / I (R maximal) / II (B maximal) | contrôlé sur Fano (n=3, v=7 : borne 7 = vraie valeur) | [N] v = 21 : >= 29.5 ; v = 25 : >= 30.1 |
| `wlp2.py`, `thr.py` | niveau 2 enraciné en un témoin : paires d'arêtes par (|f∩R|, |g∩R|, ∩R, ∩B), produits de (f(S)−k), degrés, codegrés, flips autour du témoin | `test_wlp2.py` : toutes lignes >= 0 et égalités exactes sur les témoins de Fano, K_5^3, K_7^4, Seymour–Toft | [N] n=4, v=10 : 23 (vrai : 25) ; n=5 v=21 : 32 (mode I : 33), v=25 : 31. Témoin ≈ coupe quelconque (mode F : 32) |

Conclusion numérique [N] : le niveau 2 enraciné en un témoin ne gagne rien sur une coupe quelconque, et les
lignes de verrou au niveau 3 sont lâches. La criticité est **redondante** au niveau des LP moyennés.

## 4. Pourquoi (argument heuristique, [C] pour la partie « redondance générale »)

La criticité équivaut à : pour chaque e il existe S avec mono(S) = {e}. Tout le reste (verrous, échanges, chaînes
de recoloriage) est une instance de f >= 1, déjà dans le LP. Une contrainte existentielle par arête ne peut
contraindre un LP moyenné que si les coupes à f = 1 sont rares ; L7 montre qu'elles sont au contraire majoritaires
à v = 21..25. Les lignes de verrou (a_e(u) >= 1) sont de même satisfaites avec beaucoup de marge dans tout point
où la plupart des coupes équilibrées ont une seule arête monochrome (chaque arête est alors l'arête unique de
nombreuses coupes, et basculer un sommet de e crée une arête 1|4 dans presque toutes).

## 5. Ce qui resterait à essayer (non recommandé), avec coût

- Niveau 3 enraciné en un témoin (triplets d'arêtes, régions de Venn coupées par R/B) : code C++ nouveau,
  ~10^4 inconnues ; le niveau 2 ne montre aucun gain, espérance faible. Non lancé.
- Confirmation de l'inactivité de `rlock.py` + `blue2` à v = 22..25, d = 6..11 : 2 × 24 jobs de ~1 min
  (`python3 blk.py 5 v 37 d 0|1`), ~50 min au total, 1 cœur. Priorité basse.

Fichiers : `wlp1.py`, `wlp2.py`, `thr.py`, `test_wlp2.py`, `lock3.py`, `bnd3.py`, `test_lock3.py`, `rlock.py`,
`test_rlock.py`, `blk.py`.
