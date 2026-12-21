# Structure de couverture à v = 25 (et 21) : ce qui est prouvé, ce qui ne l'est pas (21/12)

H : 5-uniforme, K = 37 arêtes distinctes, toutes les paires couvertes, non 2-coloriable. c(xy) = codegré.
**Bilan : v = 25 n'est PAS exclu.** Résultat net : à v = 25, au plus 18 sommets de degré 6 (LP en flottant, preuve sinon complète).

## 1. Identités (prouvé)
- Excès : somme des (c-1) = 70 à v = 25, 160 à v = 21. Excès au sommet x : 4d(x) - (v-1). À v = 25 : 4(d-6), et sum (d-6) = 35.
- À v = 25, si d(x) = 6, toutes les paires par x ont codegré 1 et le lien de x est une partition des 24 autres sommets en six 4-ensembles.
  Soit L = {d = 6}, U le reste, h = |U|, h_j = nombre d'arêtes ayant j sommets dans U. Tout l'excès est dans U :
  sum h_j = 37, sum j h_j = 185 - 6(25-h), sum C(j,2) h_j = C(h,2) + 70. Deux sommets de L n'ont qu'une arête commune.
- Conséquence (les trois identités, h_j >= 0) : h >= 4.

## 2. Lemme de Harris (prouvé, force brute OK)
Couleurs uniformes hors de w ; s arêtes par w ; X (Y) = nombre de ces arêtes toutes bleues (rouges) hors de w. Pour TOUT H,
E min(X,Y) = sum_k P(X>=k, Y>=k) <= sum_k P(X>=k)P(Y>=k) <= pi^2 + (mu-pi)^2, mu = s/2^(n-1), pi = 1-(1-2^(1-n))^s.
Preuve : {X>=k} est croissant, {Y>=k} décroissant (Harris) ; P(X=0) >= (1-2^(1-n))^s (Harris encore), donc P(X>=1) <= pi ;
X et Y ont même loi, et la somme des carrés d'une suite décroissante de somme mu et de premier terme <= pi est au plus cela.
Le gain à recolorier w au mieux, s/2^(n-1) - E min, vaut donc au moins 0,235 ; 0,269 ; 0,300 ; 0,328 pour s = 5, 6, 7, 8 (n = 5).

## 3. Fenêtre W quelconque (prouvé, force brute OK)
Chaque w de W prend sa couleur selon le signe de X_w - Y_w, calculé sur les seules arêtes de trace {w}. Alors
1 <= N0/2^(n-1) + sum_w M(s_w) + sum_{|g&W|>=2} 2^-(n-|g&W|) P(couleurs constantes sur g&W),
N0 = nombre d'arêtes évitant W, M = borne du lemme 2. (Harris : « reste de g bleu » est croissant, « W bleu » décroissant.)
Pour W = une arête f0 et H linéaire autour, tous degrés >= 7 : les deux premiers termes font 0,91 au plus ; mais le terme de f0
(les cinq couleurs égales) n'est pas borné rigoureusement en dessous de 0,1. Donc PAS de corollaire annoncé.

## 4-5. Séparation L / U à v = 25 (prouvé, LP en flottant)
Colorier U par un partage uniforme a / h-a, L uniformément, puis recolorier des sommets de L. Les six liens d'un w de L étant
disjoints, la loi de D_w = (#bleues - #rouges) est EXACTE, connaissant la partition pi(w) de h en six traces.
- (4) un ou deux sommets de L au hasard : pour deux, la seule interaction passe par leur unique arête commune ; perte <= P(les trois
  autres sommets monochromes)/2. `split25.py`. Trop faible seul (1,26 à 1,40), mais donne une coupe de plus.
- (5) m sommets de L sur UNE arête f0 : aucune interaction, coût exact sauf f0, qu'on casse avec un sommet à égalité s'il en existe un ;
  sinon coût <= P(trace de f0 monochrome et D_w force cette couleur). Linéaire en (h_j, nombre de w de type pi) à Phi = E[#mono] fixé.
  `line25.py` balaie Phi par pas de 0,02 (version relâchée sur chaque pas).
- **Résultat : h = 4, 5, 6 exclus pour K = 37 (et K = 36) : n6 <= 18.** h = 7 et plus : ouvert. À refaire en fractions exactes.
- Contrôle `test_lock.py` : AG(2,5) + 7 arêtes dans U (h = 6, 8, 11, 15) : erreur des formules < 0,003, toutes les bornes tiennent.

## 6. Où est la difficulté (numérique, exemples isolés)
Deux recouvrements presque réguliers trouvés par recuit (`near/H21`, `near/H25`, 37 arêtes) :
| | v=21 | v=25 |
|---|---|---|
| somme sur les pivots, deux premiers sommets de l'arête bleue | 0,575 | 0,646 |
| la même avec les cinq sommets | 0,477 | 0,545 |
| E min sur les couleurs d'une arête, reste uniforme | 0,605 | 0,824 |
| idem avec 5 sommets au hasard | 0,666 | 0,883 |
| échec du glouton « signe » (ordre au hasard, poids 2^-k) | 0,012 | 0,006 |
- Les quasi-plans presque réguliers sont donc très loin du seuil 1 : l'angle « presque linéaire donc coloriable » vise des H que
  l'inégalité des deux premiers sommets écarte déjà largement (au moins sur ces exemples).
- Le LP joint (`../root_exact/logs`) survit avec un profil TRÈS irrégulier : à v = 25, environ 60 % de sommets de degré 6 (15) et une
  queue de degrés jusqu'à 16. C'est ce profil qu'il faut tuer ; n6 <= 18 ne l'atteint pas encore.
- Le glouton « signe » échoue 25 à 60 fois moins que le glouton « rouge sauf » (0,30 et 0,36 arête bleue en moyenne), mais ses versions
  à deux étapes calculables sur trois arêtes ne descendent qu'à 1,14-1,16 : pas une coupe utile telle quelle.

## 7. Suite
1. Certifier h = 4, 5, 6 en rationnels (LP de 12 à 60 colonnes, une centaine de pas de Phi par h).
2. Dans le LP joint, imposer au bloc de degré 6 : L-L et L-U de codegré 1 exactement, l'excès 4(d-6) de chaque sommet porté par U seul,
   et n6 <= 18. Ajouter les coupes (5) moyennées par classe j.
3. Pour h = 7..12 : deux arêtes de L à la fois, avec la loi exacte de l'unique arête commune à chaque couple.
Aucun travail GitHub Actions nécessaire à ce stade (tout tient sous la minute).
`near/*.cpp` : arguments v puis les arêtes en masques de bits (la ligne « H » des fichiers, sans le H) ; `greedy.cpp` : v, pas de recuit.
