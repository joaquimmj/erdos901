> **Relecture du 21/12** : la section 3.1 (« les hypergraphes réguliers n'y gagnent rien ») est REFUTEE pour les hypergraphes quasi aléatoires :
> elle oublie les facteurs dus à |g&e1| = 1. Ce n'est donc pas une obstruction générale. Dans le théorème B, il faut fixer p = ln(n/t)/n et t >= 1 dans l'énoncé.
> Les autres énoncés prouvés sont confirmés ; aucune borne générale sur m(n) n'est améliorée.

# Brin « asymptotique » : la méthode de Cherkashin–Kozik et l'observation « arête toute bleue »

Statuts : **[prouvé]** = preuve complète ici ; **[flottant]** = calcul numérique en flottant (`twowit.py`,
`regular_iid.py`) ; **[heuristique]** ; **[conjecture]** ; **[mémoire]** = énoncé de la littérature cité de mémoire,
non revérifié. Rien ici ne change les bornes générales c 2^n sqrt(n/ln n) <= m(n) <= C n^2 2^n.

Résumé.
1. §1 : preuve de CK écrite en détail ; la perte sqrt(ln n) vient de la *largeur ln n / n de la fenêtre du pivot*,
   imposée par la borne d'union sur « une arête entière dans [0,a) ».
2. §2 : lemme des deux témoins (prouvé) : le 2e sommet de l'arête bleue g a lui aussi un témoin. Borne exacte
   (Prop. 3). Théorème B (prouvé) : sous une hypothèse de « degré pondéré par les recouvrements » D <= beta k/n,
   H est 2-coloriable dès que k <= 2^n sqrt(n / (8.7 + 2 ln(2 beta))). Pour beta borné c'est l'ordre 2^n sqrt(n),
   meilleur que CK d'un facteur sqrt(ln n) **dans cette classe**.
3. §3 : **obstruction** (prouvée pour la borne, pas pour l'algorithme) : dans la zone critique v ~ n^2/ln n, tout
   hypergraphe presque régulier a un recouvrement moyen lambda = n(n-1)/v ~ ln n entre arêtes par un même sommet ;
   chaque sommet partagé divise par 2 le coût d'un témoin, donc beta_eff >= lambda 2^lambda ~ n^0.69 ln n et le gain
   retombe à une constante. Combiné à la coloration équilibrée : pas de gain d'ordre pour les hypergraphes réguliers
   (flottant : t/sqrt(n/ln n) = 0.588 contre 0.573 pour CK à n = 1000). Jumeaux et cœur lourd : §3.3.
4. §4 : borne supérieure : **toute** construction aléatoire à arêtes iid (loi quelconque mu sur les n-parties, v
   quelconque), analysée au premier moment, demande k >= (1-o(1)) (e ln 2 / 4) n^2 2^n (prouvé, Jensen) : les
   pondérations ne gagnent rien ; seul un tirage *dépendant* ou une méthode au-delà du premier moment peut gagner.

Notations : H n-uniforme, k arêtes, k = t 2^n. Poids w(u) iid uniformes sur [0,1]. Coloration gloutonne : on
parcourt les sommets par poids croissant, on colorie en rouge sauf si cela rend une arête entièrement rouge, auquel
cas en bleu. Aucune arête n'est rouge. a = (1-p)/2, b = (1+p)/2, L = [0,a), C = [a,b], R = (b,1].

## 1. La preuve de Cherkashin–Kozik [prouvé ; le schéma est celui de CK, réécrit]

Lemme 1. Si g est toute bleue et u1 son sommet de plus petit poids x, il existe e1 avec e1 ∩ g = {u1}, u1 dernier
sommet de e1 (tous les autres de poids < x, et rouges).
Preuve : u1 est bleu, donc le colorier en rouge aurait fermé une arête rouge e1 dont u1 est le dernier sommet.
Les autres sommets de e1 sont rouges ; ceux de g autres que u1 viennent après u1. Donc e1 ∩ g = {u1}. □

Si x < a, e1 ⊂ L ; si x > b, g ⊂ R. D'où
  P(échec) <= 2k a^n + P1 ∫_a^b x^{n-1}(1-x)^{n-1} dx <= 2t(1-p)^n + 4 t^2 p,
où P1 = #{(g,e1) : |g ∩ e1| = 1} <= k^2 et x(1-x) <= 1/4. Avec pn = ln(4t) :
P <= 1/2 + 4t^2 ln(4t)/n < 1 dès que t <= c sqrt(n/ln n).

**Où se perd sqrt(ln n).** Deux termes : (i) arête entière dans L ou R : 2t e^{-pn}, qui oblige pn >= ln t ~ (1/2) ln n ;
(ii) paires conflictuelles : densité x^{n-1}(1-x)^{n-1} ≈ 4^{1-n} e^{-4n(x-1/2)^2}, *plate* sur la fenêtre puisque
p ~ ln n / n << 1/sqrt(n). Donc (ii) ≈ 4t^2 p : la fenêtre a une largeur ln n / n au lieu de 1/n. Sans troncature
(premier moment brut) on aurait la largeur 1/sqrt(n) (k^2 B(n,n) ~ k^2 4^{-n} n^{-1/2}, d'où t ~ n^{1/4}) ; la
troncature L/R ramène à ln n / n ; il faudrait 1/n pour sqrt(n). Toute amélioration doit montrer que la plupart des
paires conflictuelles à pivot dans la fenêtre ne mènent pas à un échec.

Note : P1 <= sum_u deg(u)^2 <= n k Δ. Le terme (ii) vaut k^2 seulement si les degrés pondérés par eux-mêmes sont
~ k/n ; sinon CK donne déjà mieux. Coloration équilibrée [prouvé] : pour une coloration uniforme avec v/2 rouges
(v pair), P(e monochrome) = 2 C(v/2,n)/C(v,n) <= 2^{1-n} e^{-n(n-1)/(2v)} (produit des (v/2-i)/(v-i) <= 2^{-1} e^{-i/v}).
Donc k < 2^{n-1} e^{n(n-1)/(2v)} suffit : le cas dur est v >~ n^2 / ln n.

## 2. Deux témoins

Lemme 2 [prouvé]. Sous l'échec, avec g toute bleue, u1, x, e1 comme au Lemme 1, et u2 le 2e sommet de g par poids
y > x : il existe e2 avec e2 ∩ g = {u2}, u1 ∉ e2, u2 ∉ e1, tous les sommets de e2 sauf u2 de poids < y.
Preuve : identique (u2 bleu ; u1 bleu donc ∉ e2 ; les sommets de g après u2 ∉ e2 ; u2 après x donc ∉ e1). □
(C'est l'observation de `ideas/triples_lp/NOTES.md` : chaque sommet de g est le dernier d'une arête autrement rouge.)

Proposition 3 [prouvé]. Pour W(g,u) = {e2 : e2 ∩ g = {u}, u1 ∉ e2} et j(e2) = |e1 ∩ e2| :
  P(échec) <= 2k a^n + Σ_{(g,e1), g∩e1={u1}} ∫_a^b x^{n-1} Σ_{u ∈ g∖u1} ∫_x^1 (1-y)^{n-2} min{1, Σ_{e2∈W(g,u)} y^{n-1-j(e2)}} dy dx.
Preuve : à (g,u1,e1) fixés, conditionnellement à w(u1) = x, w(u) = y (u = 2e sommet, les n-2 autres de g > y :
densité (1-y)^{n-2}, événements disjoints selon u), et e1∖u1 < x (proba x^{n-1}) : pour e2 ∈ W(g,u), les sommets de
e2 ∩ e1 sont déjà < x < y, les n-1-j autres sont hors de g ∪ e1, d'où P(e2∖u2 < y | ...) = y^{n-1-j}. Borne d'union
sur e2, puis min avec 1 (valable ponctuellement en (x,y)). Les cas x ∉ C sont dans le premier terme. □

Le min{1,·} est indispensable : sans lui, et avec r >= 3 témoins, la borne explose (l'intégrande
Π y_i^{n-1} (1-y_r)^{n-r} a sa masse vers y ≈ 2/3, ordre (4/27)^n >> 8^{-n} : facteur (32/27)^n) [prouvé, calcul direct].

Théorème B [prouvé]. Hypothèse (O) : pour tous (g,u1,e1) avec g ∩ e1 = {u1} et u ∈ g∖u1,
  Σ_{e2 ∈ W(g,u)} (1/a)^{|e1∩e2|} <= D,   avec D = beta k / n, beta >= 1.
Si n >= 100, k = t 2^n, 1 <= t, t^2 (8.7 + 2 ln(2 beta)) < n et 2 beta t <= n, alors H a la propriété B.
Preuve. Comme y >= x >= a, Σ y^{n-1-j} <= D y^{n-1}. Soit y* = D^{-1/(n-1)} (D y*^{n-1} = 1) et
Q(x) = (n-1) ∫_x^1 (1-y)^{n-2} min{1, D y^{n-1}} dy.
(a) Pour x <= y*, s = (n-1)(y*-x) : sur [x,y*], (1-y)^{n-2} y^{n-1} <= 4^{2-n}, donc
x^{n-1}(n-1)∫_x^{y*}(1-y)^{n-2}(y/y*)^{n-1} <= 4^{1-n}·4s·(x/y*)^{n-1} <= 4^{1-n} 4s e^{-s/y*} ; et
x^{n-1}(1-y*)^{n-1} = (x(1-x))^{n-1}((1-y*)/(1-x))^{n-1} <= 4^{1-n} e^{-s/(1-x)}. Si y* <= b, y* et 1-x sont
<= (1+p)/2, d'où x^{n-1}Q(x) <= 4^{1-n}(1+4s) e^{-2s/(1+p)} et ∫_a^{y*} <= 4^{1-n} κ/(n-1), κ = (1+p)/2 + (1+p)^2.
(b) Pour x ∈ [y*, b] : Q(x) <= (1-x)^{n-1}, contribution <= 4^{1-n}(b-y*).
Choix pn = ln(n/t) (p <= 0.046, κ <= 1.65 pour n >= 100). On vérifie y* <= b : (1+p)^{n-1} >= (n/t)(n/t)^{-(1/n+p/2)} >= n/(2t)
>= n/(2 beta t) = 2^{n-1}/D. Et y* - 1/2 >= ln(n/(2 beta t))/(2n) (car 2 beta t <= n), donc b - y* <= ln(2 beta)/(2n).
Total : P <= 2t e^{-pn} + 4t^2[ln(2beta)/(2n) + κ/(n-1)] <= (t^2/n)(2 + 2 ln(2 beta) + 6.7) < 1. □
Numérique [flottant, borne de la Prop. 3 optimisée en p] : beta = 1 : t_max/sqrt(n) = 0.381, 0.374, 0.370, 0.368 pour
n = 50, 200, 1000, 5000 (CK : t_max = 1.92, 3.42, 6.90, 14.2, soit 0.54-0.59 sqrt(n/ln n)). À n = 1000 :
beta = 0.5, 10, 100, 1000 donne t_max = 16.4, 9.15, 7.79, 7.05 contre 6.90 pour CK : la dépendance en ln beta est
confirmée, et le gain disparaît quand beta ~ n.

Mécanisme : le pivot ne compte vraiment que dans une bande de largeur O(1/n) sous y*, le point où le 2e sommet
commence à avoir un témoin probable ; la fenêtre de largeur ln n / n n'est plus payée en entier.

## 3. Où cela échoue

### 3.1 Recouvrement forcé (hypergraphes presque réguliers) [prouvé pour la borne]
Soit H régulier de degré d sur v sommets, lambda = n(n-1)/v (d = nk/v). Pour u fixé et e1 ∌ u
tirée uniformément parmi les k arêtes (on oublie la condition e1 ∌ u), E|e1 ∩ e2| = Σ_{w∈e2∖u} d/k = (n-1)d/k
= lambda pour chaque e2 ∋ u (d = nk/v) : le recouvrement moyen vaut lambda quelle que soit la structure des codegrés. Par
convexité (Jensen), Σ_{e2∋u} y^{-|e1∩e2|} >= d y^{-lambda} ≈ d 2^lambda en moyenne. L'hypothèse (O) exige donc
beta >= ~ lambda 2^lambda (la vraie quantité de la Prop. 3 aussi, en moyenne sur e1 ; la restriction e1 ∩ g = {u1}
n'est pas traitée rigoureusement : [heuristique] qu'elle ne change pas l'ordre).
Le cas difficile est lambda ≈ ln n (sinon la coloration équilibrée gagne, cf. §1) : beta_eff ≈ n^{0.69} ln n,
2 ln(2 beta) ≈ 1.39 ln n, et le Théorème B redonne t ~ sqrt(n/(1.39 ln n)) : même ordre que CK.
[flottant] max(coloration équilibrée, Théorème B avec beta = lambda 2^lambda), minimisé sur lambda :
t/sqrt(n/ln n) = 0.455, 0.486, 0.518, 0.537, 0.555, 0.575, 0.588 pour n = 10, 20, 50, 100, 200, 500, 1000
(CK : 0.573 à n = 1000). **Aucun gain d'ordre pour les hypergraphes réguliers.**
Ce n'est pas un artefact de la borne d'union : l'espérance conditionnelle du nombre de témoins de u2 est vraiment
≈ (lambda 2^lambda t/n)(2y)^n, >> 1 dans la moitié haute de la fenêtre (y* < y < b). Ajouter des témoins (u3, u4, ...)
ne change rien là : chacun a la même espérance >> 1. Pour gagner il faudrait montrer que ces témoins *manquent*
souvent malgré une espérance >> 1 (queue inférieure, type Janson), ce que la corrélation via e1 rend douteux.
[conjecture] Pour des hypergraphes aléatoires sur v = n^2/ln n sommets avec k = C 2^n sqrt(n/ln n) arêtes, la
probabilité d'échec de la coloration gloutonne aléatoire est bornée inférieurement : l'algorithme lui-même (pas
seulement l'analyse) serait limité à sqrt(n/ln n).

### 3.2 Jumeaux [prouvé]
e2 = (e1 ∖ u1) ∪ {u2} : j = n-1, le témoin de u2 est gratuit (proba 1). La contribution des jumeaux à la Prop. 3 est
T(g,e1)/(n-1) fois le terme CK, T <= n-1 : aucun gain si chaque paire (g,e1) a ~n jumeaux. Le gadget « tournesol »
(noyau S de n-1 sommets, arêtes S+u pour tout u ∈ g, plus g) atteint exactement la borne CK : g est bleue dès que S
est rouge et max S < min g, proba ≈ 2 sqrt(pi n) 4^{-n}, égale à la somme des n termes de paires. Les jumeaux sont
cependant locaux : l'exemple {S_i + a, S_i + b} ∪ {g_j ⊃ {a,b}} rend *toutes* les paires jumelles mais n'échoue pas
(le 3e sommet de g_j n'a aucun témoin). Avec r témoins tronqués (min{1,·} sur chacun, produit valable car témoins
disjoints conditionnellement indépendants) on pourrait traiter les jumeaux ; non fait.

### 3.3 Hypergraphes non réguliers : cœur lourd [ouvert]
La Prop. 3 utilise les degrés réels. Elle ne gagne rien sur les paires (g,e1) où les sommets de g sont lourds
(degré dans W(g,u) >= 2^n e^{-O(ln n)}). Un sommet de degré >= 2^n/sqrt(n) : il y en a <= n t sqrt(n) ~ n^2. Si les
arêtes ont une fraction constante de sommets dans un cœur de taille O(n^{1.5}), la coloration équilibrée du cœur rend
leur monochromie très improbable (e^{-sqrt(n)/2}), mais la combinaison « cœur équilibré + gloutonne sur le reste »
n'est pas analysée. C'est le cas mixte précis où ni CK, ni les deux témoins, ni l'argument équilibré ne concluent.

### 3.4 Classes restreintes
- Simples (|e ∩ f| <= 1) : déjà ~4^n à des facteurs polynomiaux près [mémoire : Erdős–Lovász] ; sans intérêt ici.
- Degré borné Δ = 2^n δ : la Prop. 3 avec P1 <= nkΔ donne une condition en δ ~ 1/sqrt(n ln n) au mieux ; la version
  locale de CK/RS (degré-arête <= c 2^n sqrt(n/ln n)) [mémoire] est du même ordre. Pas de gain établi.
- Classe (O) du Théorème B : gain réel sqrt(ln n / ln beta), mais §3.1 montre que la classe exclut les hypergraphes
  presque réguliers de la zone critique ; elle ne contient que des hypergraphes peu recouvrants.
- Statistiques d'intersection du LP des triples quand n croît (v ~ c n^2) : **non calculé** (le LP est à n fixé,
  coût prohibitif). Lien : à n = 5, v = 21..25, lambda = 20/v ≈ 0.8-1 ; le recouvrement moyen lambda du §3.1 est le
  paramètre asymptotique correspondant.

## 4. Borne supérieure : la perte n^2

Construction d'Erdős : v ≈ n^2/2 sommets, arêtes iid uniformes ; il faut tuer les 2^v colorations ; une arête tue une
coloration équilibrée avec proba q ≈ 2^{1-n} e^{-n^2/(2v)} ; k ≈ v ln 2 / q, minimal en v = n(n-1)/2 :
k ≈ (e ln 2/4) n^2 2^n. Le n^2 = (nombre de « bits » v ln 2) × (perte e^{n^2/2v}).

Proposition 6 [prouvé]. Soit mu une loi quelconque sur les n-parties d'un ensemble de v sommets (v pair), et H formé de
k arêtes iid de loi mu. Si E[#2-colorations propres de H] < 1, alors
  k >= ln C(v, v/2) / (-ln(1-q̄)),   q̄ = 2 C(v/2,n)/C(v,n),
et donc k >= (1-o(1)) (e ln 2 / 4) n^2 2^n uniformément en v et mu.
Preuve : E[#propres] >= Σ_{χ équilibrée} (1-q_χ)^k, q_χ = mu(arêtes monochromes pour χ). Moyenne de q_χ sur les χ
équilibrées uniformes = Σ_A mu(A) P_χ(A mono) = q̄, indépendant de mu. x ↦ (1-x)^k convexe : moyenne >= (1-q̄)^k.
Donc 1 > C(v,v/2)(1-q̄)^k. Puis q̄ <= 2^{1-n} e^{-n(n-1)/(2v)}, -ln(1-q̄) <= q̄/(1-q̄), ln C(v,v/2) >= v ln 2 - ln(v+1),
et min_v v e^{c/v} = e c en v = c = n(n-1)/2. □
[flottant] ratio au terme principal : 0.959 (n=5, k >= 362), 0.987 (6), 1.003 (7), 1.022 (10), 1.025 (20), 1.015 (50),
1.008 (100). Pour n = 5 : aucune construction iid au premier moment ne descend sous 362 arêtes (record : 51).
Conséquence : pondérer les arêtes, les sommets, ou choisir une loi structurée *iid* ne gagne rien, même d'un facteur
constant au-delà de (e ln 2/4)(1+o(1)). Ce qui échappe à la Prop. 6 : arêtes dépendantes (copies aléatoires de
gadgets, designs aléatoires, produits), altération/suppression, second moment, et la non-2-colorabilité obtenue
avec E[#propres] >= 1. La borne inférieure générale k >= 2^{n-1} (une arête tue au plus 2^{v-n+1} colorations) reste
loin. Écart actuel : n^{1.5} sqrt(ln n).

## Fichiers
- `twowit.py` : bornes CK et Prop. 3 (flottant, échelle log), `python3 twowit.py 1000 1`.
- `regular_iid.py` : §3.1 (régulier, recouvrement forcé) et Prop. 6.
Aucun bug trouvé ailleurs dans le dépôt pendant ce travail.
