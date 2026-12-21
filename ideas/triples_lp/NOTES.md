> **Dépassé (21/12)** : m(5) >= 41 est public depuis le 14/12 (J. Aziz). La cible est maintenant 41 arêtes, voir `REPORT.md`.

# État de l'attaque de m(5) >= 38 (21/12)

But : exclure tout hypergraphe 5-uniforme non 2-coloriable à K = 37 arêtes. Publié : m(5) >= 37.
Un contre-exemple minimal est couvert par paires (sinon on identifie deux sommets). À 37 arêtes, l'ordre v est donc
au plus 26 (à v = 27, tout degré est >= 7 et 7*27 = 189 > 185).

## Statut par ordre v, K = 37
- v <= 18 : exclu, certificats exacts (`certs/`, `check_cert.py`) : m(5,13)>=54, 5,14>=53, 5,15>=46, 5,16>=45, 5,17>=40, 5,18>=40.
- v = 19, 20, 26 : exclus, certificats exacts dans `../root_exact/certs` (`check_root.py` : v = 19, racine de degré minimal 5..9 ;
  `check_joint.py` : v = 20 et 26, toutes les racines ensemble). Relecture hostile en cours.
- v = 21..25 : OUVERT. C'est tout ce qui manque pour m(5) >= 38.

## Outils
- `rgen.cpp`, `rlp.py` : LP sur les triples, enraciné en un sommet x de degré d (218 inconnues). `test_rgen.py` : force brute.
- `rgen2.cpp`, `rlp2.py` : deux racines x, y (degrés, codegré) ; 1026 inconnues. `test_rgen2.py` : force brute.
- `ipm.py` : point intérieur dense (max de la marge). `theta_ipm.py` : max de theta avec coupes gloutonnes (NE CONVERGE PAS, à réparer).
- `rcrit.py`, `rcrit2.py` : coupes de la coloration gloutonne (point critique). `blue.py`, `blue2.py` : coupes « arête toute bleue ».
  `condblue.py` : les mêmes, conditionnées à une arête e0.

## Arête toute bleue
Colorier les sommets dans un ordre : rouge, sauf si cela termine une arête rouge. Aucune arête n'est rouge, donc une arête g est
toute bleue, et CHAQUE sommet de g est le dernier sommet d'une arête. En moyenne sur les ordres (x en premier), la somme sur le
pivot i (premier sommet de g) d'une borne locale est >= 1. `blue2.py` calcule la meilleure borne locale au niveau des triples.
Pour K = 37, d = 9, le LP à une racine atteint exactement 1 : il faudrait gagner entre 2 et 5 % à v = 21, plus de 5 % à v = 25.

## Pièges rencontrés
- Lignes de bruit : une ligne nulle à l'arrondi près (~1e-12), une fois renormalisée, devient une fausse contrainte. Une première
  version de `ipm.py` « excluait » ainsi v = 21 et v = 23 à deux racines : c'était FAUX. Après correction ces cas sont ouverts.
- Coefficients de p(a,b) bornés dans la mauvaise échelle (rcrit2) : corrigé.
- Le simplexe de HiGHS cycle sur ces LP dégénérés : limite d'itérations et repli dans `rlp.py`.
- Toute exclusion flottante doit être confirmée par un certificat en fractions exactes avant d'être annoncée.
- Niveau 4 (`../quads_lp`, quadruplets d'arêtes, lignes testées) : pas de gain net sans degrés ni coupes gloutonnes.
