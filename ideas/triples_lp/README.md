# Bornes inférieures de m(n, v) par LP sur les triples d'arêtes

Soit H un hypergraphe n-uniforme non 2-coloriable à K arêtes sur v sommets. Pour une coupe S, f(S) = nombre
d'arêtes monochromes. f(S) est un entier >= 1 pour TOUTE coupe. On note T[t] le nombre de triplets ordonnés
d'arêtes (répétitions permises) de type de Venn exact t = (|123|, |12 seul|, |13 seul|, |23 seul|).
T est invariant par permutation des trois arêtes : 50 inconnues pour n = 5.

Les inégalités suivantes, moyennées sur toutes les positions possibles des coupes, sont linéaires en T :

- `P` : x_e x_e' (f(S) - 1) >= 0, pour chaque intersection |e & e'| et chaque répartition de S ;
- `Q` : x_e (f(S) - 1)(f(S') - 1) >= 0, pour chaque position relative de e, S, S' ;
- `I` : x_e (f(S) - k)(f(S) - k - 1) >= 0 (f(S) est entier) ;
- `C`, `D` : (f(S)-1)(f(S')-1)(f(S'')-1) >= 0 et (f(S)-k)(f(S)-k-1)(f(S')-1) >= 0 (lignes cubiques, `gen3.cpp`) ;
- `U` : chaque e'' n'est compté qu'une fois ; `E1`, `E2`, `L` : K arêtes, K^2 paires, K triplets par paire.

Si une combinaison positive de ces lignes est < 0, il y a contradiction (Farkas). Ajouter des arêtes ou des
sommets isolés garde la non-2-colorabilité : exclure exactement K arêtes donne m(n, v) >= K + 1.

`gen.cpp` : lignes en flottant. `certify.py` : cherche les multiplicateurs et les arrondit. `check_cert.py` : **la
preuve**, en fractions exactes, bibliothèque standard seule, lignes recalculées par une autre méthode.
`test_rows.py` : compare les lignes de `check_cert.py` à leur définition par force brute.
`sdp.py` : ajoute la matrice de Gram conditionnelle (Schrijver) ; n'améliore pas les bornes.

    g++ -O2 -o gen gen.cpp; python3 certify.py 5 15 43; python3 check_cert.py certs/*.json; python3 test_rows.py
    g++ -O2 -o gen3 gen3.cpp; python3 certify3.py 5 16 44 2     # avec les lignes cubiques

Suite de l'attaque (LP enraciné, coloration gloutonne) et pièges : `NOTES.md`.
