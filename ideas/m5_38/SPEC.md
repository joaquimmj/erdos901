# m(5) >= 38: statement, proof of every inequality, certificate format

Status: DRAFT, to be audited. Nothing here is claimed until the exact checker accepts all certificates.

## 1. Reduction
Claim(K): every 5-uniform hypergraph with exactly K distinct edges is 2-colourable (some S ⊆ V such that no edge lies in S or in V\S).
If a non-2-colourable H has fewer than K edges, add edges: still non-2-colourable. So Claim(37) gives m(5) >= 38.
Take a counterexample with exactly K edges and v = |V| minimal. If a pair x,y lies in no edge, identify x and y: all edges keep 5 points, a proper
colouring of the quotient lifts, so the quotient is non-2-colourable; edges that became equal are replaced by new 5-sets (there are at least K 5-sets
on v-1 vertices when v-1 >= 9, and v >= 9 always since a hypergraph on <= 8 vertices is 2-coloured by any 4+4 split). Contradiction with minimality.
Hence every pair is covered, every degree is >= dmin = ceil((v-1)/4), and v*dmin <= 5K, C(v,2) <= 10K. For K = 37: v <= 26.
v <= 18 is excluded by the older exact certificate cert_5_18_37 (no covering hypothesis; pad with isolated vertices). Remaining: v = 19..26.

## 2. Variables
H as above on v vertices, K = 37. An ordered 4-type is m = (m_1..m_15), m_s = number of vertices lying in exactly the edges e_i, i in s (s = bitmask, bit 0 = e1).
Sum over s containing i is 5 for each i; m_0 = v - sum >= 0. T[m] = number of ordered 4-tuples of edges of H (repetitions allowed) with type m.
T[m] is the same for the 24 permutations of the edges: one unknown per orbit (1062 orbits, 15791 ordered types when v >= 20). T >= 0.
A count over ordered r-tuples, r < 4, is read as the 4-type with the last edge repeated. ONE = type with e1=e2=e3=e4: T[ONE] = K.
If d(m) = number of distinct edges among e1..e4 in type m, then T[m] <= K^d(m).
Equalities EQ[σ], for every ordered 3-type σ: sum over ordered 4-types m extending σ of T[m] = K * T[σ with e4=e3].

## 3. Base rows (all >= 0)
Fix an ordered nf-type of fixed edges, given as region sizes m0,...,m_{2^nf - 1} (index = bitmask over the fixed edges, m0 = vertices in none).
row = sum over ordered nf-tuples of edges with that type, of the average over all placements described, of a product of integers that is >= 0:
f(S) = number of edges inside S or inside V\S (integer, >= 1 for every S because H is not 2-colourable); deg(x) integer >= dmin; cod(x,y) integer >= 1.
For S: uniformly random S with exactly c_s vertices in region s.  x uniform in region a; y uniform in region b, y != x.
  P:m|c     nf=3  f(S)-1                          I<k>:m|c  nf=2  (f-k)(f-k-1)              T<k>:m|c  nf=1  (f-1)(f-k)(f-k-1)
  F:s,k,l   nf=0  |S|=s,  (f-k)(f-k-1)(f-l)(f-l-1)
  D:m|a     nf=3  deg(x)-dmin                     DD<k>:m|a nf=2  (deg-k)(deg-k-1)
  C:m|a,b   nf=3  cod(x,y)-1                      CC<k>:m|a,b nf=2 (cod-k)(cod-k-1)
Expanding the product, each term is a sum over extra edges, i.e. a linear form in T (constants use T[ONE]/K when nf = 0).

## 4. Order rows
Give the vertices an order. Go through it: a vertex is RED if it is the last vertex of an edge whose four other vertices are all blue, otherwise BLUE. No edge is all blue. H is not
2-colourable, so some edge f is all red. Each y in f is then last in an edge e_y whose other vertices are blue, so e_y ∩ f = {y}. Hence, for EVERY order:
(*) there is an edge f such that each y in f is the last vertex of some edge e_y with e_y ∩ f = {y}.
Consequences used: the first vertex y1 of f is last in e_{y1} and first in f; the first two vertices y1,y2 of f are "forced".

Random order, k in {1,2,3,4}: e0 a fixed edge, P a uniformly random k-subset of e0 placed before everything, e0\P after everything, the v-5 other vertices get iid uniform times in [0,1].
(k = 0: no e0, all v vertices iid uniform.)
A vertex of P has at most 3 vertices before it, so it is last in no edge: the f of (*) avoids P; in particular f != e0. Let j = |f ∩ e0|, so f ∩ e0 is late and f has 5-j free vertices.
Let t* be the time of the first vertex of the f of (*) (choose one f by any rule). The events {t* in cell a}, a = 0..G-1, cell a = [a/G,(a+1)/G], partition the space, so
1 <= sum over a of min(V_a, F_a), and we may choose either one for each a.

V_a (vertex count): expected number of free x with t_x in cell a, x last in some edge e and x first in some edge f. Condition on P and t_x = t. The e must have e∩e0 ⊆ P, probability t^(4-i), i = |e∩e0|;
the f must have f∩e0 ∩ P = ∅, probability (1-t)^(4-j). By Harris, the e's give at most X = 1-prod_i (1-t^(4-i))^(n_i), the f's at most Y = 1-prod_j (1-(1-t)^(4-j))^(n'_j), and the joint probability
is at most X*Y (increasing against decreasing). n_i, n'_j = numbers of such edges at x given P.

F_a (edge count): sum over f, over ordered pairs (y1,y2) of free vertices of f, of the probability that y1,y2 are the two first of f, t_{y1} in cell a, both forced. The other free vertices of f come after t2.
Given t1 < t2, let E1 = {e : e∩f={y1}, e∩e0 ⊆ P}, E2 likewise for y2. Three upper bounds, choose one for each (j, cell a of t1, cell b of t2):
  kind 0: 1.
  kind 1: Q = 1-prod_{e in E1}(1-t1^(4-i)), i = |e∩e0|   (Harris).
  kind 2: order E1; let I be the first e in E1 whose other vertices are all before t1. P(I=e) <= q_e = t1^(4-i) and sum_e P(I=e) <= Q. Given I = e, the probability that some e2 in E2 is realised is at most
          g_e = 1-prod_{e2 in E2}(1-t2^(4-i2-z)), i2 = |e2∩e0|, z = |(e∩e2)\e0| (Harris: the conditioning "e realised" fixes vertices before t1 < t2; "earlier ones not realised" is increasing in the times, the target decreasing).
          If g_e <= A2 + sum_{i2,z} b[i2,z] c_e[i2,z] with A2, b >= 0 and b[i2,z] >= b[i2,0], c_e = counts, then
          P <= (A1 + sum_i B1_i n_i)(A2 + sum_{i2} b[i2,0] C_{i2}) + sum_e q_e sum_{i2,z} (b[i2,z]-b[i2,0]) c_e[i2,z],   Q <= A1 + sum_i B1_i n_i, C_{i2} = number of e2 in E2 with |e2∩e0|=i2.
For j = 4 there is one free vertex; use kind 1 with density 1 (or kind 0).
Densities: ordered pair (y1,y2), j <= 3: density (1-t2)^(3-j) on t1 < t2 (the 3-j other free vertices come later).

Rational tangents. For any real L and 0 <= κ <= exp(-L), any λ_i >= -ln(1-p_i):   1-prod(1-p_i)^(n_i) <= A + sum_i B_i n_i  with A = 1-κ(1+L), B_i = κ λ_i,
because exp(-x) >= exp(-L)(1+L-x). If p_i = 1 use B_i = 1-A instead. We require A >= 0 and all B_i <= anything, B_i >= 0. (When B_i > 1-A one may replace B_i by 1-A only if A + (1-A) n covers it: 1-prod <= 1 <= A + (1-A)*n_i as soon as n_i >= 1; so B_i := min(κλ_i, 1-A) is NOT allowed in general for sums; do not use it.)
In kind 2, b[i2,z] = κ2 λ(t2^(4-i2-z)) for 4-i2-z > 0 and b = 1-A2 when 4-i2-z = 0, then b[i2,z] := max(b[i2,z], b[i2,0]).
Discretisation: every bound increases with t1,t2 (for V: X with t, Y with 1-t), so inside cells use t1 = (a+1)/G, t2 = (b+1)/G, X at (a+1)/G, Y at 1-a/G; weights are the exact integrals of the density over
{t1 in cell a, t2 in cell b, t1 < t2}, b >= a.

Averages over P (k >= 1): P(i-subset ⊆ P and disjoint j-subset ∩ P = ∅) = C(5-i-j, k-i)/C(5,k) =: pr(i,j) (0 if impossible). With everything linear after expansion, sum over e0 (and average over P):
  F kind 0: sum_f 1 -> pairs (e0,f), |e0∩f|=j: weight pr(0,j), times the number (5-j)(4-j) of ordered pairs (y1,y2).
  n_i           -> triples (e0,f,e1), e1∩f = {y1}, y1 not in e0, |e1∩e0| = i, e1∩f∩e0 = ∅: pr(i,j); sum over y1 is the number of such triples; the sum over y2 gives a factor (4-j).
  C_{i2}        -> the same with y2.
  n_i C_{i2}, c_e -> quadruples (e0,f,e1,e2), e1∩f={y1}, e2∩f={y2}, y1 != y2, both outside e0: pr(|(e1∪e2)∩e0|, j), z = |(e1∩e2)\e0|, i=|e1∩e0|, i2=|e2∩e0|.
  V: constant K(v-5); n_i -> pairs (e0,e): (5-i) pr(i,0) with i=|e∩e0| ; n'_j -> (5-j) pr(0,j); n_i n'_j -> triples (e0,f,e), e∩f∩e0=∅, |(e∩f)\e0| pr(i,j), i=|e∩e0| <= 4, j=|f∩e0| <= 4.
Row (k>=1):  sum over e0 of [ sum_a (V_a or F_a) ]  -  K  >= 0.   For k = 0 drop e0: i=j=0, pr=1, V constant v, sum over x of degree = 5K, sum over x of degree^2 = sum over ordered pairs of |e∩e'|, and the row is  sum_a(...) - 1 >= 0.

## 5. Certificate (JSON, one file per v)
{"v","K","dmin","base":[[tag, y],...], "eq":[[[m_1..m_7 of the ordered 3-type σ], mu],...],
 "order":[{"k","G","y","useV":[0/1 per cell a],"LX":[..per a],"LY":[..per a],"L1":[[per a] for j=0..4],"L2":[[per b] for j=0..3],"kind":[["string over b=a..G-1" per a] for j=0..3]},...]}
y >= 0, mu any sign; numbers are strings "p/q" or decimals, read exactly. For k = 0 only j = 0 is present. L1, L2 = tangent points L (A1 from L1[j][a], A2 from L2[j][b]); κ is any rational lower bound of exp(-L)
chosen by the checker with >= 30 correct digits, λ any rational upper bound with >= 30 digits.
Accept iff, with c = sum y*row + sum mu*EQ (EQ = sum over extensions - K T[σ,σ3]),   c[ONE]*K + sum over the other orbits of max(c,0)*K^d < 0,
where c[orbit] = sum of the coefficients over the ordered types of the orbit. (0 <= c.T would then be < 0.)
