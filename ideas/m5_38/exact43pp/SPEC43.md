# m(5) >= 44: mathematical specification of the certificates (K = 43)

Status: a statement of what has to be checked, not a claim that it was. The certificates are in certs/, the checker is check43.py; README.md says which of them were accepted.
The text is that of SPEC41.md (the proof for forty-one edges) with 43 in place of the edge number there, and three additions: conditions (iii) and (iv) in 3.6, and the case split of 1.5 with its rows 3.8 and 3.9, and the square blocks 4.7. Sections 8 and 9 of SPEC41.md (history of the 41-edge duals) are left out.

Conventions. K = 43. (u)_n = u(u-1)...(u-n+1), (u)_0 = 1. C(n,k) = 0 unless 0 <= k <= n. 0^0 = 1. ceil, floor on rationals.
Indices of vertices, regions, positions, edges start at 0. "Mono" = contained in one colour class.

---------------------------------------------------------------------------------------------------------------------
## 1. Statement and reduction

**Claim(K).** Every 5-uniform hypergraph with exactly K distinct edges is 2-colourable: some S ⊆ V has no edge inside S and none inside V\S.

**1.1 Claim(43) implies m(5) >= 44.** A non-2-colourable H with fewer than 43 edges stays non-2-colourable when 5-sets are added (new vertices
if needed), until it has exactly 43.

**1.2 Covering.** Suppose Claim(43) fails. Take a counterexample H (43 distinct edges) with the fewest vertices v, vertices of degree 0 being counted.
- v >= 9: on at most 8 vertices a partition into two classes of size <= 4 is proper.
- Every pair {x,y} lies in an edge. If not, identify x and y. No edge contains both, so edges stay 5-sets; a proper colouring of the quotient lifts to H, so the
  quotient is not 2-colourable. Edges that became equal are kept once and replaced by new 5-sets on the same v-1 vertices, which is possible because v-1 >= 8 and
  C(8,5) = 56 >= 43. This is a counterexample on v-1 vertices, contradiction.
- Hence deg(x) >= dmin := ceil((v-1)/4) for every x (an edge at x covers 4 other vertices), and v*dmin <= sum of degrees = 215.
  v = 29: 29*7 = 203. v >= 30: dmin >= 8 and v*dmin >= 240. So **v <= 29**.

**1.3 v <= 16: padding (not merging).** Add 17-v isolated vertices to H: still 43 distinct edges, still not 2-colourable, but the pairs at a new vertex are NOT covered and
its degree is 0. So the certificate for v = 17 must not use covering. A certificate carries the flag `covering`; with `covering: false` the checker refuses every family marked
[COV] below (C, D, cov, loc with mode 1). A certificate with `covering: false` for v vertices excludes counterexamples on every number of vertices <= v.
(Merging goes the other way, from v to v-1; it is what gives 1.2.)

**1.4 What must be certified.** v = 17 with `covering: false`; v = 18, 19, ..., 29 with `covering: true` or `false`. These 13 certificates together prove Claim(43).

**1.5 Case split on one integer.** For a hypergraph H let c(i) = i(i-1)/2 and
     L(H) = sum over the ordered pairs (e,e') of edges, e = e' allowed, of c(|e∩e'|)   ( = sum over the pairs of vertices of codeg^2 ).
L(H) is an integer and 0 <= L(H) <= 10 K^2 = 18490, because 0 <= c(i) <= c(5) = 10. A certificate may carry the field "branch": [a,b], integers 0 <= a <= b; it then only excludes the counterexamples (on v vertices, with
the flag `covering` as before) that have a <= L(H) <= b. Only such a certificate may use the rows of 3.8. A certificate without the field excludes all of them, like "branch": [0,18490].
*Second integer.* N_4(H) = number of ordered pairs of edges (e,e') with |e∩e'| = 4, an integer with 0 <= N_4(H) <= K^2 = 1849. A certificate with "branch": [a,b] may also carry "branch4": [c,d], integers 0 <= c <= d; it then only excludes
the counterexamples with a <= L(H) <= b AND c <= N_4(H) <= d. Only such a certificate may use the rows of 3.9. Without the field: like "branch4": [0,1849]. So every certificate excludes a rectangle of pairs (L, N_4), and an order v is
excluded when the rectangles of its accepted certificates contain every pair of integers of [0,18490] x [0,1849].
In 1.4 a value of v may be served by several certificates, if every pair of integers of [0,18490] x [0,1849] lies in the rectangle of one accepted certificate for this v.
(Why it helps: the unknowns T of section 2 satisfy linear and semidefinite conditions, so an average of the T of several hypergraphs satisfies them too; for one hypergraph L is one number, and 3.8 says so.)

---------------------------------------------------------------------------------------------------------------------
## 2. Unknowns, linear forms, equalities

**2.1 Types.** Let H be as above on exactly v vertices. The type of an ordered r-tuple of edges (e_0,...,e_{r-1}), 0 <= r <= 4, repetitions allowed, is the tuple m = (m_0,...,m_{2^r-1}),
m_u = number of vertices x with {i : x in e_i} = {bits of u} (bit i of u = edge e_i). So sum m_u = v and for each i the sum of m_u over u containing i is 5. All such nonnegative integer
tuples are the ordered r-types; generate them by adding edges one at a time: from an r-type m choose h_u, 0 <= h_u <= m_u, sum h_u = 5, and put m'_u = m_u - h_u, m'_{u+2^r} = h_u.

**2.2 T.** T_r[m] = number of ordered r-tuples of edges of type m (T_0 = 1). For r = 4 it does not change under the 24 permutations of the edges, so there is one unknown T[o] per orbit o of
ordered 4-types: T[o] = T_4[m] for EACH m in o (not the sum over o). lift(m), for 1 <= r <= 3, is the 4-type of (e_0,..,e_{r-1},e_{r-1},..,e_{r-1}): m_u goes to the index u if bit r-1 of u is 0,
and to u + 2^r + ... + 2^3 if it is 1. Then T_r[m] = T[orbit(lift m)]. ONE = orbit of e_0=e_1=e_2=e_3; T[ONE] = K.

**2.3 Forms.** A *form* is a constant phi_0 and rational coefficients phi_r(m), r = 1..4, on ordered r-types; its value is
phi_0 + sum_{r=1..4} sum_m phi_r(m) T_r[m]. **Folding**: coefficient vector c on orbits, starting at 0:
c[ONE] += phi_0/K;  c[orbit(lift m)] += phi_r(m) for every r and every ordered r-type m (for r = 4 every one of the ordered types of the orbit contributes).
The value is then sum_o c[o] T[o]. Coefficients not mentioned are 0.

**2.4 Equalities (generated by the checker, multipliers in the certificate).** For an ordered 3-type sigma,
EQ[sigma] = sum of T_4[m] over the ordered 4-types m that extend sigma (sum of the two halves m_u + m_{u+8} = sigma_u) - K T_3[sigma] = 0:
e_3 runs over all K edges. As a form: phi_4(m) = 1 for these m, phi_3(sigma) = -K. (With sigma of the form (e_0,e_1,e_1) or (e_0,e_0,e_0) these also contain the relations between T_3, T_2, T_1.)

**2.5 Upper bound.** d(o) = number of distinct edges among e_0..e_3 in a type of o: e_i = e_j iff m_u = 0 for all u in which bits i and j differ. The pattern of equal edges is determined by the type,
so 0 <= T[o] <= Tmax[o] := (K)_{d(o)}. Tmax[ONE] = K and there T = K.

**2.6 Counts for a self-test.** Number of ordered r-types, r=1,2,3,4, and of orbits:

| v | 1 | 2 | 3 | 4 | orbits |
|---|---|---|---|---|---|
| 17 | 1 | 6 | 150 | 15759 | 1056 |
| 18 | 1 | 6 | 150 | 15784 | 1060 |
| 19 | 1 | 6 | 150 | 15790 | 1061 |
| 20..29 | 1 | 6 | 150 | 15791 | 1062 |

**2.7 Principle.** Each row below is a form with value >= 0 on every H allowed; each block is a matrix X of forms with X(H) positive semidefinite. Hypotheses used, everywhere: 43 distinct edges of size 5 on v
vertices, not 2-colourable. [COV] = also uses 1.2 (all pairs covered; deg >= dmin). f(S) denotes the number of edges inside S or inside V\S; f(S) is an integer >= 1 for every S ⊆ V.

---------------------------------------------------------------------------------------------------------------------
## 3. Linear rows

In 3.1-3.3, a = (a_0..a_7) is an ordered 3-type, and for a 4-type m that extends a put h_q = m_{q+8} (h_q vertices of e_3 in region q). phi_4(m) = 0 if m does not extend a.

**3.1 P (a, c)**, 0 <= c_q <= a_q. Value: sum over ordered triples of type a of the average of f(S)-1 over the sets S with exactly c_q points in region q. >= 0 since f(S) >= 1.
  phi_4(m) = prod_q C(a_q-h_q, c_q-h_q)/C(a_q,c_q) + prod_q C(a_q-h_q, c_q)/C(a_q,c_q)   (e_3 inside S; e_3 disjoint from S),   phi_3(a) = -1.
  JSON {"f":"P","a":[8 ints],"c":[8 ints],"y":num}

**3.2 D (a, r) [COV]**, a_r >= 1. Sum over triples of type a of the average over x in region r of deg(x)-dmin.   phi_4(m) = h_r/a_r,  phi_3(a) = -dmin.
  JSON {"f":"D","a":[8],"r":[r],"y":num}

**3.3 C (a, r, t) [COV]**, a_r(a_t-[r=t]) > 0. The same with an ordered pair x in region r, y in region t, x != y, and codeg(x,y)-1 >= 0.
  phi_4(m) = h_r(h_t-[r=t]) / (a_r(a_t-[r=t])),  phi_3(a) = -1.   JSON {"f":"C","a":[8],"r":[r,t],"y":num}

**3.4 dist (m)**, m an ordered 4-type, sigma = (m_q+m_{q+8})_q the type of its first three edges. For fixed (e_0,e_1,e_2) of type sigma the edges e_3 with h_q points in region q are distinct 5-sets, and there are
only W = prod_q C(sigma_q, m_{q+8}) such sets. So W*T_3[sigma] - T_4[m] >= 0.   phi_3(sigma) = W, phi_4(m) = -1 (this one ordered type).   JSON {"f":"dist","m":[16],"y":num}

**3.5 path (i, b, w)**, 0 <= i <= 5, v-10+i >= 0. Cells of an ordered pair (E,F) with |E∩F| = i: 0 neither, 1 E only, 2 F only, 3 both; sizes D = (v-10+i, 5-i, 5-i, i). Inside each cell the vertices get the
positions 0,1,.. in uniformly random order. b = (b_0..b_3), b_q >= 0; w = (w_1..w_n) a word in {0,1,2,3}; z_q = b_q + (number of letters q) <= D_q. Positions < b_q are red for ever; then the letters are read, letter q
giving the next free vertex, namely the next position of cell q; positions >= z_q are blue for ever.

*Lemma (chain).* V is split into red R, blue B and an ordered list x_1..x_n of free vertices. If H is not 2-colourable,
  #{G ⊆ R} + #{G ⊆ B} + #{(A,G): A∩G = {x_j} for some j, A-x_j ⊆ R ∪ {x_1..x_{j-1}}, G-x_j ⊆ B ∪ {x_{j+1}..x_n}} >= 1.
*Proof.* Suppose no edge lies in R and none in B. Colour R red, B blue, then x_n, x_{n-1}, .., x_1 in this order: x_j gets blue, unless some edge G containing x_j has G-x_j already entirely blue; then x_j gets red.
No edge becomes entirely blue: it would contain a free vertex, and the one with the smallest index is coloured last, when the rest is blue, so it is red. The colouring is not proper, so some edge A is entirely red; it is not
inside R; let x_j be its free vertex of largest index: A-x_j ⊆ R ∪ {x_1..x_{j-1}}. x_j is red because of some G with G-x_j ⊆ B ∪ {x_{j+1},..} all blue. A is red and G-x_j blue, so A∩G = {x_j}. QED

Row = sum over ordered pairs (E,F) with |E∩F| = i of (average of the left side - 1) >= 0. Bits: e_0 = E, e_1 = F.
  phi_2(m) = -1 if m_3 = i.
  phi_3(m), m_3+m_7 = i, g_q = m_{4+q}:  prod_q (b_q)_{g_q}/(D_q)_{g_q} + prod_q (D_q-z_q)_{g_q}/(D_q)_{g_q}.
  phi_4(m) (e_2 = A, e_3 = G), m_3+m_7+m_11+m_15 = i and m_12+m_13+m_14+m_15 = 1, c = the cell with m_{12+c} = 1, A_q = m_{4+q}, G_q = m_{8+q}: sum over the letters w_j equal to c, with y_q = b_q + #{letters q before w_j},
     D'_q = D_q - [q=c], of   (1/D_c) prod_q (y_q)_{A_q} (D'_q-y_q)_{G_q} / (D'_q)_{A_q+G_q}.
  (x sits at position y_c of cell c; A-x on smaller positions, G-x on larger ones; D'_q - y_q = number of positions of cell q still available to G.) If all available numbers are nonnegative integers the falling factorials vanish exactly when the event is impossible.
  JSON {"f":"path","i":i,"b":[4],"w":[letters],"y":num}

**3.6 cov (h, s, p) [COV]**, h in {1,2,3}, s >= 1, b = v-h-s >= 1. An ordered h-tuple of distinct free vertices x_0..x_{h-1} uniformly random, s of the other vertices red (uniform), the b others blue. An edge is *relevant* if its part outside the
free set (nonempty, since h < 5) is mono. Its class is U (a subset of {0..h-1} written as a bitmask: which free vertices it contains) if that part is red, and 2^h + U if it is blue. X_c = number of edges of class c, c = 0..2^{h+1}-1.
  (i) X *covers*: for every A ⊆ {0..h-1} there is U ⊆ A with X_U >= 1 or U with U∩A = ∅ and X_{2^h+U} >= 1. (Colour x_t red iff t in A; some edge is mono.)
  (ii) sum_c X_c <= N := K - ceil(s b/6). (Each of the s b red-blue pairs lies in an edge; such an edge is not relevant; an edge has i red and j blue vertices with i+j <= 5, hence contains ij <= 6 of these pairs; so at least ceil(sb/6) edges are not relevant.)
  (iii) *Pair counting.* For every partial colouring of the free vertices, that is for all disjoint A, B ⊆ {0..h-1} (x_t red for t in A, blue for t in B, uncoloured otherwise),
     sum over U of (6 - (5-|U|+|U∩A|)|U∩B|) X_U  +  sum over U of (6 - |U∩A|(5-|U|+|U∩B|)) X_{2^h+U}  <=  6K - (s+|A|)(b+|B|).
     Proof. Let R' = the red vertices and the x_t with t in A, B' = the blue ones and the x_t with t in B: |R'| = s+|A|, |B'| = b+|B|, disjoint. Every pair of R' x B' lies in an edge [COV], so sum over all K edges of |e∩R'||e∩B'| >= |R'||B'|.
     Each term is <= 6, because |e∩R'|+|e∩B'| <= 5; so the sum over ANY set of edges, here the relevant ones, of 6 - |e∩R'||e∩B'| is <= 6K - |R'||B'|. A relevant edge of class U has 5-|U| red vertices outside the free set and no blue one there, so
     |e∩R'| = 5-|U|+|U∩A| and |e∩B'| = |U∩B|; for the class 2^h+U exchange the roles. (A = B = ∅ gives 6 sum X_c <= 6K - sb, which is (ii).) The set of these 3^h inequalities is mapped to itself by the group G below.
  (iv) *Weighted pair counting* (optional field "w" of the row). A weight vector w is a list of L = 3h + 1 + h(h-1)/2 + 4 integers >= 0. For an edge e let U = its set of free vertices, i = |e ∩ red|, j = |e ∩ blue|, [t] = 1 if t in U else 0, and let
     q(e) = ( ij;  then for t = 0..h-1 the three numbers [t]i, [t]j, [t];  then [t][u] for {t,u} = {0,1},{0,2},{1,2} (those with t,u < h);  then C(i,2), C(j,2), i, j ),
     need = ( sb;  for t = 0..h-1: s, b, dmin;  1 for each {t,u};  C(s,2), C(b,2), dmin s, dmin b ).
     Let M(w) = max of w.q over ALL profiles (U,i,j) with i,j >= 0, i+j = 5-|U|. Then with q_c = the value of q on an edge of class c (U: i = 5-|U|, j = 0; 2^h+U: i = 0, j = 5-|U|)
        sum_c (M(w) - w.q_c) X_c  <=  K M(w) - w.need.
     Proof. sum over all K edges of q(e) >= need, coordinate by coordinate: the coordinates count, for a class of pairs of vertices, the pairs of that class contained in e, and every pair of vertices lies in an edge [COV]; or they count the incidences of e with a free vertex, with the
     red vertices, with the blue vertices, and every degree is >= dmin [COV]. As w >= 0, sum_e w.q(e) >= w.need, i.e. sum_e (M(w) - w.q(e)) <= K M(w) - w.need. All terms on the left are >= 0, so the sum over the relevant edges alone satisfies the same bound. QED
     (iv) is required for the vectors w of the field "w" AND for all their images under G; the images are made by the checker: a permutation of the free vertices permutes the coordinates that carry t, {t,u}; the exchange of colours (only if s = b) exchanges the coordinates
     [t]i and [t]j, C(i,2) and C(j,2), i and j. So the set of conditions is again G-invariant. Without the field "w" there is no condition (iv).
  Let G be the group of permutations of the 2^{h+1} classes induced by the h! permutations of the free vertices and, only if s = b, also by the exchange c <-> c + 2^h. For a class monomial k = (c_1,..,c_r), 0 <= r <= 4, let
  X^k = X_{c_1}...X_{c_r}. The certificate gives p as a list of pairs (k, coefficient p_k) and means
     **p(X) = sum_k p_k * (1/|G|) sum_{g in G} X^{g k}.**
  *Obligation of the checker*: p(X) >= 0 for ALL integer vectors X >= 0 that satisfy (i), (ii), (iii) and (iv), in exact arithmetic (section 6). Then E p(X) >= 0, and as the law of X is invariant under G,
     E p(X) = sum_k p_k E[X^k],  E[X^k] = sum over ordered r-types m of phi_r(m) T_r[m]:
  phi_r(m) for k = (c_1..c_r): (edge e_{i-1} has class c_i.) For t = 0..h-1 let u_t = {i-1 : free vertex t belongs to class c_i}; weight w = product over t of the current m_{u_t}, m_{u_t} decreased by 1 after each factor (0 if it is 0).
  Let m' be what remains, "blue" = set of edges with c_i >= 2^h. If some m'_u > 0 with u containing both a blue and a not blue edge: 0. red = sum of m'_u over u nonempty without blue edge. Then
     phi_r(m) = w * C(m'_0, s-red) / ( (v)_h * C(v-h, s) ),  for r = 0: phi_0 = p_().
  JSON {"f":"cov","h":h,"s":s,"p":[[[c_1..c_r],num],...],"w":[[L integers],...],"y":num}   (N is recomputed, never read; "w" may be absent; the checker refuses more than 1000 vectors and entries above 10^6.)
  Families called cov and cov3 in the float runs are h <= 2 and h = 3 of this one.

**3.7 ord (k, G, L1, L2, kind)**, k in {1,2,3,4}. The only family with transcendental numbers; allowed by the format; README.md says whether a certificate uses it.
*Order lemma.* Give the vertices any order; go through it, a vertex becoming red if it is the last vertex of an edge whose four other vertices are blue, blue otherwise. No edge is all blue. So some edge f is all red, and each y in f is
the last vertex of an edge e_y with e_y - y blue, so e_y∩f = {y}.
*Random order.* Fix an edge e0; P = random k-subset of e0, placed before everything; e0-P after everything; the other v-5 vertices ("free") get independent uniform times in [0,1]. Vertices of P have at most 3 predecessors: they are blue, f∩P = ∅, f != e0.
j = |f∩e0| <= 4. Let y1 (and y2, if j <= 3) be the first (two) vertices of f; they are free, and all vertices of e_{y1}-y1, e_{y2}-y2 come earlier, so e_{y1}∩e0 ⊆ P, e_{y2}∩e0 ⊆ P ("y1, y2 forced"). Hence for each e0
   1 <= sum_f sum_{(y1,y2)} P(f∩P = ∅, y1, y2 are the first two of f, both forced).
Given P and times t1 < t2 of y1,y2, the 3-j other free vertices of f are later with probability (1-t2)^{3-j}, independently of the rest. E1 = {e : e∩f = {y1}, e∩e0 ⊆ P}, n_i = #{e in E1 : |e∩e0| = i}, E2, C_{i2} the same for y2. P(all of e-y1 earlier than t1) = t1^{4-i}.
Upper bound of P(both forced), three kinds:
  kind 0: 1.
  kind 1: 1 - prod_i (1-t1^{4-i})^{n_i}   (Harris: the events "e not realised" are increasing in the times).
  kind 2: order E1, I = first realised e. P(I=e) <= q_i := t1^{4-i}, sum_e P(I=e) <= bound of kind 1. Given I = e, E2 contains a realised edge with probability at most g_e = 1 - prod_{e2 in E2} (1-t2^{4-i2-z}), z = |(e∩e2)-e0|:
     the common vertices are before t1 < t2; "the earlier edges of E1 are not realised" is increasing in the times, "some e2 is realised" decreasing, so Harris removes the conditioning.
*Tangents.* For L >= 0, 0 < kappa <= exp(-L), lambda_e >= -ln(1-t^e) (0 < t^e < 1): for all integers n_e >= 0
   1 - prod_e (1-t^e)^{n_e} <= A + sum_e B_e n_e,  A = 1-kappa(1+L), B_e = kappa lambda_e, and B_e = 1-A if t^e = 1  (in particular B_0 = 1-A);
   because exp(-x) >= kappa(1+L-x) for all x >= 0, and if some n_e with t^e = 1 is positive the right side is >= 1. kappa and lambda are any rational bounds computed by the checker (>= 30 correct digits, right direction).
*Cells.* All bounds increase with t1, t2. Cells [a/G,(a+1)/G]; use t1 = (a+1)/G, t2 = (b+1)/G. For j <= 3 and 0 <= a <= b < G the exact weight of {t1 in cell a, t2 in cell b, t1 < t2} is, with e = 4-j, S = 1-b/G, R = 1-(b+1)/G:
   W = (S^e-R^e)/(e G) if a < b;    W = S(S^e-R^e)/e - (S^{e+1}-R^{e+1})/(e+1) if a = b.
Data: L1[j][a] (j=0..4), L2[j][b] (j=0..3), kind[j][a] = string over '0','1','2' of length G-a, character b-a for the cell b (j=0..3). Let (A1,B1_e) be the tangent at (L1[j][a], t1), (A2,B2_e) at (L2[j][b], t2),
   b1[i] = B1_{4-i},  b2[i2,z] = max(B2_{4-i2-z}, B2_{4-i2}) for z <= 4-i2 (so b2[i2,z] >= b2[i2,0]),  q_i = t1^{4-i}. Sum over the cells:
   kind 0: c0[j] += W.    kind 1: c0[j] += W A1;  c1[j][i] += W b1[i].
   kind 2: c0[j] += W A1 A2;  c1[j][i] += W (b1[i] A2 + A1 b2[i,0]);  c2[j][i,i2,z] += W ( b1[i] b2[i2,0] + q_i (b2[i2,z]-b2[i2,0]) ),   i, i2 = 0..4, z = 0..4-i2.
   j = 4 (one free vertex y1, density 1, kind 1): c0[4] = sum_a A1/G, c1[4][i] = sum_a b1[i]/G.
  (kind 2: (A1 + sum b1 n)(A2 + sum b2[.,0] C) + sum_{e in E1} q_i sum_{i2,z} (b2[i2,z]-b2[i2,0]) #{e2 : i2, z}.)
*Average over P*: pr(u,j) = C(5-u-j, k-u)/C(5,k) if u <= k and u+j <= 5, else 0 = probability that a given u-subset of e0 lies in P and a given disjoint j-subset avoids P.
Row = sum over e0 of (upper bound - 1) >= 0. Bits e_0 = e0, e_1 = f, e_2 = e1 (resp. e at y1 or y2), e_3 = e2; j = |e_0∩e_1| <= 4:
  phi_1 = -1.
  phi_2 = pr(0,j) * ((5-j)(4-j) if j <= 3, 1 if j = 4) * c0[j].
  phi_3, if m_6 = 1 and m_7 = 0, i = m_5:  pr(i,j) * (4-j if j <= 3, 1 if j = 4) * c1[j][i].
  phi_4, if j <= 3, m_6 = m_10 = 1, m_7 = m_11 = m_14 = m_15 = 0: i = m_5+m_13, i2 = m_9+m_13, z = m_12, u = m_5+m_9+m_13:  pr(u,j) * c2[j][i,i2,z].
  All c0, c1, c2 may be rounded up (T >= 0). JSON {"f":"ord","k":k,"G":G,"L1":[5 lists of G num],"L2":[4 lists],"kind":[4 lists of G strings],"y":num}

**3.8 br (t, j)**, only in a certificate with "branch": [a,b] (1.5). t in {0,1,2}, j in {-1,0,1,2,3,4,5}, j = -1 if t = 0. With L = L(H) and N_j = number of ordered pairs of edges with |e∩e'| = j (N_{-1} := 1), the values are
     t = 0: (L-a)(b-L);     t = 1: (L-a) N_j;     t = 2: (b-L) N_j.      All are >= 0 because a <= L <= b and N_j >= 0.
  With i = |e_0∩e_1| (= m_3 for a 2-type, m_3+m_7+m_11+m_15 for a 4-type), k = |e_2∩e_3| (= m_12+m_13+m_14+m_15), c(i) = i(i-1)/2, and since L N_j and L^2 are sums over (e_0,e_1,e_2,e_3), all ordered quadruples, repetitions allowed:
     t = 0:            phi_4(m) = -c(i)c(k),       phi_2(m) = (a+b)c(i),      phi_0 = -ab.
     t = 1, j = -1:    phi_2(m) = c(i),            phi_0 = -a.                t = 2, j = -1:   phi_2(m) = -c(i),            phi_0 = b.
     t = 1, j >= 0:    phi_4(m) = c(i)[k=j],       phi_2(m) = -a[i=j].        t = 2, j >= 0:   phi_4(m) = -c(i)[k=j],       phi_2(m) = b[i=j].
  JSON {"f":"br","t":t,"j":j,"y":num}

**3.9 sp (p, q)**, only in a certificate with "branch": [a,b] and "branch4": [c,d] (1.5). 0 <= p <= 3, p < q <= 9. With the ten numbers
     g_0 = L-a,   g_1 = b-L,   g_2 = N_4-c,   g_3 = d-N_4,   g_{4+j} = N_j  (j = 0..5),      all >= 0 for the hypergraphs of the case,
  the value is g_p g_q >= 0. Each g is an affine form g = alpha + sum_{i=0..5} alpha_i N_i with L = sum_i c(i) N_i, c(i) = i(i-1)/2. If g_q = beta + sum beta_i N_i, then with i = |e_0∩e_1|, k = |e_2∩e_3| as in 3.8 (all ordered quadruples, repetitions allowed):
     phi_4(m) = alpha_i beta_k,      phi_2(m) = alpha beta_i + beta alpha_i,      phi_0 = alpha beta.
  JSON {"f":"sp","p":p,"q":q,"y":num}

---------------------------------------------------------------------------------------------------------------------
## 4. Square blocks

A block is a family of forms X[p,q] indexed by keys; X(H) is symmetric positive semidefinite for every admissible H. Its multiplier is a list of (weight, vector): weight omega_l >= 0 (positive integer preferred, "p/q" allowed), z_l a sparse integer vector on keys.
Contribution to the certificate: sum_l omega_l z_l^T X z_l >= 0; no positivity test is needed. As a form: phi_r(m) = sum_{p,q} Z[p,q] phi_r(m;p,q), Z = sum_l omega_l z_l z_l^T, phi_r(m;p,q) given below. Any key may be named; keys not reached have zero rows.
All are averages of c * (Gram matrix) with c >= 0: for vectors u_p = sum over the edges J of key p of u(J), [<u_p,u_q>] is PSD.
*Centred indicator* of J in a cell R of size d > 0: 1_{J∩R} - |J∩R|/d on R; the inner product of those of J, L is |J∩L∩R| - |J∩R||L∩R|/d. For several cells take tensor products: inner products multiply.
For 4-types in A and G1: e_0,e_1 fixed pair, J = e_2, L = e_3; for a region q = 0..3 of (e_0,e_1) (0 neither, 1 e_0 only, 2 e_1 only, 3 both) x_q = m_{4+q}+m_{12+q}, y_q = m_{8+q}+m_{12+q}, t_q = m_{12+q}, d_q = m_q+m_{4+q}+m_{8+q}+m_{12+q}.

**4.1 A (d, R)**: d = (d_0..d_3) an ordered 2-type, R ⊆ {0,1,2,3} with d_q >= 1 on R. Key: occupancy [x_0,x_1,x_2,x_3] of an edge in the four regions. X = sum over ordered pairs (e_0,e_1) of type d of the Gram matrix of the tensor products of centred indicators over R.
  phi_4(m; x, y) = prod_{q in R} (t_q - x_q y_q/d_q) if the type of (e_0,e_1) is d (one entry (x,y) per ordered type).      JSON {"f":"A","d":[4],"R":[..],"Y":...}

**4.2 B0**: key i = |e∩e'| of an ordered pair. X[i,j] = N_i N_j, N_i = number of ordered pairs with |e∩e'| = i.   phi_4(m; |e_0∩e_1|, |e_2∩e_3|) = 1.      JSON {"f":"B0","Y":...}

**4.3 B1**: key [i, part], for an ordered pair (e,e') with |e∩e'| = i: part 0 = the set e∩e', part 1 = e-e'. u = sum over the pairs of the centred indicator of the part in V.
  phi_4(m; [i,p],[j,q]) = |I_p ∩ J_q| - |I_p||J_q|/v,  i = |e_0∩e_1|, j = |e_2∩e_3|, I_0 = e_0∩e_1, I_1 = e_0-e_1, J_0 = e_2∩e_3, J_1 = e_2-e_3 (four entries per ordered type).      JSON {"f":"B1","Y":...}

**4.4 loc (s, e, R, mode)**. For each edge E = e_0 a uniformly random s-set S with |S∩E| = e; cells 0: outside E and S, 1: E-S, 2: S-E, 3: E∩S, of sizes (v-5-s+e, 5-e, s-e, e), all >= 0, >= 1 for the cells in R. Key: occupancy [x_0..x_3] of an edge in the cells.
  X = sum over E of the average over S of ( w(S) * Gram matrix of the tensor products of centred indicators over R ),
  mode 0: w = f(S)-1 >= 0.   mode 1 [COV]: s = 1, S = {x}: w = deg(x)-dmin >= 0; s = 2, S = {x,y}: w = codeg(x,y)-1 >= 0.   In general w = #{edges G : condition} - kappa; mode 0: G ⊆ S or G∩S = ∅, kappa = 1; mode 1: S ⊆ G, kappa = dmin (s=1) or 1 (s=2).
  Bits e_0 = E, e_1 = J, e_2 = L, e_3 = G. For an r-type m, r = 3 or 4, sum over all (k_u), 0 <= k_u <= m_u, sum k_u = s, sum over u with bit 0 of k_u = e (k_u = number of vertices of region u in S), with weight prod_u C(m_u,k_u) / (C(5,e) C(v-5,s-e)):
     the entry (x,y), x_q = sum over cell q and bit 1 set, y_q = same with bit 2, t_q = both bits, where region u contributes k_u to the cell (bit 0 of u) + 2 and m_u-k_u to the cell (bit 0 of u);
     receives weight * prod_{q in R} (t_q - x_q y_q/size_q) * (1 for r = 4, -kappa for r = 3).
     r = 4, mode 0: two sums, one over the k with k_u = m_u for all u containing bit 3, one over the k with k_u = 0 for them. r = 4, mode 1: k_u = 0 for all u without bit 3. r = 3: no further condition.
  JSON {"f":"loc","s":s,"e":e,"R":[..],"mode":0|1,"Y":...}

**4.5 G1 (d, n)**: d as in 4.1, n = (n_0..n_3), 2 n_q <= d_q. Key: occupancy as in 4.1. For a region of size d and edges J, L with x, y, t points there (t common) let
     K_n(d;x,y,t) = (1/(d)_{2n}) sum_{a=0..n} (-1)^{n-a} C(n,a) (t)_a (d-x-y+t)_a (x-t)_{n-a} (y-t)_{n-a}.
  phi_4(m; x, y) = prod_q K_{n_q}(d_q;x_q,y_q,t_q) if the type of (e_0,e_1) is d.
  *PSD.* Choose u_1,w_1,..,u_n,w_n distinct, uniformly, in the region; g_J = prod_i (1_J(u_i)-1_J(w_i)). E[g_J g_L] = 2^n K_n: a factor of the product g_J g_L is nonzero only if J and L both separate u_i, w_i; then {u_i,w_i} is {common, exterior} (factor +1) or
  {J only, L only} (factor -1), each in 2 orders; choose which a of the n pairs are of the first sort. So prod_q K_{n_q} is an average of products g_J g_L, up to the positive constant 2^{sum n}.      JSON {"f":"G1","d":[4],"n":[4],"Y":...}

**4.6 panel (h, s)**, h >= 1, t = v-h-s >= 0. pi: h distinct free vertices x_0..x_{h-1} (ordered, uniform), then s of the others red (uniform), the rest blue. B(pi) = #{G red} + #{G blue} + #{(G,H) : G∩H = {x_j} for some j, G-x_j in red ∪ {x_0..x_{j-1}}, H-x_j in blue ∪ {x_{j+1}..}} - 1 >= 0
  by the chain lemma 3.5. Key [a, mask] of an edge: a = number of its red vertices, bit j of mask = x_j belongs to it. N_p(pi) = number of edges of key p. X[p,q] = E[ B(pi) N_p N_q ].
  Bits e_0 = J (key p), e_1 = L (key q), e_2 = G, e_3 = H. An *event* is (R-type r, a set forb_k of edges for each free position k, possibly a pivot position j, a set Red, a set Blue, a sign):
     r = 4, only if |e_2∩e_3| = 1, for each j = 0..h-1: pivot j; forb_k = {3} for k < j, {2} for k > j; Red = {2}, Blue = {3}; sign +1.
     r = 3: forb_k = {2} for all k; Red = {2}, Blue = ∅; sign +1.    r = 3: the same with Red = ∅, Blue = {2}.    r = 2: no condition; sign -1.
  For an event and an r-type m: sum over the words (u_0..u_{h-1}) of regions such that u_k contains no edge of forb_k (k != j) and u_j contains 2 and 3, with weight prod_k (current m_{u_k})/(v-k), m_{u_k} decreased by 1 after each factor; m' = what remains;
  then sum over (a_u), 0 <= a_u <= m'_u, sum a_u = s, a_u = m'_u if u meets Red, a_u = 0 if u meets Blue, with weight prod_u C(m'_u,a_u)/C(v-h,s): the entry ([a_J, mask_J],[a_L, mask_L]) receives sign*weights, where
  a_J = sum of a_u over u containing 0, mask_J = {k : u_k contains 0}, a_L, mask_L the same with edge 1.      JSON {"f":"panel","h":h,"s":s,"Y":...}

**4.7 pp (k)**, k in {1,2,3,4}. For an ordered pair (e,e') of edges of H (e = e' allowed) and an ordered k-tuple x = (x_1..x_k) of distinct vertices let the pattern be p = [i, [d_1..d_k]], i = |e∩e'|, d_t = [x_t in e] + 2 [x_t in e'].
  N_p(x) = number of ordered pairs (e,e') with pattern p at x.   Key: p.   X[p,q] = sum over all x of N_p(x) N_q(x).   This is a Gram matrix, so z^T X z = sum over x of (sum_p z_p N_p(x))^2 >= 0. No property of H is used.
  N_p(x) N_q(x) counts the ordered quadruples (e_0,e_1,e_2,e_3), repetitions allowed, with pattern p for (e_0,e_1) and q for (e_2,e_3); summing over x for a quadruple of type m chooses for each t a vertex of the region u_t = d_t + 4 d'_t, all distinct:
  phi_4(m; [i,d],[j,d']) = [i = m_3+m_7+m_11+m_15] [j = m_12+m_13+m_14+m_15] * prod_{t=1..k} (current m_{u_t}),  u_t = d_t + 4 d'_t, m_{u_t} decreased by 1 after each factor.   (No division; integers.)
  *Reduction the checker may use.* Exchanging e and e' shows N_[i,d] = N_[i,d*], d* = d with 1 and 2 exchanged. So a coefficient z_[i,d*] may be added to z_[i,d] and only one key of each such pair be kept. A certificate names at most one key of each pair.
  JSON {"f":"pp","k":k,"Y":[[omega, [[[i,[d_1..d_k]],int],...]],...]}

---------------------------------------------------------------------------------------------------------------------
## 5. Certificate file and acceptance

One JSON file per v, or per case of 1.5. num = integer or string "p/q" (or decimal string), read exactly; JSON floats are refused.

    { "format":"m5-43/1", "v":int, "K":43, "covering":true|false,   (optional: "branch":[a,b], and with it "branch4":[c,d], see 1.5)
      "eq":     [ [[8 ints: ordered 3-type sigma], num mu], ... ],                        mu of any sign
      "rows":   [ row objects of section 3 ],                                             every y >= 0
      "blocks": [ {block fields of section 4, "Y":[ [num omega, [[key,int z],...]], ... ]} ] }      every omega >= 0
    key = [x0,x1,x2,x3] for A, loc, G1;  int for B0;  [i,part] for B1;  [a,mask] for panel;  [i,[d_1..d_k]] for pp.

**Acceptance.** Fold everything (2.3) into one vector c on the orbits:
   c = sum_rows y * row + sum_blocks sum_l omega_l z_l^T X z_l + sum_sigma mu_sigma EQ[sigma].
For a counterexample H (with the hypotheses allowed by the flag), sum_o c[o] T[o] >= 0. Accept iff, exactly,

   **VALUE := K*c[ONE] + sum over the orbits o != ONE of max(c[o],0) * (K)_{d(o)}  <  0.**

Since 0 <= T[o] <= (K)_{d(o)} (2.5) and T[ONE] = K, VALUE >= sum_o c[o]T[o] >= 0 for a counterexample: contradiction, so none exists. This is also how a tiny positive residual on a type is absorbed: it costs residual*(K)_{d(o)}, nothing has to be exactly 0.
The multipliers y, omega, z, mu are arbitrary rationals of the right sign, so rounding a float dual needs no repair except the size of VALUE; negative c[o] cost nothing, so no weight for "T >= 0" is stored.
A uniform residual is absorbed more cheaply by the equalities: they contain sum over all ordered 4-types of T_4 = K^4, so eps per ordered type costs eps*K^4 in total (the LP for mu finds this by itself).

*Arithmetic.* c[o] may be replaced by anything larger (T >= 0): fixed point with every coefficient rounded UP is sound; so is any rounding of y, omega, z, mu before use, as long as the same rounded number is used everywhere (all l and all entries of one block, all types).
Common denominators: P: prod C(a_q,c_q); loc: C(5,e)C(v-5,s-e) prod_{q in R} size_q; A: prod_{R} d_q; G1: prod (d_q)_{2n_q}; B1: v; panel: (v)_h C(v-h,s); cov: (v)_h C(v-h,s) times the denominators of p. Python integers/Fractions suffice for everything except the test of p for h = 3.

---------------------------------------------------------------------------------------------------------------------
## 6. The test p(X) >= 0 of a cover row

Multiply p by a positive integer so that all coefficients are integers (after expansion over G). Enumerate ALL X in Z_{>=0}^{2^{h+1}} with total <= N, and for those satisfying (i), (iii) and (iv) test p(X) >= 0 in exact integers. Number of X: C(N+2^{h+1}, 2^{h+1}): 18 156 204 for h=2, N=26; 6.3e10 for h = 3, N = 24.
Allowed reductions: p is G-invariant and so is the set of X satisfying (i), (ii), (iii), (iv). (a) h! permutations: it suffices to visit X with X_{1} >= X_{2} >= X_{4} (classes {0},{1},{2}, red). (b) if s = b also X_0 >= X_{2^h}; this is compatible with (a): exchange colours first, then permute; permutations fix the classes ∅.
Efficient order: nested loops, one variable per level; substitute the value into the polynomial, keeping all monomials of degree <= 4 in the remaining variables; at the last level p is a polynomial of degree <= 4 in one variable (Horner). Test covering with a table indexed by the support of X. Do the tests of (i), (iii) and (iv) only when p(X) < 0.
Overflow: with 64-bit integers check first that sum |coef| * N^deg < 2^62. That bounds the final values and also every partially substituted polynomial. The checker may instead prove p >= 0 on a set of X by an exact lower bound (branch and bound), if that is written down as part of the checker.
*Repair of a float p.* w(X) = (1+t^2/10)^2 = 1 + t^2/5 + t^4/100, t = sum_c X_c, is positive, G-invariant, of degree 4. If d >= max over the admissible X of -p/w, then p + d w >= 0. In class monomials t^r = sum over all ordered r-tuples of classes. Choose rational p first, then d from the exact enumeration, then store p + d w.

---------------------------------------------------------------------------------------------------------------------
## 7. Checklist for the checker (written from this file only)

1. v, K = 43, flag; dmin = ceil((v-1)/4), N, orbits, lift, d(o), all ordered types: recomputed. Check the counts of 2.6.
2. Refuse: floats, negative y or omega, malformed types (wrong sums, negative sizes), zero denominators (a_r = 0 in D; a_r(a_t-[r=t]) = 0 in C; d_q = 0 or size_q = 0 for q in R; 2n_q > d_q; z_q > D_q in path), h outside 1..3 in cov, k outside 1..4 or L < 0 in ord, k outside 1..4 in pp, both [i,d] and [i,d*] in one vector of pp, unknown "f", unknown fields.
3. covering = false: refuse C, D, cov, loc mode 1. For v = 17 require covering = false.
4. cov: the enumeration of section 6 for every row with y > 0.
5. Final theorem only if v = 17,18,...,29 are all accepted: for each v the rectangles [a,b] x [c,d] of the accepted files ([0,18490] for a file without "branch", [0,1849] for a file without "branch4") contain every pair of integers of [0,18490] x [0,1849].
6. "br" rows: refuse them in a file without "branch"; refuse a branch that is not a pair of integers 0 <= a <= b. "sp" rows: refuse them in a file without "branch4"; refuse "branch4" in a file without "branch", and one that is not a pair of integers 0 <= c <= d.

---------------------------------------------------------------------------------------------------------------------
## 8. Test vectors

Test vectors, v = 23. m = (11,1,1,1,2,1,1,0,1,1,1,1,1,0,0,0) (orbit of 4 ordered types, d = 4), a = type of its first three edges = (12,2,2,2,3,1,1,0).
- P, c = (5,1,1,1,1,1,1,0): phi_4(m) = 19/288.   D, r = 0: phi_4(m) = 1/12.   C, (0,1): 1/24.   dist(m): phi_3(a) = 288.
- path i = 2, b = (6,1,1,0), w = (0,0,1): phi_4(m) = 89/49140, phi_3(a) = 2/91.
- cov h = 2, s = 10: k = (1,5) on the 2-type (14,4,4,1): 1/7429;  k = (0,1,2) on a: 3/7436429;  k = (0,1,2,3) on m: 1/178474296.
- A, d = type(e_0,e_1) = (15,3,3,2), R = {0,1}: one entry x = (3,1,1,0), y = (2,1,1,1): -1/5.   G1, n = (2,1,0,0): the same entry: 11/49140.
- B1: ([2,0],[1,0]) -2/23, ([2,0],[1,1]) -8/23, ([2,1],[1,0]) -3/23; sum of the four entries -2/23.
- loc s = 11, e = 2, R = {1}, mode 0: 34 entries, sum -7/1020; entry (0,1,3,1),(0,1,4,0): -1/26520.   loc s = 2, e = 1, R = ∅, mode 1: 6 entries, sum 1/15; entry (2,1,1,1),(4,1,0,0): 1/90.
- panel h = 2, s = 10: 46 entries, sum 43/104006; entry [0,1],[1,0]: 5/2704156.
(Entries listed for the ordered type m itself, before folding.)
