# mkspec.py K out: SPEC{K}.md from SPEC41.md (sections 1-7 and the test vectors), with the pair-counting condition (iii) of the cover rows
import sys,re; K=int(sys.argv[1]); s=open("../wt42/ideas/m5_42/SPEC41.md").read()
def R(a,b,n=1):
    global s
    assert s.count(a)>=1,a; s=s.replace(a,b) if n==0 else s.replace(a,b,n)
i,j=s.index("---------------------------------------------------------------------------------------------------------------------\n## 8."),s.index("Test vectors, v = 23."); s=s[:i]+"-"*117+"\n## 8. Test vectors\n\n"+s[j:]
a,b=s.index("Status: this file"),s.index("Conventions. K"); s=s[:a]+f"""Status: a statement of what has to be checked, not a claim that it was. The certificates are in certs/, the checker is check{K}.py; README.md says which of them were accepted.
The text is that of SPEC41.md (the proof for forty-one edges) with {K} in place of the edge number there, and two additions: condition (iii) in 3.6, and the case split of 1.5 with its rows 3.8. Sections 8 and 9 of SPEC41.md (history of the 41-edge duals) are left out.

"""+s[b:]
a=s.index("(Merging goes the other way"); b=s.index("**1.4 What"); s=s[:a]+"(Merging goes the other way, from v to v-1; it is what gives 1.2.)\n\n"+s[b:]
R("The float dual for v = 17 keeps a negative value (-8.5e-3) without all [COV] families, so this is realistic.\n","")
R("present in the float duals with a non negligible weight only for v = 24, 25, 26 and k = 1. Prefer certificates without it.","allowed by the format; README.md says whether a certificate uses it.")
for x,y in ((" = 205"," = %d"%(5*K)),("m(5) >= 42","m(5) >= %d"%(K+1)),("m5-41/1","m5-%d/1"%K),("Claim(41)","Claim(%d)"%K),("K = 41","K = %d"%K),('"K":41','"K":%d'%K),(">= 41.",">= %d."%K)): R(x,y,0)
s=re.sub(r"\b41 (distinct edges|edges)",r"%d \1"%K,s); R("until it has exactly 41","until it has exactly %d"%K)
R("  Let G be the group of permutations of the 2^{h+1} classes","""  (iii) *Pair counting.* For every partial colouring of the free vertices, that is for all disjoint A, B ⊆ {0..h-1} (x_t red for t in A, blue for t in B, uncoloured otherwise),
     sum over U of (6 - (5-|U|+|U∩A|)|U∩B|) X_U  +  sum over U of (6 - |U∩A|(5-|U|+|U∩B|)) X_{2^h+U}  <=  6K - (s+|A|)(b+|B|).
     Proof. Let R' = the red vertices and the x_t with t in A, B' = the blue ones and the x_t with t in B: |R'| = s+|A|, |B'| = b+|B|, disjoint. Every pair of R' x B' lies in an edge [COV], so sum over all K edges of |e∩R'||e∩B'| >= |R'||B'|.
     Each term is <= 6, because |e∩R'|+|e∩B'| <= 5; so the sum over ANY set of edges, here the relevant ones, of 6 - |e∩R'||e∩B'| is <= 6K - |R'||B'|. A relevant edge of class U has 5-|U| red vertices outside the free set and no blue one there, so
     |e∩R'| = 5-|U|+|U∩A| and |e∩B'| = |U∩B|; for the class 2^h+U exchange the roles. (A = B = ∅ gives 6 sum X_c <= 6K - sb, which is (ii).) The set of these 3^h inequalities is mapped to itself by the group G below.
  Let G be the group of permutations of the 2^{h+1} classes""")
R("X >= 0 that satisfy (i) and (ii), in exact","X >= 0 that satisfy (i), (ii) and (iii), in exact")
R("and for those satisfying (i) test p(X) >= 0 in exact integers.","and for those satisfying (i) and (iii) test p(X) >= 0 in exact integers.")
R("Do the covering test only when p(X) < 0.","Do the tests of (i) and (iii) only when p(X) < 0.")
R("so is the set of X. (a)","so is the set of X satisfying (i), (ii), (iii). (a)")
R("---------------------------------------------------------------------------------------------------------------------\n## 2. Unknowns",f"""**1.5 Case split on one integer.** For a hypergraph H let c(i) = i(i-1)/2 and
     L(H) = sum over the ordered pairs (e,e') of edges, e = e' allowed, of c(|e∩e'|)   ( = sum over the pairs of vertices of codeg^2 ).
L(H) is an integer and 0 <= L(H) <= 10 K^2 = {10*K*K}, because 0 <= c(i) <= c(5) = 10. A certificate may carry the field "branch": [a,b], integers 0 <= a <= b; it then only excludes the counterexamples (on v vertices, with
the flag `covering` as before) that have a <= L(H) <= b. Only such a certificate may use the rows of 3.8. A certificate without the field excludes all of them, like "branch": [0,{10*K*K}].
In 1.4 a value of v may be served by several certificates, if every integer 0, 1, ..., {10*K*K} lies in the interval of one accepted certificate for this v.
(Why it helps: the unknowns T of section 2 satisfy linear and semidefinite conditions, so an average of the T of several hypergraphs satisfies them too; for one hypergraph L is one number, and 3.8 says so.)

---------------------------------------------------------------------------------------------------------------------
## 2. Unknowns""")
R("---------------------------------------------------------------------------------------------------------------------\n## 4. Square blocks","""**3.8 br (t, j)**, only in a certificate with "branch": [a,b] (1.5). t in {0,1,2}, j in {-1,0,1,2,3,4,5}, j = -1 if t = 0. With L = L(H) and N_j = number of ordered pairs of edges with |e∩e'| = j (N_{-1} := 1), the values are
     t = 0: (L-a)(b-L);     t = 1: (L-a) N_j;     t = 2: (b-L) N_j.      All are >= 0 because a <= L <= b and N_j >= 0.
  With i = |e_0∩e_1| (= m_3 for a 2-type, m_3+m_7+m_11+m_15 for a 4-type), k = |e_2∩e_3| (= m_12+m_13+m_14+m_15), c(i) = i(i-1)/2, and since L N_j and L^2 are sums over (e_0,e_1,e_2,e_3), all ordered quadruples, repetitions allowed:
     t = 0:            phi_4(m) = -c(i)c(k),       phi_2(m) = (a+b)c(i),      phi_0 = -ab.
     t = 1, j = -1:    phi_2(m) = c(i),            phi_0 = -a.                t = 2, j = -1:   phi_2(m) = -c(i),            phi_0 = b.
     t = 1, j >= 0:    phi_4(m) = c(i)[k=j],       phi_2(m) = -a[i=j].        t = 2, j >= 0:   phi_4(m) = -c(i)[k=j],       phi_2(m) = b[i=j].
  JSON {"f":"br","t":t,"j":j,"y":num}

---------------------------------------------------------------------------------------------------------------------
## 4. Square blocks""")
R('"covering":true|false,','"covering":true|false,   (optional: "branch":[a,b], see 1.5)')
R("One JSON file per v. num","One JSON file per v, or per case of 1.5. num")
R("5. Final theorem only if v = 17,18,...,29 are all accepted (one accepted file per v).",f"5. Final theorem only if v = 17,18,...,29 are all accepted: for each v the intervals of the accepted files (the interval is [0,{10*K*K}] for a file without \"branch\") contain every integer from 0 to {10*K*K}.\n6. \"br\" rows: refuse them in a file without \"branch\"; refuse a branch that is not a pair of integers 0 <= a <= b.")
open(sys.argv[2],"w").write(s); print([l for l in s.split("\n") if re.search(r"\b41\b|\b205\b",l)])
