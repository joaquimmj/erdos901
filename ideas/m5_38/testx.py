# test of genx.cpp: (1) row.T(H,x) equals the brute-force average of the defining product, on random H; (2) all rows >= 0 on the Fano plane
import itertools, random, subprocess, numpy as np, sys
def canon(m,xm):
    best=None
    for p in itertools.permutations(range(3)):
        P=lambda k: sum(1<<p[j] for j in range(3) if k>>j&1); q=[0]*8
        for k in range(8): q[P(k)]=m[k]
        c=(q[7],q[3],q[5],q[6],P(xm)); best=c if best is None or c<best else best
    return best
def Tvec(H,v,x,types):
    ix={t:i for i,t in enumerate(types)}; T=np.zeros(len(types)); seen={}
    cnt={}
    for tr in itertools.product(H,repeat=3):
        m=[0]*8; 
        for y in range(v): m[sum(1<<j for j in range(3) if y in tr[j])]+=1
        xm=sum(1<<j for j in range(3) if x in tr[j]); key=(m[7],m[3],m[5],m[6],xm); cnt[key]=cnt.get(key,0)+1
        T[ix[canon(m,xm)]]=0; seen[key]=canon(m,xm)
    for k,c in cnt.items(): T[ix[seen[k]]]=c     # equal for all ordered types of a class
    return T
def load(fn):
    ty=[tuple(map(int,l.split())) for l in open(fn+".ty")]; tags=open(fn+".tag").read().split("\n")[:-1]; return ty,tags,np.fromfile(fn+".bin").reshape(len(tags),len(ty))
def brute(H,v,x,n,D,dmin,tag):
    fam,arg=tag.split(":"); a=list(map(int,arg.split(","))); V=[y for y in range(v) if y!=x]; f=lambda S: sum(1 for e in H if e<=S or not(e&S)); deg=lambda y: sum(y in e for e in H); cod=lambda y,z: sum(y in e and z in e for e in H)
    subs=lambda X,k: map(set,itertools.combinations(sorted(X),k)); tot=0.
    form=lambda k,m: [lambda:cod(x,m[0])-1,lambda:deg(m[0])-dmin,lambda:D-deg(m[0]),lambda:cod(m[0],m[1])-1][k]()
    if fam[0] in "PZ":
        i,xs=a[:2]
        for e,g in itertools.product(H,repeat=2):
            if len(e&g)!=i or (x in e)+2*(x in g)!=xs: continue
            R=[[y for y in V if (y in e)+2*(y in g)==s] for s in range(4)]; vals=[]
            if fam=="P":
                for c in itertools.product(*[list(subs(R[s],a[2+s])) for s in range(4)]): vals.append(f(set().union(*c)|{x})-1)
            elif fam=="ZW":
                vals=[cod(p,q)-1 for p in R[a[2]] for q in R[a[3]] if p!=q]
            else: vals=[{"ZX":cod(x,p)-1,"ZL":deg(p)-dmin,"ZU":D-deg(p)}[fam] for p in R[a[2]]]
            tot+=np.mean(vals)
        return tot
    for e in H:
        xs=a[4] if fam[0] in "YJ" else a[0]
        if (x in e)!=bool(xs): continue
        I=[y for y in V if y in e]; O=[y for y in V if y not in e]; vals=[]
        if fam[0] in "QI":
            p,q=a[1:5],a[5:9]
            def split(X,c):
                X=set(X)
                for A in subs(X,c[0]):
                    for B in subs(X-A,c[1]):
                        for C in subs(X-A-B,c[2]): yield (A,B,C,X-A-B-C)
            for A in split(I,p):
                for B in split(O,[q[j]-p[j] for j in range(4)]):
                    S=A[2]|A[3]|B[2]|B[3]|{x}; U=A[1]|A[3]|B[1]|B[3]|{x}; k=int(fam[1:]) if fam[0]=="I" else 0; vals.append((f(S)-k)*(f(S)-k-1) if k else (f(S)-1)*(f(U)-1))
        elif fam[0]=="S":
            k=int(fam[1:]); _,e1,s1,e2,s2,aa,bb=a
            for m in itertools.permutations(V,2 if k==3 else 1):
                if (m[0] in e)!=bool(e1) or (k==3 and (m[1] in e)!=bool(e2)): continue
                M=set(m); ins={y for y,s in zip(m,(s1,s2)) if s}
                for A in subs(set(I)-M,aa):
                    for B in subs(set(O)-M,bb): vals.append(form(k,m)*(f(A|B|ins|{x})-1))
        else:
            k,l,sh,me,_=a; na=2 if k==3 else 1; nb=2 if l==3 else 1; tm=na+nb-sh
            for m in itertools.permutations(V,tm):
                if any((m[j] in e)!=bool(me>>j&1) for j in range(tm)): continue
                A,B=form(k,m),form(l,m[na-sh:])
                if fam[0]=="J": q=int(fam[1:]); N=A+(dmin if k==1 else 1); vals.append((N-q)*(N-q-1))
                else: vals.append(A*B)
        tot+=np.mean(vals)
    return tot
if __name__=="__main__":
    random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1); n,v,D,dmin=3,7,3,3; ty,tags,R=load("gx/t3"); byf={}
    for i,t in enumerate(tags): byf.setdefault(t.split(":")[0]+(t.split(":")[1].split(",")[0]+t.split(":")[1].split(",")[1] if t[0]=="Y" else ""),[]).append(i)
    worst=0; N=0
    for rep in range(3):
        H=[frozenset(c) for c in random.sample(list(itertools.combinations(range(v),n)),random.choice([5,7,9]))]; x=random.randrange(v); T=Tvec(H,v,x,ty)
        for fam,L in byf.items():
            for i in random.sample(L,min(6,len(L))):
                b=brute(H,v,x,n,D,dmin,tags[i]); r=R[i]@T; worst=max(worst,abs(b-r)); N+=1
                if abs(b-r)>1e-9: print("MISMATCH",tags[i],b,r)
    print("identity checks:",N,"families:",len(byf),"max error",worst)
    F=[frozenset(e) for e in [(0,1,3),(1,2,4),(2,3,5),(3,4,6),(4,5,0),(5,6,1),(6,0,2)]]; T=Tvec(F,7,0,ty); print("Fano: min over all rows",(R@T).min())
