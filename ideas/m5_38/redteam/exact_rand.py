from exact import *
rng=random.Random(int(sys.argv[1])); t0=time.time(); n=0; mx={}
while time.time()-t0<45:
    v=rng.choice([10,11,12,13]); K=rng.choice([5,6]); E=rand_H(rng,v,K); sp=C.space(v,K); T=T_vec(E,sp.orbit,sp.size,v)
    for k in ([0] if rng.random()<.5 else [rng.randint(1,4)]):
        G=rng.choice([1,2,5,16]); V,F=truth(E,v,k,G); top=rng.choice([0,.2,1,3])
        for rep in range(6):
            L=lambda:['%.4f'%rng.uniform(0,top) for _ in range(G)]; u=[rng.randint(0,1) for _ in range(G)] if rep else [0]*G; kd=rng.choice('012')
            tr=sum(V[a] if u[a] else F[kd][a] for a in range(G)); b=bound(sp,T,k,G,L(),L(),L(),L(),u,kd,K); n+=1; assert tr<=b+Fr(1,10**60),(E,k,kd,u); mx[k]=max(mx.get(k,0),float(tr/b)) if kd!='0' and b else mx.get(k,0)
print('random small H: exact inequalities',n,'max true/bound by k (kinds 1,2 cells)',{a:round(b,3) for a,b in mx.items()})
