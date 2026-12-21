import sys; from randh import randh
for v in map(int,sys.argv[2:]):
    H,u=randh(v,37,int(sys.argv[1])); print(v,len(H),5); [print(*e) for e in H]
