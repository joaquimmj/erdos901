import re,os
d='SCRATCH/review42/independent/'
A={};B={}
for f in('val2.txt','val3.txt'):
    for l in open(d+f):
        m=re.match(r'(\S+) .*VALUE (\S+)',l); A[m[1]]=m[2]
for l in open(d+'chk.txt'):
    m=re.match(r'(\w+) (\S+): .*VALUE=(\S+?)=',l)
    if m: B[m[2]]=(m[1],m[3])
for k in sorted(A): print(k,A[k],B.get(k),'EQUAL' if k in B and B[k][1]==A[k] else 'DIFF/NA')
print(open(d+'chk.txt').read().count('CHANGED'))
