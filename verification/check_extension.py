from math import comb
from fractions import Fraction as F
for n in range(1,19):
 h=[comb(n,k)*2**k*(-1)**(n-k)-(k==0) for k in range(n+1)]
 m=sum(max(0,v) for v in h)
 assert sum(h)==0 and abs(sum((-1)**k*v for k,v in enumerate(h)))==2*m
 assert [sum(F(h[k]*comb(k,j),2**k) for k in range(j,n+1)) for j in range(n+1)]==[-1]+[0]*(n-1)+[1]
 for p in (F(0),F(1,13),F(1,4)):
  for x in (0,1):
   y=x*(1-p)+(1-x)*p
   assert (y-p)/(1-2*p)==x
   assert y*(1-y)==p*(1-p)
print('Half thinning, parity and score correction passed through N=18.')
