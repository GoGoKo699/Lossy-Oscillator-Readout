"""The test enumerates signed input polynomials, applies thinning directly and checks the uniform derivative of the block OR inverse below its saturation cap."""
from math import comb

for n in range(1,13):
    h = [comb(n,j)*2**j*(-1)**(n-j) for j in range(n+1)]
    h[0] -= 1
    assert sum(h) == 0
    out = [sum(h[j]*comb(j,i)/2**j for j in range(i,n+1))
           for i in range(n+1)]
    assert out == [-1]+[0]*(n-1)+[1]
    assert abs(sum((-1)**j*x for j,x in enumerate(h))) == sum(map(abs,h))
for k in (2,10,100,1000):
    for i in range(101):
        t = i/(400*k)
        y = 1-(1-t)**k
        assert y <= .250000001
        assert (1-y)**(1/k-1) <= 2
        assert abs((1-(1-y)**(1/k))-t) < 1e-12
print("OK")
