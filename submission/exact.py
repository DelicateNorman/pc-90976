"""Independent rational checks for the Abel coefficients and recovery system."""
from fractions import Fraction as F
from math import comb,factorial
def beta(i):
    return F(comb(2*i,i),4**i)
def root(i):
    return F(1) if i==0 else beta(i)-beta(i-1)
def coeff(k,i):
    # Expand 2 sqrt(1-u) times the integral of (u+(1-u)v^2)^k on v in [0,1].
    return sum(F(2*comb(k,j)*comb(j,l)*(-1)**l,2*j+1)*root(i-k+j-l)
               for j in range(k+1) for l in range(j+1) if k-j+l<=i)
def target(k,i):
    return beta(i)/F(2*k+1-2*i,2)
for k in range(17):
    for i in range(32):
        assert coeff(k,i)==target(k,i)
        if i>0:
            assert target(k+1,i)-F(1,2*k+2)*(target(0,i)-target(k+1,i))==target(k,i-1)
assert coeff(0,1)!=beta(1)/F(3,2)
print("544 Taylor coefficients and the monomial hard-edge identities passed.")
for m,p in [(16,4),(32,6),(45,10),(96,18)]:
    C=[[1/F(2*(m-i-j)+1,2) for j in range(p+1)] for i in range(p+1)]
    # Independent Gauss-Jordan inversion over the rationals.
    M=[row+[F(i==j) for j in range(p+1)] for i,row in enumerate(C)]
    for i in range(p+1):
        v=M[i][i]
        assert v
        M[i]=[x/v for x in M[i]]
        for j in range(p+1):
            if j!=i:
                M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
    inv=[row[p+1:] for row in M]
    for i in range(p+1):
        for j in range(p+1):
            bnd=F((m+1)**(2*p+1),factorial(i)*factorial(p-i)*factorial(j)*factorial(p-j))
            assert abs(inv[i][j])<=bnd
    desired=[F(0),F(1),F(-3),F(2)]+[F(0)]*(p-3)
    a=[sum(x*y/beta(j) for j,(x,y) in enumerate(zip(row,desired))) for row in inv]
    def certificate(a):
        return all(beta(i)*sum(x*y for x,y in zip(row,a))==desired[i] for i,row in enumerate(C))
    assert certificate(a)
    assert not certificate([a[0]+F(1,10**50)]+a[1:])
    assert not certificate(a[::-1])
    q=[a[j]*F(2*(m-j),2*(m-j)+1) for j in range(p+1)]
    assert sum(q[j]/(m-j) for j in range(p+1))==0
    assert sum(a[j]/(m-j) for j in range(p+1))!=0
    print("passed order",p+1,"inverse, prescribed series and three altered constructions")
