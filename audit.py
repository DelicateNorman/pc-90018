"""Independent scale propagation using real balls and no exponent truncation."""
from flint import arb as A, ctx

assert __debug__
ctx.prec=160
g,p=A(".91"),A(".0000311")
def loss(D,C,u,x):
    k=5-4*u+A(1)/1000
    s=A(68)*u*u/25
    f=lambda r:(2*k/(r+k))**s
    b=2*f(D-1)*(D-1+k)/(s-1)
    a=2+4*(sum(2*f(2*i) if 2*f(2*i)<1 else A(1) for i in range(1,13))
           +(24+k)*f(24)/(s-1))
    return b+x*(C*a+D*(D+1))+((2*C)**6)*x**5/720

for D,C in zip([28,36,46,56,66,76,84,90],[990,1463,2162,3455,5106,8160,13041,20841]):
    p*=loss(D,C,g,p)
    g*=A(2*C-10-D)/(2*C)
assert p<A(".000000401") and g>A(".84287")
print("after 8:",g,p)
r=loss(260,26001,A(".82"),A(".000000401"))
print("uniform ratio:",r)
assert r<A(".60") and g*(1-A(405)/26000)>A(".82")
print("PASS")
