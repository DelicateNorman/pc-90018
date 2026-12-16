"""Order at K=34/25. Python integers and fractions only."""
from fractions import Fraction as Q
from math import ceil, factorial

B = Q(68,25)             # twice K
S = 10**20
N, d, n0 = 68000, 80, 160
G0 = Q(91,100)
P0 = Q(311,10**7)
PLAN = [(28,990),(36,1463),(46,2162),(56,3455),
        (66,5106),(76,8160),(84,13041),(90,20841)]

def require(b, label):
    if not b:
        raise ArithmeticError(label)

def up(x, scale=S):
    return Q(ceil(scale*x),scale)

def expneg(t, high):
    """Upper (even) or lower (odd) Taylor sum for exp(-t), argument t/32."""
    require(0<=t<=32,"Taylor range")
    x=Q(1)
    for k in range(20 if high else 21,0,-1):
        x=1-x*t/(32*k)
    require(x>0,"Taylor positivity")
    y=ceil(x*S) if high else int(x*S)
    for _ in range(5):
        y=(y*y+(S-1 if high else 0))//S
    return Q(y,S)

def power(x, numer, denom):
    """Upper integer-grid root with verification by cross multiplication."""
    require(0<x<=1 and numer>0 and denom>0,"power range")
    a=x.numerator**numer*S**denom
    b=x.denominator**numer
    lo,hi=0,S
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**denom*b>=a:hi=mid
        else:lo=mid
    require((hi-1)**denom*b<a<=hi**denom*b,"root")
    return Q(hi,S)

def repeated(x,n):
    """Round up at every multiplication."""
    v=Q(1)
    while n:
        if n%2:v=up(v*x)
        x=up(x*x)
        n//=2
    return v

def matrix():
    prefix=[Q(0)]
    for k in range(1,d+1):
        prefix.append(prefix[-1]+Q(1,k*k)-Q(1,(d+1)**2))
    same=[[],*[[int(S*expneg(B*(prefix[min(d,a+b)]-prefix[a]),True))
                 for b in range(d+1)] for a in range(1,d+1)]]
    flip=[int(S*expneg(B*x,True)) for x in prefix]
    def step(x):
        y=[[]]
        for a in range(1,d+1):
            s=x[min(a+1,d)]
            f=flip[a]*x[1][a]
            y.append([(f+c*u+S-1)//S for c,u in zip(same[a],s)])
        return y
    return step

def seed(damage=False):
    nu=ceil((1-G0)*N/2)
    require(N%2==0 and d<nu<=(N-1)//2 and 2*G0**2+G0>=2,"seed size")
    step=matrix()
    x=[[]]+[[S]*(d+1) for _ in range(d)]
    for _ in range(n0):
        x=step(x)
    y=step(x)
    lam=up(max(Q(v,u) for old,new in zip(x,y) for u,v in zip(old,new)))
    if damage:lam-=Q(1,10**10)
    require(all(S*u>0 and v<=lam*u for old,new in zip(x,y)
                for u,v in zip(old,new)),"supersolution")
    zeta=sum(Q(1,k*k) for k in range(1,1001))+Q(1,1000)
    w=[]
    for j in range(1,17):
        tail=zeta-sum(Q(1,k*k) for k in range(1,j+1))
        cost=2*(sum(Q(1,k) for k in range(1,j+1))+j*tail)
        w.append(expneg(B*up(cost),False))
    H=1+sum(w)
    lower=Q(int(S*(1+sum(v/H**j for j,v in enumerate(w,1)))),S)
    require(1<lower<=H and all(v>0 for v in w),"tiles")
    c=Q(d,2*d+2)+Q(nu,nu+1)-Q(nu,N-nu+1)
    smooth=power(Q(d+1,nu+1),68,25)*expneg(B*c,True)
    require(n0+1>=16 and n0<N-1,"exponents")
    ratio=repeated(up(lam/lower),N-1-n0)*repeated(up(1/lower),n0+1-16)
    p=2*smooth*Q(x[1][0],S)*ratio
    print("nu",nu,"upper",lam,"lower",lower,"initial entry",Q(x[1][0],S))
    print("seed upper in trillionths",ceil(10**12*p))
    require(p<P0,"seed probability")


def ratio(g,p,D,C):
    require(g>Q(3,4) and g<=G0 and C>D+6 and D>=6,"recursion data")
    H=5-4*g+Q(1,1000)
    require(2 < 34000*g/1000,"integral padding")
    n=int(1000*B*g*g)
    s=Q(n,1000)
    require(1<s<=B*g*g,"power")
    def f(r):
        return power(up(2*H/(H+r)),n,1000)
    end=2*(H+D-1)*f(D-1)/(s-1)
    paired=2+4*sum(min(1,2*f(2*j)) for j in range(1,13))
    paired+=4*(H+24)*f(24)/(s-1)
    return end+paired*C*p+D*(D+1)*p+(2*C)**6*p**5/factorial(6)

def bootstrap():
    g,p=G0,P0
    for D,C in PLAN:
        r=ratio(g,p,D,C)
        p=up(p*r,10**12)
        g=Q(int(10**8*g*(1-Q(D+10,2*C))),10**8)
        print("D C density_floor_e8 probability_ceil_e12",D,C,int(g*10**8),int(p*10**12))
    L=26000
    q=Q(3,5)
    a=Q(3,2)
    D=260
    gmin=Q(82,100)
    require(g*(1-Q(D+10,2*L)*a/(a-1))>gmin,"limiting density")
    require(q*a<1 and a**6*q**5<1,"geometric decay")
    r=ratio(gmin,p,D,L+1)
    print("uniform ratio ceiling in millionths",ceil(10**6*r))
    require(r<q,"induction")

if __name__=="__main__":
    import sys
    require(sys.argv[1:] in ([],["--damage"]),"usage: certify.py [--damage]")
    seed(len(sys.argv)>1)
    bootstrap()
    print("PASS")
