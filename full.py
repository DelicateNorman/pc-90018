"""Direct interval audit of all 67999 residual transitions.
No Collatz vector. Uses python-flint and a temporary C++ executable.
"""
from flint import arb as R, ctx
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

ctx.prec=160
assert __debug__
unit=2**44
B=R(68)/25
N=68000
d=80
ell=[R(0)]+[R(1)/j**2-R(1)/81**2 for j in range(1,d+1)]
def above(v):
    k=int(float(v)*unit)+2
    assert v*unit<k and 0<k<=unit+2
    return str(k)
table=[]
for a in range(1,d+1):
    for b in range(d+1):
        table.append(above((-B*sum(ell[a+1:a+b+1])).exp()))
    table.append(above((-B*sum(ell[:a+1])).exp()))

with TemporaryDirectory() as tmp:
    exe=str(Path(tmp)/"audit")
    run(["g++","-O3","-std=c++17",str(Path(__file__).with_name("forward.cpp")),"-o",exe],check=True)
    val=run([exe],input=" ".join(table),text=True,capture_output=True,check=True)
    residual=R(val.stdout.strip())/unit

# Full lower tile partition by a scalar recursion; use floors at
# each step, independently of the elementary induction in certify.py.
tiles=[]
for j in range(1,17):
    c=2*(sum(R(1)/k for k in range(1,j+1))+
         j*(R.pi()**2/6-sum(R(1)/k**2 for k in range(1,j+1))))
    weight=(-B*c).exp()
    k=int(float(weight)*2**70)-10
    assert 0<k<weight*2**70
    tiles.append(k)
Z=[2**70]
for i in range(1,N+1):
    Z.append(Z[-1]+(sum(w*Z[i-2-j] for j,w in enumerate(tiles) if j+2<=i)>>70))
nu=3060
# Exact crossing counts using the capped kernel; no harmonic integral estimate.
cost=sum(min(j,N-j,nu)/R(max(j,81)**2) for j in range(1,N))
p=2*(-B*cost).exp()*residual*2**70/Z[-1]
print("residual",residual,"smooth",cost,"probability upper estimate",p,flush=True)
assert p<R("0.0000311")
