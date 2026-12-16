"""Exhaustive small-pattern diagnostics; not inputs to the proof."""
from fractions import Fraction as Q
from itertools import product,groupby
from collections import Counter
from math import ceil

assert __debug__
def runs(C,D):
    count=Counter()
    cells=set(range(2*C))
    observed={frozenset((i,i+1)) for i in range(2*C-1)}
    pairs=set()
    for mask in range(1<<(2*C-1)):
        # Index by left cell of child, starting at zero.
        bad={i for i in range(2*C-1) if mask>>i&1}
        if not bad:continue
        marks=[]
        for i in sorted(bad):
            if not marks or i>=marks[-1]+2:marks.append(i)
        if len(marks)>=6:
            count["tail"]+=1
            continue
        keep=set(range(2*C-1))
        blocks=[]
        for i in marks:
            keep-={i,i+1}
        assert not bad&keep
        for yes,group in groupby(range(2*C-1),key=keep.__contains__):
            seq=list(group)
            if yes:blocks.append(seq)
        if any(j==i+2 for i,j in zip(marks,marks[1:])):
            count["empty middle"]+=1
            continue
        # The skipped child creates D+1 choices at the right edge.
        if marks[0]<D and 2*C-2-marks[-1]<=D:
            pairs.add((marks[0],marks[-1]))
            assert len(marks)>=2
            count["both ends"]+=1
            continue
        kept=[]
        for block in blocks:
            if (block[0]==0 or block[-1]==2*C-2) and len(block)<D:continue
            kept.append(block)
        assert sum(map(len,kept))>=2*C-10-D
        selected=set()
        for block in kept:
            for i in block[::2]:
                assert not selected&{i,i+1}
                selected.update((i,i+1))
        assert len(selected)>=sum(map(len,kept))
        for left,right in zip(kept,kept[1:]):
            a,b=left[-1]+1,right[0]
            assert a in marks and b-a==2 and frozenset((a,b)) not in observed
            count["bridges"]+=1
        count["kept"]+=1
    assert len(pairs)<=D*(D+1)
    print(C,D,sorted(count.items()))
    assert all(count[k] for k in ["both ends","empty middle","tail","bridges","kept"])
for C in [8,9]:
    runs(C,3)

N,d=12,3
ell=[Q(0)]+[max(0,Q(1,j*j)-Q(1,(d+1)**2)) for j in range(1,N)]
phi=[Q(0)]+[Q(1,max(d+1,j)**2) for j in range(1,N)]
prefix=[sum(ell[:j+1]) for j in range(d+1)]
def unlike(word,kernel,cut=None):
    return sum(kernel[j-i] for i in range(N) for j in range(i+1,N)
               if word[i]!=word[j] and (cut is None or cut[j]-cut[i]==1))
for word in product([0,1],repeat=N):
    m=sum(word)
    assert unlike(word,phi)>=unlike([0]*(N-m)+[1]*m,phi)
    a,b,cost=1,0,0
    label=[0]
    for x,y in zip(word,word[1:]):
        label.append(label[-1]+(x!=y))
        if x==y:
            cost+=prefix[min(d,a+b)]-prefix[a]
            a=min(a+1,d)
        else:
            cost+=prefix[a]
            a,b=1,a
    assert cost==unlike(word,ell,label)<=unlike(word,ell)
print(2**N,"words: PASS")
