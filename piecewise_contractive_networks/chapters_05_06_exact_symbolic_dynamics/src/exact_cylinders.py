"""Exact prefix enumeration, for rational parameters and small signed graphs."""
from fractions import Fraction as Q
from itertools import product

def enumerate_words(W,a,theta,t_max):
    """Track boxes of initial conditions, including endpoints and ties."""
    n=len(W)
    assert n and all(len(row)==n for row in W)
    assert 0<=a<1 and 0<theta<1 and t_max>=0
    words={():(((Q(0),Q(1),True,True),)*n,(Q(0),)*n)}
    scale=Q(1)
    for depth in range(t_max+1):
        yield set(words)
        if depth==t_max:break
        nxt={}
        for word,(box,offset) in words.items():
            for z in product(range(2),repeat=n):
                res=[]
                for i,(lo,hi,lc,hc) in enumerate(box):
                    if scale==0:
                        if z[i]!=int(offset[i]>theta):break
                    else:
                        u=(theta-offset[i])/scale
                        if z[i]==1 and u>=lo:lo,lc=u,False
                        if z[i]==0 and u<hi:hi,hc=u,True
                    if lo>hi or (lo==hi and not(lc and hc)):break
                    res.append((lo,hi,lc,hc))
                if len(res)==n:
                    b=tuple(int(sum(w*(2*bit-1) for w,bit in zip(row,z))>0) for row in W)
                    nxt[word+(z,)]=(tuple(res),tuple(a*d+(1-a)*bit for d,bit in zip(offset,b)))
        words=nxt
        scale*=a

if __name__=="__main__":
    W=[[-1]]
    words=list(enumerate_words(W,Q(3,5),Q(1,2),8))
    assert [len(x) for x in words]==[1,2]+[4]*7
    assert {"".join(str(z[0]) for z in w) for w in words[3]}=={"001","010","101","110"}
    for a,theta in [(Q(0),Q(1,2)),(Q(2,7),Q(3,10))]:
        assert [len(w) for w in enumerate_words(W,a,theta,8)]==[1]+[2]*8
    for a,theta in [(Q(3,5),Q(1,2)),(Q(2,3),Q(3,10)),(Q(0),Q(1,2))]:
        history=list(enumerate_words([[0,-1],[1,0]],a,theta,5))
        for parent,child in zip(history,history[1:]):
            assert {w[:-1] for w in child}==parent
            assert all(sum(w[:-1]==p for w in child) in {1,2,4} for p in parent)
    # Symbolic saturation without a physical periodic point.
    a, theta = Q(1, 2), Q(2, 3)
    words = list(enumerate_words(W, a, theta, 8))
    assert [len(w) for w in words] == [1, 2] + [3] * 7
    assert {"".join(str(z[0]) for z in w) for w in words[3]} == {"001", "010", "101"}
    x_low = a / (1 + a)
    x_high = 1 / (1 + a)
    assert x_low < theta == x_high
    assert a*x_low+(1-a) == x_high and a*x_high+(1-a) != x_low

    # Unrestricted binary endpoint cover certifies a gap outside a<a_0.
    a, theta, depth = Q(1, 3), Q(1, 6), 3
    assert a > min(theta, 1-theta)
    endpoints = {(1-a)*sum(a**j*bit for j, bit in enumerate(bits))
                 for bits in product(range(2), repeat=depth)}
    assert all(not (s <= theta <= s+a**depth) for s in endpoints)
    print("Exact checks passed: branching, Boolean regime, boundary saturation and separated gap.")
