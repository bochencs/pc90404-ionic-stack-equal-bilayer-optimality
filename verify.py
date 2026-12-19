"""Complete Arb certificate for the stationary-price and Hessian tests.

No files required. Shape and kernel enclosures come from tabs.py.
"""
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
import flint
from tabs import R,ctx,now,Q,Z,T,U,shapes,weight
ctx.prec=156
rational=lambda a,b:R(a)/b

def nonnegative(r):
    return max(R(0),r.lower()).union(max(R(0),r.upper()))
def cache_side(pm):
    rows=[shapes(j,pm) for j in range(Z+1)]
    speeds=[a[0] for a in rows]
    left=[s.lower() for s in speeds]
    right=[s.upper() for s in speeds]
    assert all(hi<lo for hi,lo in zip(right,left[1:]))
    def span(a,b):
        return left[a].union(right[b])
    def join(a,b):
        return tuple(x.union(y) for x,y in zip(a,b,strict=True))
    lev=[rows]
    j=1
    while j*2<=Z+1:
        arr=lev[-1]
        lev.append([join(arr[i],arr[i+j]) for i in range(len(arr)-j)])
        j*=2
    def bounds(a,b):
        assert 0<=a<=b<=Z
        k=(b-a+1).bit_length()-1
        return join(lev[k][a],lev[k][b+1-2**k])[1:]
    def values(s):
        j=max(0,bisect_right(right,s.lower())-1)
        k=max(0,bisect_right(left,s.upper())-1)
        return bounds(j,k)
    return span,bounds,values

@lru_cache(None)
def kernel(k,j):
    return weight(R(k)/U,R(j)/T)
def integral(data):
    # Lower/upper step functions integrated against a nonnegative weight.
    # data contains pairs (value interval on bin, cumulative mass at bin end).
    lo=hi=R(0)
    lp=hp=F=R(0)
    for coeff,G in data:
        l=coeff.lower(); h=coeff.upper()
        lo+=(lp-l)*F
        hi+=(hp-h)*F
        lp,hp,F=l,h,G
    return (lo+lp*F).union(hi+hp*F)

@lru_cache(None)
def moments(j,x,r,stride):
    span,bounds,values=sides[j]
    s=span(*x)
    p,ae,be,_,_=bounds(*x)
    cells=[[] for _ in range(6)]
    max_a=R(0)
    for k in range(stride,T+1,stride):
        low=kernel(r[0],k)
        high=kernel(r[1],k)
        w=kernel(r[0],k-stride)[0].union(high[0])
        t2=(R(k-stride)/T).union(R(k)/T)**2
        _,A,B,F,J=values(s*w)
        max_a=max(max_a,A.upper())
        a0=high[1] if not r[0] else low[1].union(high[1])
        a2=low[2].union(high[2])
        b0=low[3].union(high[3])
        v=low[4].union(high[4])
        for cell,pair in zip(cells,((A,a0),(A,a2),(B,b0),(t2*B,b0),((1-t2)*F,b0),(J,v)),strict=True):
            cell.append(pair)
    A0,A2,B0,B2,U0,V0=[integral(cell) for cell in cells]
    r2=(R(r[0]**2)/U**2).union(R(r[1]**2)/U**2)
    b_r=R(r[1])/U*max_a if not r[0] else r2*A0
    return s,p,ae,be,A0.lower(),A2,B0,B2,U0,V0,r2,b_r

def test(box,stride):
    a=[moments(j,box[j],box[2+j],stride) for j in (0,1)]
    g=[nonnegative(x[0]*x[1]) for x in a]
    if not (g[0].lower()+g[1].lower()>0):return None
    nu=[]
    top=bottom=R(0)
    for j,(s,p,ae,be,A0,A2,B0,B2,u,v,r2,ra) in enumerate(a):
        if not B0>0:return None
        g1=g[1-j]
        lo=g1.lower()/(g1.lower()+g[j].upper())
        hi=g1.upper()/(g1.upper()+g[j].lower())
        n=lo.union(hi)
        nu.append(n)
        m=B2/B0
        m=max(R(0),m.lower()).union(min((R(1)/3).upper(),m.upper()))
        top+=n*p*(A2-m.lower()*A0)
        bottom+=n*(1-m)
    c=max(R(0),(top.upper()/max((R(2)/3).lower(),bottom.lower())).upper())
    d=[];price=R(0)
    for s,p,ae,be,A0,A2,B0,B2,u,v,r2,ra in a:
        if not p>0:return None
        d.append(((A0-c/p)/B0).lower())
        price+=max(d[-1],R(0))*r2*s**2
    if price>R(29)/100:return 'price'
    z=R(0)
    for j,(s,p,ae,be,A0,A2,B0,B2,u,v,r2,ra) in enumerate(a):
        if not (d[j]>0 and s>0 and r2<1 and v>0):return None
        term=ae-ra*be/B0-(1-r2*be/B0)*c/p
        h=u+d[j]*v
        if not (term>0 and h>0):return None
        z+=2*c*nu[j]*r2/(p*(1-r2)*h)
    return 'hessian' if z<1 else None

def cover(box,d=0):
    global depth
    depth=max(depth,d)
    if (box[0][1]+box[1][1])*1000<1386*Q or (box[0][0]+box[1][0])*1000>3064*Q:
        cnt['sum']+=1
        return
    def v2(j):
        s=sides[j][0](*box[j])
        r=box[2+j]
        return s**2*(1-(R(r[0])/U).union(R(r[1])/U)**2)
    if not v2(0).overlaps(v2(1)):
        cnt['speed']+=1
        return
    if d>=5:
        ok=test(box,1 if d>=15 else 4 if d>=10 else 8)
        if ok:
            cnt[ok]+=1
            return
    scores=[(hi-lo)*(5 if k>=2 else 1) if hi-lo>1 else 0 for k,(lo,hi) in enumerate(box)]
    k=max(range(4),key=scores.__getitem__)
    assert scores[k]>0,box
    lo,hi=box[k]
    mid=(lo+hi)//2
    for sub in ((lo,mid),(mid,hi)):cover(box[:k]+(sub,)+box[k+1:],d+1)
    cnt['split']+=1

if __name__=='__main__':
    print(now(),'Arb via python-flint',flint.__version__,'bits',ctx.prec,flush=True)
    assert Z*1000>3064*Q and T%8==0
    sides=[cache_side(1),cache_side(-1)]
    cnt=Counter();depth=0
    print(now(),'coefficient bounds ready',flush=True)
    cover(((0,Z),(0,Z),(0,U),(0,U)))
    print(dict(cnt),'maximum depth',depth,moments.cache_info())
    print('PASS',now())
