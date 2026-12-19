"""Build dyadic interval tables for shape.cpp, outward rounded by Arb."""
import sys,datetime
from flint import arb as R,ctx
ctx.prec=145
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
Q=4096
T=128
U=2048
Z=12551 # 3.0642 < Z/4096
scale=2**36
def ball(x,y):
    return R(x).union(R(y))
def pair(x):
    a=(x*scale).lower().floor().unique_fmpz()
    b=(x*scale).upper().ceil().unique_fmpz()
    assert a is not None and b is not None
    assert max(abs(int(a)),abs(int(b)))<2**52
    return f'{a} {b}'
def terms(x,pm):
    z=x*pm
    ez=z.exp()
    g=pm*4*(ez-1)/(1+3*ez)
    G=R(16)/3*((1+3*ez)/4).log()-4*z
    gp=16*ez/(1+3*ez)**2
    gpp=pm*(1-6*ez/(1+3*ez))*gp
    b=1 if pm==1 else 4
    H=pm*b*(27*ez+6-1/ez)/64
    Hp=b*(27*ez+1/ez)/64
    Hpp=pm*b*(27*ez-1/ez)/64
    return G,g,gp,Hp,Hpp,gpp

def shapes(j,pm):
    left=R(j)/Q
    right=left+R(1)/Q
    G,g,*_=terms(left,pm)
    s=(2*G).sqrt()
    L=ball(left,right)
    _,g0,gp,hp,hpp,gpp=terms(L,pm)
    # |g''| <= 4/3, integrate once for g(x)/x and twice for 2G(x)/x^2.
    A=(g/left if j else R(1))+R(0,R(2)/(3*Q))
    B=(2*G/left**2 if j else R(1))+R(0,R(4)/(9*Q))
    p=A/B.sqrt()
    vals=p,hp/p,gp/p**3,(hpp*g0-hp*gp)/p**3,(3*gp**2-g0*gpp)/p**5
    assert min(vals[0],vals[1],vals[2],vals[4])>0
    return s,*vals
def weight(r,t):
    v=1-r**2
    w=(r**2+v*t**2).sqrt()
    if r>0 and r<1:
        A=(v.sqrt()*t/r).asinh()/v.sqrt()
        B=(t*w-r**2*A)/(2*v)
        X=t/w
    elif r>0:
        A=t; B=t**3/3; X=t
    else:
        A=R(0) # represents infinity and is excluded from the test
        B=t**2/2
        X=R(1 if t>0 else 0)
    return w,A,B,X,X-X**3/3
if __name__=='__main__':
    print(now(),ctx.prec,Q,Z,T,U,scale,flush=True)
    with open('tables.dat','w') as out:
        print(Q,Z,T,U,scale,file=out)
        for pm in (1,-1):
            for j in range(Z+1):
                print(*map(pair,shapes(j,pm)),file=out)
        print('shape tables done',now(),flush=True)
        for k in range(U+1):
            for j in range(T+1):
                print(*map(pair,weight(R(k)/U,R(j)/T)),file=out)
    print('done',now(),flush=True)
