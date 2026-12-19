"""Independent algebra and direct second variation checks. No interval claims."""
import datetime,math
from fractions import Fraction as R
import numpy as np
import sympy as s
from shape import sample,val,inv,roots_legendre
print(datetime.datetime.now(datetime.timezone.utc).isoformat())
q,t,m=s.symbols("q t m",real=True)
rho=lambda z:R(3,16)*(2+z+1/z)
g=lambda z:4*(z-3)/(3*(z+1))
k=s.symbols("k")
trueB=(rho(t*k)-4*rho(t/k)+m)/(g(t*k)-g(t/k))
Bnum=6*k*(k*k-4)*t**4+(3*k**4+(16*m-27)*k**2-12)*t**3+(12*k**4+(27-16*m)*k**2-3)*t+6*k*(4*k*k-1)
assert s.factor(t*trueB.diff(t)*256*k*t*t*(k*k-1)-3*Bnum)==0
print('replacement monotonicity identity')
b=R(1783,10000)
cr=lambda v:R(3,16)/(v*(1-v))
cp=lambda v:cr(v)*(2*v-1)/(v*(1-v))
for p in [R(0),R(1,2)]:
    v=R(1,2)-b
    d=cr(b)+4*cr(v)+(p-b)*(cp(b)-4*cp(v))
    print('Jensen tangent at',p,'value',d,float(d))
    assert d>R(471,100)
for pm in [1,-1]:
    v=s.exp(pm*q)
    gp=pm*4*(v-1)/(1+3*v)
    h=pm*(27*v+6-1/v)/64
    r=27*(v-1)**2+(1-1/v)**2
    assert s.simplify(h.diff(q)*gp**2/gp.diff(q)-r/64)==0
    assert s.simplify(gp.diff(q) - (1-pm*gp/2-s.Rational(3,16)*gp**2))==0
    assert s.simplify(rho(3*v)-1-gp*h)==0
print('coefficient identities')
rng=np.random.default_rng(3448)
n=2000
x=rng.uniform(.3,1.8,n)
y=rng.uniform(.3,1.2,n)
T=rng.uniform(.25,.999,n)*np.minimum(val(x,1)[0],val(y,-1)[0])
alpha,beta,phi,xx,tt,det,xt=sample(x,y,T,n=120)
i=(alpha+beta<.29)
assert np.all(alpha>0) and np.all(beta>0)
assert np.all(tt[i]>0) and np.all(det[i]>0)
print('tested',n,'including',sum(i),'small price pairs, min determinant',min(det[i]))
def checkfun(x,y,T,a,b):
    t,w=roots_legendre(160)
    out=0.
    for X,par,pm in [(x,a,1),(y,b,-1)]:
        z=inv(val(X,pm)[0][:,None]-T[:,None]*(1-(1+t)**2/4),pm)
        _,g,_,h,*_=val(z,pm)
        out+=(h+par[:,None]/g)@(w/2)
    return out
# Test the stationary equations and the Hessian along a random direction.
dx=rng.uniform(-1,1,n)
dt=rng.uniform(-1,1,n)
h=1.e-4*np.minimum(val(x,1)[0]-T,val(y,-1)[0]-T)
f0=checkfun(x,y,T,alpha,beta)
f1=checkfun(x+h*dx,y-h*dx,T+h*dt,alpha,beta)
f2=checkfun(x-h*dx,y+h*dx,T-h*dt,alpha,beta)
err=np.max(abs(f1-f2))
sec=h*h*(xx*dx**2+2*xt*dx*dt+tt*dt**2)
err2=np.max(abs(f1+f2-2*f0-sec))
print('first,second difference errors',err,err2)
assert err<1.e-9 and err2<1.e-10
print('PASS',datetime.datetime.now(datetime.timezone.utc).isoformat())
