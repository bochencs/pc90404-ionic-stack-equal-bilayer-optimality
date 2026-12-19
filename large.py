"""Scalar checks at e=3.064. No claimed location of the exact transition required."""
import datetime,flint
from flint import arb as A
flint.ctx.prec=170
print(datetime.datetime.now(datetime.timezone.utc).isoformat(),flint.__version__)
def g(x):return 4*(x.exp()-1)/(1+3*x.exp())
def G(x):return A(16)/3*((1+3*x.exp())/4).log()-4*x
def H(x):return (27*x.exp()+6-(-x).exp())/64
def hp(x):return (27*x.exp()+(-x).exp())/64
def avg(x,pm):
    n=4096
    s=A(0)
    for i in range(n):
        z=pm*x*(2*i+1)/(2*n)
        s+=H(z)*(pm*g(z))/(2*G(z)).sqrt()
    return x*s/n + A(0,A(160)*8/(24*n*n))
e=A(3064)/1000
x=A('1.71875982462889',A(1)/10**13);y=e-x
def diff(t):return G(t)-G(t-e)
assert diff(x.lower())<0<diff(x.upper())
V=(2*G(x)).sqrt()
assert x>A('1.71') and x<A('1.72') and y<A('1.35') and V>A('1.4')
value=avg(x,1)-4*avg(y,-1)
print('switch',x,y,'V',V,'integral',value)
assert value>A('0.00063')
assert A(7)<A(2).exp()<A('7.4')
assert 3>A('1.35').exp()/2 and A('1.35').exp()<9
assert hp(A('1.08'))/2<A('.63')
assert 4*A(108).sqrt()/64>A('.64')
t=A('1.72')
assert (27*((t-1)*t.exp()+1)/t**2+A(1)/2)/64<A('.73')
assert 4*A(108).sqrt()/64*(1+2*g(A('1.08'))/(3*(-g(A('-1.984')))))>A('.78')
assert 2*hp(A(0))*(A(4)/3).sqrt()<A('1.02')
assert G(A('2.26'))-G(A('-.8'))>G(A('1.5'))
assert hp(A('1.5'))>A('1.8')
assert A(27)/64*((A('1.4').exp()-1)/A('1.4')+A('0.4'))>A('1.08')
assert 2*A(2).log()>A('1.386')
print('PASS',datetime.datetime.now(datetime.timezone.utc).isoformat())
