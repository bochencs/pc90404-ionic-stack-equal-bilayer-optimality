import numpy as np
from scipy.special import roots_legendre
def val(x,pm):
    y=pm*x
    t=np.exp(y)
    g=pm*4*np.expm1(y)/(1+3*t)
    G=16/3*np.log1p(.75*np.expm1(y))-4*y
    gp=16*t/(1+3*t)**2
    gpp=pm*(1-6*t/(1+3*t))*gp
    b=1 if pm==1 else 4
    H=pm*b*(27*t+6-1/t)/64
    Hp=b*(27*t+1/t)/64
    Hpp=pm*b*(27*t-1/t)/64
    return G,g,gp,H,Hp,Hpp,gpp
def inv(E,pm):
    x=np.sqrt(2*E)+pm*E/6
    for _ in range(7):
        G,g,*_=val(x,pm)
        x-=(G-E)/g
    return x
def sample(x,y,T,n=96):
    t,w=roots_legendre(n)
    K=1-((1+t)/2)**2
    w=w/2
    def deriv(x,pm):
        G,g,gp,*_=val(x,pm)
        z=inv(G[:,None]-K*T[:,None],pm)
        _,b,bp,H,Hp,Hpp,bpp=val(z,pm)
        u=np.array([H,1/b])
        u1=np.array([Hp/b,-bp/b**3])
        u2=np.array([(Hpp*b-Hp*bp)/b**3,(3*bp**2-b*bpp)/b**5])
        return np.array([u@w,pm*g*(u1@w),-u1@(K*w),(g*g)*(u2@w)+gp*(u1@w),-pm*g*(u2@(K*w)),u2@(K*K*w)])
    a=deriv(x,1);b=deriv(y,-1)
    r=a[:,0]+b[:,0]
    D=a[1,1]*b[2,1]-a[2,1]*b[1,1]
    alpha=(r[2]*b[1,1]-r[1]*b[2,1])/D
    beta=(r[1]*a[2,1]-r[2]*a[1,1])/D
    c=r+alpha*a[:,1]+beta*b[:,1]
    return alpha,beta,c[0],c[3],c[5],c[3]*c[5]-c[4]**2,c[4]
if __name__=='__main__':
    rng=np.random.default_rng(815)
    for j in range(10):
        e=rng.uniform(2*np.log(2),3.065,size=5000)
        x=rng.uniform(.001,.999,size=len(e))*e
        y=e-x
        T=np.minimum(val(x,1)[0],val(y,-1)[0])*(1-rng.uniform(.02,1,size=len(e))**3)
        r=sample(x,y,T)
        k=(r[0]>=0)&(r[1]>=0)
        print(sum(k),*[v[k].min() for v in r[:6]],flush=True)
        if min(r[5][k])<0:
            i=np.argmin(np.where(k,r[5],np.inf))
            print(x[i],y[i],T[i],*[v[i] for v in r])
