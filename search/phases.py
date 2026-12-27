# mailles Frank-Kasper relachees sous mDz (coordonnees internes + a,b,c), ecrit phases.txt
import numpy as np
from scipy.optimize import minimize
from mdz import A,m,c,a,B,d,b
def V(r):
    v=np.zeros_like(r);k=r<b-1e-9;v[k]=B*np.exp(d/(r[k]-b));q=r<a-1e-9;v[q]+=A*(r[q]**-m-B)*np.exp(c/(r[q]-a));return v
def E(p,n):
    L=np.abs(p[:3]);f=p[3:].reshape(n,3)
    R=[int(np.ceil(b/l))+1 for l in L]
    G=np.array([(i,j,k) for i in range(-R[0],R[0]+1) for j in range(-R[1],R[1]+1) for k in range(-R[2],R[2]+1)])
    D=(f[:,None,:]-f[None,:,:]);D-=np.round(D);r=np.sqrt((((D[:,:,None,:]+G)*L)**2).sum(-1)).ravel();r=r[r>1e-6]
    return V(np.maximum(r[r<b],.3)).sum()/2/n
def sig():
    P=[(0,0,0),(.5,.5,.5)];h=.5
    x=.3981;P+=[(x,x,0),(-x,-x,0),(-x+h,x+h,h),(x+h,-x+h,h)]
    for x,y in((.4632,.1316),(.7376,.0653)):P+=[(x,y,0),(-x,-y,0),(-y+h,x+h,h),(y+h,-x+h,h),(-x+h,y+h,h),(x+h,-y+h,h),(y,x,0),(-y,-x,0)]
    x,z=.1823,.2524
    for s in(z,-z):P+=[(x,x,s),(-x,-x,s),(-x+h,x+h,s+h),(x+h,-x+h,s+h)]
    return P,(4.25,4.25,2.2)
a15=[(0,0,0),(.5,.5,.5),(.25,0,.5),(.75,0,.5),(.5,.25,0),(.5,.75,0),(0,.5,.25),(0,.5,.75)]
fcc=[(0,0,0),(0,.5,.5),(.5,0,.5),(.5,.5,0)]
c15=[tuple(np.add(p,q)) for q in fcc for p in[(0,0,0),(.25,.25,.25),(5/8,5/8,5/8),(5/8,7/8,7/8),(7/8,5/8,7/8),(7/8,7/8,5/8)]]
s3=3**.5
def orth(P): # hexagonal -> orthorhombique (a, a*sqrt3, c)
    o=[]
    for x,y,z in P:
        X=x-y/2;Y=y/2
        o+=[(X,Y,z),(X+.5,Y+.5,z)]
    return o
z1=.062;xx=.8305
c14=[(1/3,2/3,z1),(2/3,1/3,z1+.5),(2/3,1/3,-z1),(1/3,2/3,.5-z1),(0,0,0),(0,0,.5)]+[(xx,2*xx,.25),(-2*xx,-xx,.25),(xx,-xx,.25),(-xx,-2*xx,.75),(2*xx,xx,.75),(-xx,xx,.75)]
zph=[(0,0,.25),(0,0,.75),(.5,0,0),(0,.5,0),(.5,.5,0),(1/3,2/3,.5),(2/3,1/3,.5)]
L={'A15':(a15,(2.15,)*3),'sigma':sig(),'C15':(c15,(3.0,)*3),'C14':(orth(c14),(2.1,2.1*s3,3.45)),'Z':(orth(zph),(2.15,2.15*s3,2.15))}
with open('phases.txt','w') as g:
    for k,(P,l) in L.items():
        P=np.array(P,float)%1;n=len(P)
        s=min(((E(np.r_[np.array(l)*t,P.ravel()],n),t) for t in np.linspace(.85,1.15,31)))
        p0=np.r_[np.array(l)*s[1],P.ravel()]
        r=minimize(E,p0,args=(n,),method='L-BFGS-B',options=dict(maxiter=25))
        print(k,n,'ideal',s,'relax',r.fun,r.x[:3],flush=True)
        g.write(f'{k} {n} {r.x[0]} {r.x[1]} {r.x[2]}\n');np.savetxt(g,r.x[3:].reshape(-1,3)%1,fmt='%.8f')
