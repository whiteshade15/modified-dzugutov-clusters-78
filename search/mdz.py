import numpy as np
from scipy.optimize import minimize
A,m,c,a,B,d,b=3.0,4,0.52,1.65,2.109,0.55,1.94
def eg(x):
    x=np.asarray(x).reshape(-1,3);n=len(x);i,j=np.triu_indices(n,1)
    D=x[i]-x[j];r=np.sqrt((D**2).sum(1));k=r<b;i,j,D,r=i[k],j[k],D[k],r[k]
    e2=B*np.exp(d/np.minimum(r-b,-1e-12));V=e2.copy();dV=-e2*d/(r-b)**2
    q=r<a;rq=r[q];e1=np.exp(c/np.minimum(rq-a,-1e-12))
    V[q]+=A*(rq**-m-B)*e1;dV[q]+=-A*m*rq**(-m-1)*e1-A*(rq**-m-B)*e1*c/(rq-a)**2
    g=np.zeros((n,3));f=(dV/r)[:,None]*D;np.add.at(g,i,f);np.add.at(g,j,-f)
    return V.sum(),g.ravel()
def relax(x):
    for _ in range(3):
        s=minimize(eg,np.asarray(x).ravel(),jac=True,method='L-BFGS-B',options=dict(maxiter=3000,ftol=1e-16,gtol=1e-9,maxcor=20));x=s.x
    return s.fun,x.reshape(-1,3)
