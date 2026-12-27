#!/usr/bin/env python3
"""Stand-alone check (numpy, mpmath). Usage: python3 verify.py
For each N: Newton polish in double precision, 30-digit energy, analytic Hessian
(6 zero modes, no negative mode), connectedness, comparison with public_best.tsv."""
import sys,os
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
import numpy as np,mpmath as mp
from multiprocessing import Pool
H=os.path.dirname(os.path.abspath(__file__))
D=sys.argv[1] if len(sys.argv)>1 else H+'/clusters'; T=sys.argv[2] if len(sys.argv)>2 else H+'/public_best.tsv'
A,m,c,a,B,d,b=3.0,4,.52,1.65,2.109,.55,1.94
def pot(r): # V, V', V''
    u=1/(r-b);e=B*np.exp(d*u);p=-d*u*u;v=e.copy();v1=e*p;v2=e*(p*p+2*d*u**3)
    q=r<a;s=r[q];w=1/(s-a);E=np.exp(c*w);f=A*(s**-m-B);f1=-m*A*s**(-m-1);f2=m*(m+1)*A*s**(-m-2);g=-c*w*w;g1=2*c*w**3
    v[q]+=f*E;v1[q]+=(f1+f*g)*E;v2[q]+=(f2+2*f1*g+f*(g*g+g1))*E
    return v,v1,v2
def full(x,hess=False):
    n=len(x);i,j=np.triu_indices(n,1);R=x[i]-x[j];r=np.sqrt((R*R).sum(1));k=r<b-1e-9;i,j,R,r=i[k],j[k],R[k],r[k]
    v,v1,v2=pot(r);u=R/r[:,None];g=np.zeros((n,3));np.add.at(g,i,v1[:,None]*u);np.add.at(g,j,-v1[:,None]*u)
    if not hess:return v.sum(),g
    M=np.zeros((n,n,3,3));K=(v2-v1/r)[:,None,None]*u[:,:,None]*u[:,None,:]+(v1/r)[:,None,None]*np.eye(3)
    np.add.at(M,(i,i),K);np.add.at(M,(j,j),K);np.add.at(M,(i,j),-K);np.add.at(M,(j,i),-K)
    return v.sum(),g,M.transpose(0,2,1,3).reshape(3*n,3*n)
def mpE(x):
    mp.mp.dps=30;S=mp.mpf(0);C=[mp.mpf(t) for t in('3','0.52','1.65','2.109','0.55','1.94')];A_,c_,a_,B_,d_,b_=C;X=[[mp.mpf(float(t)) for t in p] for p in x];n=len(x)
    for i in range(n):
        for j in range(i):
            if ((x[i]-x[j])**2).sum()>3.77:continue
            r=mp.sqrt(sum((X[i][k]-X[j][k])**2 for k in range(3)))
            if r<b_:S+=B_*mp.exp(d_/(r-b_))
            if r<a_:S+=A_*(r**-4-B_)*mp.exp(c_/(r-a_))
    return S
def one(n):
    x=np.loadtxt(f'{D}/{n}.txt',skiprows=1)
    if x.shape!=(n,3):return n,None
    for _ in range(4):
        E,g,M=full(x,True);x=x-(np.linalg.pinv(M,rcond=1e-9)@g.ravel()).reshape(n,3)
    E,g,M=full(x,True);w=np.linalg.eigvalsh(M);z=int((abs(w)<1e-6).sum());neg=int((w<-1e-6).sum())
    r=np.sqrt(((x[:,None]-x[None])**2).sum(-1));adj=r<1.5;s={0};q=[0]
    while q:
        for t in np.nonzero(adj[q.pop()])[0]:
            if t not in s:s.add(t);q.append(t)
    return n,(float(mpE(x)),abs(g).max(),z,neg,sorted(w[abs(w)>=1e-6])[0],len(s)==n,r[np.triu_indices(n,1)].min())
if __name__=='__main__':
    pub={int(l.split()[0]):l.split() for l in open(T)};N=sorted(int(f[:-4]) for f in os.listdir(D) if f[:-4].isdigit())
    print('N\tE\tE_public\tsource\tdiff\tgrad_max\tzero_modes\tnegative_modes\tlambda_min\tconnected\tr_min\tresult');k=0
    with Pool(4) as p:
        for n,r in p.imap(one,N):
            if r is None:print(n,'INVALID FILE');continue
            P=float(pub[n][1]);dE=r[0]-P;ok=dE<-1e-4 and r[1]<1e-10 and r[2]==6 and r[3]==0 and r[5];k+=ok
            print(f'{n}\t{r[0]:.9f}\t{P:.9f}\t{pub[n][3]}\t{dE:.6f}\t{r[1]:.1e}\t{r[2]}\t{r[3]}\t{r[4]:.3f}\t{r[5]}\t{r[6]:.3f}\t{"LOWER" if ok else "-"}')
    print('TOTAL LOWER',k,'of',len(N))
