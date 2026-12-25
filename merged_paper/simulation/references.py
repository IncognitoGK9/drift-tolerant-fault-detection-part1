"""References that follow the data: gated, frozen at the alarm, not gated (supplementary table). Usage: python3 references.py 2 ; python3 references.py 4"""
import sys, json; q=float(sys.argv[1]); sys.argv=sys.argv[:1]
import numpy as np
from sim_directed_scan import template, KAPPA_GRID
H,J,A=768,256,.1; G=1e4; XA=4.69; rng=np.random.default_rng(900+int(q))
F=[(j,k)+template(j,k) for k in KAPPA_GRID for j in range(1,J+1)]
def stat(x,t0):
    T=len(x);i=np.arange(T,dtype=float);S0=np.r_[0,np.cumsum(x)];S1=np.r_[0,np.cumsum(x*i)];e=np.arange(t0,T);b=np.full(T,-np.inf)
    for j,k,a,c,nv in F:
        j=int(j);a=int(a);ok=e+a>=0;ee=e[ok];lo=ee+a;hi=ee-j
        z=((S1[hi+1]-S1[lo])+(-ee+j-c)*(S0[hi+1]-S0[lo])+(1-k)*(S1[ee+1]-S1[hi+1])+((1-k)*(j-ee)-c)*(S0[ee+1]-S0[hi+1]))/nv
        b[ee]=np.maximum(b[ee],z)
    return b
XG=float(np.quantile(np.concatenate([stat(np.random.default_rng(5+s).standard_normal(6000),1200)[1200:] for s in range(6)]),.99))
w=np.sqrt(6*np.log(G)/(40**3*q*(np.sqrt(q)-1)**2));r=q*w;rho=w/2;re=r-np.sqrt(r*w);ks=(6*np.log(G)/re**2)**(1/3);n3=3*int(ks);T=H+n3+60;t=np.arange(T);a=rho*t-r*np.clip(t-H,0,None)
tau=(3*XG**2/re**2)**(1/3);N=tau*(1+1.13/XG)+4; R={}; delays=[]
for run in range(1000):
    y=a+rng.standard_normal(T);S=stat(y+rho*t,H//2);al=np.nonzero(S[H:]>XA)[0];ta=H+int(al[0]);delays.append(ta-H)
    for c in (.5,.1,.05):
        for nm in ("gated","frozen","capped"):
            m=np.zeros(T);m[0]=a[0];op=0
            for u in range(H//2): m[u+1]=m[u]+min(max(A*(y[u]-m[u]),-c),c)
            for u in range(H//2,T-1):
                o=(S[u]<=XG) if nm=="gated" else (u<ta if nm=="frozen" else True)
                op+=o and H<=u<H+n3; m[u+1]=m[u]+(min(max(A*(y[u]-m[u]),-c),c) if o else 0)
            R.setdefault((nm,c),[]).append((m[H]-m[ta],m[H]-m[H+n3],op))
out=dict(q=q,w=w,kstar=ks,xg=XG,alarm=XA,mean_delay=float(np.mean(delays)),fault3k=r*n3,Nbound=N)
print({k:round(v,3) for k,v in out.items()})
for k,v in R.items():
    v=np.array(v);se=v.std(0)/np.sqrt(len(v));out[f"{k[0]}_{k[1]}"]=dict(mean=v.mean(0).tolist(),se=se.tolist())
    print(f"{k[0]:7s} cap {k[1]:4}: at alarm {v[:,0].mean():.2f}±{se[0]:.2f}  at 3k* {v[:,1].mean():.2f}±{se[1]:.2f} ({100*v[:,1].mean()/(r*n3):.0f}%)  open {v[:,2].mean():.1f}  bound {k[1]*N:.2f}")
json.dump(out,open(f"references_{int(q)}.json","w"),indent=1)
