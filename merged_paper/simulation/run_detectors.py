"""Delays of the scan (shape known; 12 shapes), trend scan, two-block scan and an untuned adaptive chart (Table II).
Needs ./detectors and noise_runs/ (see run_all.sh). Output: detectors_results.json"""
import numpy as np, subprocess as sp, json
from concurrent.futures import ThreadPoolExecutor as P
n=np.loadtxt("noise_runs/null_const.txt"); med=np.median(n,0); qs=["1.1","1.25","1.5","2","4","10"]
th={q:[float(np.median(np.loadtxt(f"noise_runs/o{q}.txt")))]+med.tolist() for q in qs}
run=lambda a: sp.run(["./detectors"]+[str(x) for x in a],capture_output=True,text=True).stdout
with P(2) as ex: out=list(ex.map(lambda q: run(["delay",4000,101,q]+th[q]),qs))
def fac(q):
    r=q;m=r-1;re=r-np.sqrt(r);lam=np.linspace(1,3,200001);p=lam-1
    s=(m*(lam/4-1/6)-p**2*(lam/4-p/6))*np.sqrt(12)/lam**1.5/(re/np.sqrt(3))
    # two-block: v=+1 on (L), -1 on last L ; block length 2L=lam*i, f tent
    b=[]
    for l in np.linspace(.6,3,481):
        L=l; u=np.linspace(-2*L+1,1,8001); f=np.where(u<0,u,-m*u); v=np.where(u<1-L,1.,-1.); b.append((f*v).mean()*2*L/np.sqrt(2*L))
    return (s.max()**(-2/3),(max(b)/(re/np.sqrt(3)))**(-2/3))
res={}
for q,o in zip(qs,out):
    v=list(map(float,o.split())); d=np.array(v[2:]).reshape(5,3); res[q]=dict(w=v[1],thr=th[q],delay=d[:,0].tolist(),se=d[:,1].tolist(),cens=d[:,2].tolist(),factor_trend=fac(float(q))[0],factor_block=fac(float(q))[1])
    print(q,"w=%.4f"%v[1],"thr",np.round(th[q],2),"delay",d[:,0].round(1),"se",d[:,1].round(2).max(),"cens",d[:,2],"ratio to oracle",(d[:,0]/d[0,0]).round(3),"theory trend/block",np.round(fac(float(q)),3))
json.dump(res,open("detectors_results.json","w"),indent=1)
