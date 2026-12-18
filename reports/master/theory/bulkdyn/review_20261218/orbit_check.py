import os, sys, glob, json, numpy as np
from multiprocessing import Pool
T="/home/baloewe/Physics/Overcharged/reports/master/theory"
sys.path.insert(0, T+"/crowd_protect/exchange")
import exchange_count as X, exchange_count2 as X2
def one(run):
    J=json.load(open(run+"/input.json")); k=J["BC"][0]["customAnch"]
    kind,Q,dist,Lw,info=X.geometry(run); t,fr=X.read_with_angle(run,Q,0.5)
    site=2*np.pi/(2*k-2); out=[]; ctl=[]
    for tr in X2.tracks(fr,9.0):
        if tr["sg"]<0: continue
        xy=np.array(tr["xy"]); a=np.c_[np.array(tr["n"],float),dist(xy),np.arctan2(xy[:,1],xy[:,0])]
        st=None
        for j in range(len(a)):
            d=a[j,1]
            if d>6: st="bulk"
            elif d<4:
                if st=="bulk":
                    w=a[(a[:,0]>=a[j,0]-20)&(a[:,0]<a[j,0])&(a[:,1]>=4)&(a[:,1]<=8)]
                    if len(w)>=3:
                        span=(w[-1,0]-w[0,0])*2; tr_=abs(np.unwrap(w[:,2])[-1]-np.unwrap(w[:,2])[0])/site
                        out.append((tr_,span))
                st="wall"
        ring=a[(a[:,1]>=4)&(a[:,1]<=8)]
        if len(ring)>20:
            w=ring[:20]
            if np.all(np.diff(w[:,0])<=3): ctl.append((abs(np.unwrap(w[:,2])[-1]-np.unwrap(w[:,2])[0])/site,(w[-1,0]-w[0,0])*2))
    return out,ctl
runs=sorted(os.path.dirname(f) for f in glob.glob("/home/baloewe/Physics/Overcharged/runs/shapes_server/circle/circle/Req1.5/k*/s01/DONE"))
with Pool(5) as p: R=p.map(one,runs)
o=np.array([x for r in R for x in r[0]]); c=np.array([x for r in R for x in r[1]])
print("entries",len(o),"median travel",np.median(o[:,0]),"median span t.u.",np.median(o[:,1]),"median rate sites/40tu",np.median(o[:,0]/np.maximum(o[:,1],2)*40))
print("ctl",len(c),"median travel",np.median(c[:,0]),"median span",np.median(c[:,1]),"rate/40",np.median(c[:,0]/np.maximum(c[:,1],2)*40))
