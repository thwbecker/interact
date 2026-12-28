#!/usr/bin/env python3
"""
bench_early.py: earthquakes in each cycle, and their mean in early and late cycles, for the cases that differ from Cattania (2019)
Fig. 2a (she drops the first 2 to 3 full ruptures, here the first quarter of the run is dropped); hex digits, 15 or more: f
"""
import sys,os,warnings,numpy as np
warnings.simplefilter("ignore"); sys.path.insert(0,os.getcwd())
import plot_antiplane as pa
def full(d):
    q=pa.params(d); on,ln,en=[],[],[]
    for r in np.loadtxt(d+"/rsf_catalog.dat",ndmin=2):
        if on and (r[1]-en[-1])*pa.YR<3600:
            ln[-1]=max(ln[-1],r[4]*q["ds"]); en[-1]=max(en[-1],r[2]); continue
        on.append(r[1]); ln.append(r[4]*q["ds"]); en.append(r[2])
    return np.where(pa.full_ruptures(q,dict(ln=np.array(ln),us=pa.surface_slip(d,q,np.array(on)))))[0]
C=[("0.02","0.15","25.2",1.00),("0.02","0.15","102",1.99),("0.02","0.3","16.67",1.0),("0.02","0.3","134.7",1.99),("0.01","0.225","83.73",3.91),
("0.01","0.525","15.47",1.0),("0.01","0.525","61.47",4.04),("0.01","0.675","14.27",1.0),("0.01","0.675","55.87",4.04)]
for b,ab,x,h in C:
    print("a/b %s X %s hers %.2f"%(ab,x,h))
    for s in ("bench_len40","bench_test/ic2","bench_test/ic3","bench_test/fine","bench_test/rtol6","bench_test/ab0.005","bench_test/ab0.015"):
        d="%s/si_aging_b%s_ab%s_X%s"%(s,b,ab,x)
        try: n=np.diff(full(d))
        except Exception: continue
        print("  %-19s fr 3-8 %.2f  3-13 %.2f  all after 3 %.2f | %s"%(s,n[2:7].mean(),n[2:12].mean(),n[2:].mean(),"".join("%x"%min(k,15) for k in n)))
