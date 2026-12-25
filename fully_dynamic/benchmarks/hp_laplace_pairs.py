# random pairs of elements of a 2-D section for bin/test_fd_hplap stdin (src/testing/rsf_solve): half on different faults, a third within 10 km. usage: hp_laplace_pairs.py geom.in npairs seed | bin/test_fd_hplap stdin
import sys,numpy as np
g=np.loadtxt(sys.argv[1]); n=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); x,z,st,l,gr=g[:,0],-g[:,1],g[:,3],g[:,5],g[:,7].astype(int)
c=0
while c<n:
    i,j=rng.integers(len(x),size=2)
    if c%2==0 and gr[i]==gr[j]: continue
    if c%3==0 and np.hypot(x[i]-x[j],z[i]-z[j])>10e3: continue
    X=abs(x[i]-x[j])/(z[i]+z[j])
    if X>40: continue
    ph=np.radians(90-st[j]); pr=np.radians(90-st[i])
    print(i,j,gr[i],gr[j],x[i],z[i],x[j],z[j],np.cos(ph),-np.sin(ph),l[j],np.cos(pr),-np.sin(pr)); c+=1
