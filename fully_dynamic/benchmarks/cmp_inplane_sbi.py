#!/usr/bin/env python3
"""In-plane FD cycles, rsf_solve against the spectral code with the mode II kernel (sbi_thomas2014.c, last argument cp): the first events of the Thomas et al. set-up,
slip profile and peak slip rate one by one. usage: cmp_inplane_sbi.py rsf_run_dir/fd spectral.ev ..."""
import sys,os,re,numpy as np
here=os.path.dirname(os.path.abspath(__file__))
from crossing_thomas2014 import spec
d=sys.argv[1]; g=np.loadtxt(d+'/../geom.in'); x=np.abs(g[:,0])/1e3 if np.ptp(g[:,0])>1e3 else (-g[:,1]-10e3)/1e3
P=[]
for l in open(d+'/run.log'):
    m=re.search(r'phase (\d+): t ([\d.]+) yr, .*peak slip rate ([\d.]+)',l)
    if m: k=int(m[1]); s=np.loadtxt(d+'/fd_phase_%d_slip.dat'%k); o=np.zeros(len(x)); o[s[:,1].astype(int)]=np.abs(s[:,2]); P.append((float(m[2]),float(m[3]),o))
for f in sys.argv[2:]:
    H=[list(map(float,l[1:].split())) for l in open(f) if l[0]=='#']; E=spec(f); print(os.path.basename(f))
    for i,((t,pk,s),h,(_,xs,ss)) in enumerate(zip(P,H,E)):
        q=np.interp(xs,x,s); m=(ss>.3*ss.max()); print('  event %d: t %.3f / %.3f yr, peak V %.2f / %.2f m/s (%+.1f %%), largest slip %.3f / %.3f m (%+.1f %%), mean slip ratio %.4f, rms difference %.4f m'%(i+1,t,h[0],pk,h[2],100*(pk/h[2]-1),q.max(),ss.max(),100*(q.max()/ss.max()-1),q[m].sum()/ss[m].sum(),np.sqrt(np.mean((q-ss)[m]**2))))
