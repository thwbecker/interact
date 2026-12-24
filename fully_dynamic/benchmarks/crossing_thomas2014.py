#!/usr/bin/env python3
"""Share of ruptures that cross the middle patch, Thomas et al. (2014) set-up, for several criteria: of the ruptures that break at least one weakening segment, those with
slip above 0.5 m all over the patch and at least 0, 5, 20, 36, 69 km beyond it; every rupture by itself, from 100 yr on. Their own events (Figure 9, F2) give 22 of 55 with
the first criterion, the 41 percent of their Figure 8b.
usage: crossing_thomas2014.py what ...    what: an FD run directory of rsf_solve (.../fd), an event file of sbi_thomas2014 (.ev), or fig9_f2.txt; runs of one kind are pooled"""
import sys,os,numpy as np
here=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[here,os.path.join(here,'..','subduction2d')]
from plot_thomas2014 import phase_peaks
from plot_cascadia_cycles import read_series
def prof(d):
    g=np.loadtxt(d+'/../geom.in'); x=(-g[:,1]-10e3)/1e3; t,f=read_series(d+'/rsf_series.bin'); t=np.asarray(t); o=[]
    for te,v in phase_peaks(d):
        k0=max(np.searchsorted(t,te-1e-7)-1,0); k1=min(np.searchsorted(t,te+3e-5),len(t)-1); o.append((te,x,np.asarray(f[3][k1])-np.asarray(f[3][k0])))
    return o
def spec(fn):
    o=[];h=None
    for l in open(fn):
        if l[0]=='#': h=float(l.split()[1]); p=[]; o.append((h,p))
        elif l.strip(): p.append(list(map(float,l.split())))
    return [(h,np.array(p)[:,0],np.array(p)[:,1]) for h,p in o if len(p)>200]
LIM=[('past patch 0 km',0),('5 km',5),('20 km',20),('36 km (half)',36),('69 km (whole)',69)]
def fig9(fn):
    P=np.loadtxt(fn); return [(1e4,np.arange(.5,240,1.),p) for p in P]
def count(E,smin=0.5):
    n=0;c=np.zeros(len(LIM),int);seg2=0
    for t,x,s in E:
        if t<100: continue
        L=(x>40)&(x<112.5);R=(x>127.5)&(x<200);fL=np.mean(s[L]>smin)>=.95;fR=np.mean(s[R]>smin)>=.95
        if not(fL or fR): continue
        n+=1; P=(x>112.5)&(x<127.5)
        if not np.all(s[P]>smin): continue
        # contiguous reach into the other segment, km
        def reach(up):
            y=x[R] if up else x[L][::-1]; q=s[R] if up else s[L][::-1]; b=np.flatnonzero(q<=smin); j=b[0] if len(b) else len(q); return j*(x[1]-x[0])
        r=69.5 if (fL and fR) else reach(True) if fL else reach(False)
        c+=np.array([r>max(a,.01) for _,a in LIM])
    return n,c
if __name__=='__main__':
    print('%-26s   n  '%''+' | '.join(a for a,_ in LIM)); T={}
    for d in sys.argv[1:]:
        E=spec(d) if d.endswith('.ev') else fig9(d) if d.endswith('.txt') else prof(d); n,c=count(E); k=os.path.basename(d) if d.endswith(('.ev','.txt')) else d.split('/')[-2].split('_')[1]
        a=T.setdefault(k,[0,np.zeros(len(LIM),int)]); a[0]+=n; a[1]+=c
    for k,(n,c) in T.items(): print('%-26s %4d '%(k,n),'  '.join('%3d (%2.0f%%)'%(q,100*q/max(n,1)) for q in c))
