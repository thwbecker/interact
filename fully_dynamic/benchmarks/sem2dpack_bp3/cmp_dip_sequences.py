#!/usr/bin/env python3
"""sequences of BP3 events, sem2dpack and ours: onset (max V 1e-3 m/s above 39 km), mean slip 0 to 15 km of the event, by one definition (slip from the record before onset to 0.01 yr after). usage: cmp_dip_sequences.py dip dir ... (sem2dpack: Flt05_sem2d.dat; ours: fd/rsf_series.bin)"""
import sys,os,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','subduction2d'))
from plot_cascadia_cycles import read_series
YR=3.15576e7; dip=float(sys.argv[1]); G=np.linspace(50,14950,300)
for r in sys.argv[2:]:
    if os.path.exists(r+'/fd/rsf_series.bin'):
        g=np.loadtxt(r+'/geom.in'); x=np.hypot(g[:,0],g[:,1]); t,f=read_series(r+'/fd/rsf_series.bin'); t=np.array(t); m=10**np.array([np.array(q)[x<39e3].max() for q in f[0]]); S=lambda i:np.abs(np.interp(G,x,np.array(f[3][i],float))); ev=[float(l.split()[1]) for l in open(r+'/fd/rsf_events.dat') if l[0]!='#' and l.split()[2]=='1']; T=[q for k,q in enumerate(ev) if k==0 or q-ev[k-1]>.1]
    else:
        L=open(r+'/Flt05_sem2d.hdr').read().split('\n'); nx,nd=map(int,L[1].split()[:2]); c=np.loadtxt(r+'/Flt05_sem2d.hdr',skiprows=4); x=np.abs(c[:,1])/np.sin(np.radians(dip)); o=np.argsort(x)
        w=np.memmap(r+'/Flt05_sem2d.dat',dtype=np.float32,mode='r'); n=len(w)//((nx+2)*nd); w=w[:n*nd*(nx+2)].reshape(n,nd,nx+2); t=np.array([float(l.split()[2]) for l in open(r+'/Flt05_time_sem2d.tab') if len(l.split())>2])[:n]/YR; m=np.abs(np.array(w[:len(t),1,1:-1]))[:,x<39e3].max(1); T=None; S=lambda i:np.abs(np.interp(G,x[o],np.array(w[i,0,1:-1],float)[o]))
    on=[]
    for i in np.where((m[1:]>=1e-3)&(m[:-1]<1e-3))[0]+1:
        if not on or t[i]-t[on[-1]]>.1: on.append(i)
    if T: on=[min(np.searchsorted(t,q),len(t)-1) for q in T]
    e=[]
    for i in on:
        j=min(np.searchsorted(t,t[i]+.01),len(t)-1); d=np.abs(S(j)-S(i-1)); e.append((T[len(e)] if T else t[i],d.mean(),d[:10].mean()))
    print('%-62s'%r[-62:],'; '.join('%.2f %.2f m%s'%(a,b,'' if s>.1 else ' (buried)') for a,b,s in e),'| intervals',' '.join('%.1f'%(e[k+1][0]-e[k][0]) for k in range(len(e)-1)))
