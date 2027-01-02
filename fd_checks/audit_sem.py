#!/usr/bin/env python3
"""settings that each sem2dpack run really had, read from its input, mesh and output, against its directory name. usage: audit_sem.py dir ..."""
import sys,re,os,numpy as np
base={}
for d in sys.argv[1:]:
    if not os.path.exists(d+'/Par.inp'): continue
    p='\n'.join(l.split('#')[0] for l in open(d+'/Par.inp')); n=os.path.basename(d.rstrip('/')); g=lambda r: (re.findall(r,p) or ['-'])
    f=lambda t: float(t.replace('d','e')) if t!='-' else np.nan
    C=f(g(r'Courant=([\d.d+-]+)')[0]); kv=f(g(r'MAT_KV eta=([\d.d+-]+)')[0]); T=f(g(r'BC_DYNFLT_NOR kind=2, T=([\d.d+-]+)')[0]); s=f(g(r'dtScale=([\d.d+-]+)')[0]); op=g(r'opening=\.(\w+)\.')[0]
    try:
        h=np.loadtxt(d+'/Flt05_sem2d.hdr',skiprows=4); x=np.sort(np.hypot(h[:,0],h[:,1])); el=np.median(np.diff(x[::4][:20]))
        m=[l for l in os.listdir(d) if l.endswith('.mesh2d')]; L=open(d+'/'+m[0]).read().split('\n'); ne,_,nn,_=map(int,L[1].split()); X=np.array([l.split()[1:3] for l in L[3:3+nn]],float); box=np.ptp(X[:,0]),np.ptp(X[:,1])
        a=np.loadtxt(d+'/Flt05_time_sem2d.tab',usecols=(0,1,2,3)); dt=a[(a[:,1]>0)&(a[:,1]<.1),1]; dt=dt.min() if len(dt) else np.nan; end=a[-1,2]/3.15576e7
    except Exception as e: print('%-34s not read: %s'%(n,str(e)[:60])); continue
    bad=[]
    q=re.search(r'_h([\d.]+)',n); bad+=['h0'] if q and abs(float(q[1])*1e3-el)>.02*el else []
    q=re.search(r'_c([\d.]+)',n); bad+=['Courant'] if q and abs(float(q[1])-C)>1e-9 else []
    q=re.search(r'_kv([\d.]+)',n); bad+=['eta'] if q and abs(float(q[1])-kv)>1e-9 else []
    q=re.search(r'_T([\d.]+)',n); bad+=['T'] if q and abs(float(q[1])-T)>1e-9 else []
    q=re.search(r'_s([\d.]+)',n); bad+=['dtScale'] if q and abs(float(q[1])-s)>1e-9 else []
    q=re.search(r'_L(\d+)',n); bad+=['box'] if q and min(abs(b/1e3-float(q[1])) for b in box)>.35*float(q[1]) else []
    rc='-'
    print('%-34s h0 %6.1f Courant %.4f dt %.3e eta %.2f (%.2e s) T %.3f dtScale %.2f opening %s box %.0f x %.0f km, to %.4f yr %s'%(n,el,C,dt,kv,kv*dt,T,s,op,box[0]/1e3,box[1]/1e3,end,'NAME DIFFERS: '+' '.join(bad) if bad else ''))
