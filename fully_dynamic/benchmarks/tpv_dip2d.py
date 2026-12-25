#!/usr/bin/env python3
"""SCEC TPV210-2D and TPV12-2D (60 degree normal fault to the surface, normal stress evolving, slip weakening with cohesion): fd_dynamic fsrup -fd_fsrup_case
against the public series of other codes (scecdata.usc.edu/cvws; fetched with fully_dynamic/papers/scec_get.py, not in git).
Per station: slip at 3, 5, 8 s, arrival (slip rate first above 1 mm/s; the benchmark's definition), normal and shear stress at 5 s, rms of the slip rate
over 0 to 8 s relative to the rms of the reference. Printed: the reference, then the difference of every other run from it.
usage: tpv_dip2d.py tpv210|tpv12 data_dir reference_code run_prefix ...   e.g. tpv_dip2d.py tpv210 .../cvws_tpv210-2d dunham3.5 out/tpv210_h100 out/tpv210_h50"""
import sys,os,glob,re,numpy as np
case,dd,ref=sys.argv[1:4]; runs=sys.argv[4:]; ST=[0,1500,3000,4500,7500,12000]
def rows(fn):
    o=[]
    for l in open(fn):
        try: v=[float(x) for x in l.split()]
        except ValueError: continue
        if len(v)>=8: o.append(v[:8])
    a=np.array(o); return a[1:] if 'andrews' in fn else a
def scec(code):
    r={}
    for s in ST:
        f=glob.glob('%s/%s-2d_%s_faultst000dp%03d.dat'%(dd,case,code,s//100))
        if f:
            a=rows(f[0]); r[s]=dict(t=a[:,0],d=np.abs(a[:,4]),v=np.abs(a[:,5]),tau=np.abs(a[:,6]),sig=-a[:,7]) if np.abs(a[:,4]).max()>np.abs(a[:,1]).max() else dict(t=a[:,0],d=np.abs(a[:,1]),v=np.abs(a[:,2]),tau=np.abs(a[:,3]),sig=-a[:,7])
    return r
def ours(p):
    a=np.loadtxt(p+'_scec.dat'); return {s:dict(t=a[:,0],d=a[:,1+4*k],v=a[:,2+4*k],tau=a[:,3+4*k]/1e6,sig=a[:,4+4*k]/1e6) for k,s in enumerate(ST)}
def q(x):
    at=lambda k,t:np.interp(t,x['t'],x[k]); i=np.flatnonzero(x['v']>1e-3)
    return np.array([at('d',3),at('d',5),at('d',8),x['t'][i[0]] if len(i) else np.nan,at('sig',5),at('tau',5),x['v'].max()])
codes=sorted({re.match(r'%s-2d_(.*)_faultst'%case,os.path.basename(f)).group(1) for f in glob.glob(dd+'/*faultst*')})
D={c:scec(c) for c in codes}; R=D[ref]; tg=np.arange(0,8,.01)
print('%s, reference %s: slip 3 s, 5 s, 8 s [m]; arrival [s]; sigma, tau at 5 s [MPa]; peak V [m/s]'%(case,ref))
for s in ST: print('  %5d m  '%s+' '.join('%8.3f'%v for v in q(R[s])))
print('difference from it: slip in percent, arrival in s, stresses in MPa, peak V in percent, rms of V in percent')
for n,X in [(c,D[c]) for c in codes if c!=ref]+[(os.path.basename(p),ours(p)) for p in runs]:
    print(n)
    for s in ST:
        if s not in X: continue
        a,b=q(X[s]),q(R[s]); d=a-b; d[[0,1,2,6]]*=100/b[[0,1,2,6]]; vr=np.interp(tg,R[s]['t'],R[s]['v']); e=np.interp(tg,X[s]['t'],X[s]['v'])-vr
        print('  %5d m  '%s+' '.join('%+8.2f'%v for v in d)+'   %6.1f'%(100*(e@e/(vr@vr))**.5))
