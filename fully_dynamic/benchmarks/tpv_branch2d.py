#!/usr/bin/env python3
"""SCEC TPV14-2D / TPV15-2D (30 degree branch, whole plane, slip weakening): fd_dynamic branch against the public series of other codes (fetched with
fully_dynamic/papers/scec_get.py, not in git). Per station: slip at 4, 6, 8 s, arrival (slip rate first above 1 mm/s), normal stress at 8 s, rms of the slip rate over 0 to 8 s.
FaultMod's main result has 25 m elements and a gap of 25 m at the junction, SeisSol's (pelties) a gap of 100 m or none: compare like with like.
usage: tpv_branch2d.py 14|15 data_dir reference_code run_prefix ..."""
import sys,os,glob,re,numpy as np
case,dd,ref=sys.argv[1:4]; runs=sys.argv[4:]; ST=['fault-020','fault020','fault050','fault090','branch020','branch050','branch090']
def rows(fn):
    o=[]
    for l in open(fn):
        try: v=[float(x) for x in l.split()]
        except ValueError: continue
        if len(v)>=8: o.append(v[:8])
    return np.array(o)
def scec(c):
    r={}
    for s in ST:
        n=s.replace('fault','faultst').replace('branch','branchst'); f=glob.glob('%s/tpv%s-2d_%s_%sdp075.dat'%(dd,case,c,n))
        if f: a=rows(f[0]); r[s]=dict(t=a[:,0],d=np.abs(a[:,1]),v=np.abs(a[:,2]),sig=-a[:,7])
    return r
def ours(p):
    a=np.loadtxt(p+'_scec.dat'); return {s:dict(t=a[:,0],d=a[:,1+4*k],v=a[:,2+4*k],sig=a[:,4+4*k]/1e6) for k,s in enumerate(ST)}
def q(x):
    at=lambda k,t:np.interp(t,x['t'],x[k]); i=np.flatnonzero(x['v']>1e-3)
    return np.array([at('d',4),at('d',6),at('d',8),x['t'][i[0]] if len(i) else np.nan,at('sig',8)])
codes=sorted({re.match(r'tpv\d+-2d_(.*)_(fault|branch)st',os.path.basename(f)).group(1) for f in glob.glob(dd+'/*st*dp075.dat') if 'body' not in f})
D={c:scec(c) for c in codes}; tg=np.arange(0,8,.01)
print('TPV%s-2D: slip 4 s, 6 s, 8 s [m]; arrival [s]; sigma at 8 s [MPa]; rms difference of V from %s [percent]'%(case,ref))
A=[(c,D[c]) for c in codes]+[(os.path.basename(p),ours(p)) for p in runs]
for s in ST:
    print(s)
    for n,X in A:
        if s not in X: continue
        vr=np.interp(tg,D[ref][s]['t'],D[ref][s]['v']); e=np.interp(tg,X[s]['t'],X[s]['v'])-vr
        print('  %-22s'%n+' '.join('%8.3f'%v for v in q(X[s]))+'   %6.1f'%(100*(e@e/max(vr@vr,1e-9))**.5))
