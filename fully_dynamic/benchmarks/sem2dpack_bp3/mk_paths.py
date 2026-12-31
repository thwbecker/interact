#!/usr/bin/env python3
"""one rupture from an imposed start state in rsf_solve and sem2dpack, for paths without an independent check (2026-12-27): slip60 (slip law, 60 degrees thrust), aging60 (the same with the aging law, control),
floor30 (aging law, 30 degrees thrust, low normal stress at the top that the rupture takes to the floor of 1 MPa), free30 (the same with a floor of 1 kPa),
clamp30 (12 MPa over the top 2.1 km and the floor also at 12 MPa: every decrease there is held), open30 (the same stress, floor 1 kPa). aging10, aging05, slip10 ..: the same at the dip given by the last two digits, 50 MPa, floor 1 MPa in both codes.
usage: mk_paths.py case our:ds_m ... sem:h0_km[:across[:courant[:kv[:Wy_km]]]] ...   (across as in mk_bp3_dip_2s.py; courant and kv: Kelvin-Voigt factor, replace its values)"""
import sys,os,re,subprocess,numpy as np
c=sys.argv[1]; dip=float(c[-2:]); p=np.radians(dip); sd=np.sin(p); law=2 if 'slip' in c else 1; Dc=.010 if dip==60 else .008; low=dip==30; floor=1e3 if ('free' in c or 'open' in c) else (12e6 if 'clamp' in c else 1e6); flat=12e6 if ('clamp' in c or 'open' in c) else 0.
af=lambda x:np.where(x<15e3,.010,np.minimum(.025,.010+.015*(x-15e3)/3e3)); sf=lambda x:np.minimum(np.maximum(1.5e6+5e3*x,flat),50e6) if low else 50e6+0*x
fr=lambda x:np.where(x<15e3,.61,np.maximum(.61-(.61-.5309)*(x-15e3)/3e3,.5309)); c0=11e3 if low else 10e3
lv=lambda x:np.interp(abs(x-c0),[0,1.75e3,2.25e3],[np.log10(2e-3),np.log10(2e-3),-9.]); G='/home/twb/progs/src/interact/fully_dynamic/benchmarks/sem2dpack_bp3/mk_bp3_dip_2s.py'
os.makedirs(c,exist_ok=True); xt=np.arange(0,40001,25.)
def dist(fn,y): z=np.r_[-1e7,-xt[::-1]*sd,1e3]; w=np.r_[y[-1],y[::-1],y[0]]; open(fn,'w').write(''.join('%.6f %.10e\n'%q for q in zip(z,w)))
for s in sys.argv[2:]:
    k,h=s.split(':')[:2]; o=(s.split(':')[2:]+['']*4)[:4]; d='%s/%s_%s'%(c,k,h)+''.join('_%s%s'%q for q in zip(('ac','c','kv','W'),o) if q[1])
    if k=='our':
        ds=float(h); n=int(round(40e3/ds)); x=(np.arange(n)+.5)*ds; xf=(np.arange(n*32)+.5)*ds/32; I=lambda y:y.reshape(n,32).mean(1); os.makedirs(d,exist_ok=True)
        open(d+'/geom.in','w').write(''.join('%r %r 0 %.1f 90 %r 0 0\n'%(float(z*np.cos(p)),float(-z*np.sin(p)),90+dip,ds/2) for z in x)); np.savetxt(d+'/rsf_ab.in',np.c_[af(x),np.full(n,.015)],fmt='%.8f')
        np.savetxt(d+'/rsf_ic.in',np.c_[I(fr(xf)*sf(xf)),10**I(lv(xf))],fmt='%.12e'); np.savetxt(d+'/rsf_sigma.in',I(sf(xf)),fmt='%.12e'); np.savetxt(d+'/rsf_vpl.in',np.full(n,1e-9),fmt='%.6e')
        st=[0,int(500/ds),int(1e3/ds),int(2e3/ds)]+[int(q*1e3/ds) for q in (3,4,5,6,8,10,11,12,13,14,15,17)]
        open(d+'/cmd','w').write('-geom_file geom.in -rsf_file rsf_ab.in -rsf_ic_file rsf_ic.in -rsf_sigma_file rsf_sigma.in -rsf_vpl_file rsf_vpl.in -dc %g -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 3e-6 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -calc_sigma_dot 1 -fd_mode 1 -state_law %d -sigma_floor %g -rsf_catalog 1 -fd_stations %s'%(Dc,law,floor,','.join(map(str,st))))
    else:
        subprocess.check_call([sys.executable,G,d,'%g'%dip,h,'1','1','400','400','1.15','20' if dip>=20 else '10',o[2] or '0.2','0.005','0.3',o[3] or '15',o[0] or '0']); dist(d+'/tau.txt',fr(xt)*sf(xt)); dist(d+'/sig.txt',-sf(xt)); dist(d+'/v.txt',10**lv(xt)); q=open(d+'/Par.inp').read()
        q,n=re.subn(r"Tn=-50d6, Tt=-?26.546122d6, V=-?1.0d-9, vlockH='LINEAR',","TnH='LINEAR', TtH='LINEAR', VH='LINEAR', vlockH='LINEAR',",q); assert n==1; i=q.index('&DIST_LINEAR',q.index("vlockH='LINEAR'")); q=q[:i]+''.join("&DIST_LINEAR file='%s', dim=2 /\n"%w for w in ('sig.txt','tau.txt','v.txt'))+q[i:]
        for a,b in ((r'TotalTime=\S+,','TotalTime=6.0d+01,'),(r'Dc=\S+?,','Dc=%gd0,'%Dc),(r'RSF kind=2','RSF kind=%d'%(law+1)),(r'NOR kind=2, T=\S+','NOR kind=2, T=0.005d0'+(', Smin=%.1fd0'%floor if low or dip<20 else ''))): q,n=re.subn(a,b,q); assert n==1,(a,n)
        if o[1]: q,n=re.subn(r'Courant=[^,]+,','Courant=%sd0,'%o[1],q); assert n==1
        open(d+'/Par.inp','w').write(q)
