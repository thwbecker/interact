#!/usr/bin/env python3
"""Normal-stress floor (-sigma_floor) in the dynamic phases: a 30 degree thrust to the surface with 1.5 MPa at the top, whose rupture takes the normal stress of the top elements to the floor.
Friction must use the floored stress: shear stress and slip rate have the same sign and |tau| = f sigma with sigma >= the floor. Before 2026-12-23 the solve used the unfloored stress and the
sign of V flipped from step to step (Cascadia PD07 at 250 m). Checked at the four top elements.
A second run starts with the top element at 0.5 MPa, below the floor: it must keep its strength at the switch (the floor stops a decrease, as in the QD part) and its first slip rate.
usage: test_fd_floor.py rsf_solve_binary"""
import sys,os,glob,subprocess,numpy as np
B=os.path.abspath(sys.argv[1]); h,n,dip=100.,80,np.radians(30.); mu,cs=3.2038e10,3464.; a,b,dc,f0,v0=.010,.018,.004,.6,1e-6
def run(name,sig0):
    os.makedirs(name,exist_ok=True); x=(np.arange(n)+.5)*h; sig=np.minimum(sig0+1e4*x,40e6); aa=np.where(x<6.5e3,a,np.minimum(a+.02*(x-6.5e3)/500.,.03))
    Vi=np.where(np.abs(x-4.5e3)<1.2e3,3e-3,1e-7); th=dc/3e-5; tau=sig*aa*np.arcsinh(Vi/2/v0*np.exp((f0+b*np.log(v0*th/dc))/aa))
    with open(name+'/geom.in','w') as g:
        for q in x: g.write('%r %r 0 120.0 90 %r 0 0\n'%(float(q*np.cos(dip)),float(-q*np.sin(dip)),h/2))
    np.savetxt(name+'/rsf.dat',np.c_[aa,np.full(n,b)],fmt='%.8f'); np.savetxt(name+'/ic.in',np.c_[tau,Vi],fmt='%.10e'); np.savetxt(name+'/sig.in',sig,fmt='%.10e')
    c='%s -geom_file geom.in -rsf_file rsf.dat -rsf_ic_file ic.in -rsf_sigma_file sig.in -dc %g -sigma_init 1e7 -v0 %g -f0 %g -vpl 1e-9 -shear_modulus %g -s_wave_speed %g -rtol 1e-6 -stop_time_yr 1e-6 -calc_sigma_dot 1 -track_events 1 -vel_event 1e-3 -fd_mode 1 -fd_stations 0,1,2,3'%(B,dc,v0,f0,mu,cs)
    r=subprocess.run(c.split(),cwd=name,capture_output=True,text=True); o=r.stdout+r.stderr; open(name+'/run.log','w').write(o)
    nf=bad=0; vm=0.; v1=[]
    for i in range(4):
        d=np.loadtxt(name+'/fd_phase_1_st%d.dat'%i); v,t=d[:,2],d[:,3]; m=np.abs(v)>1e-3; s=np.sign(v[m]); nf+=int((s[1:]!=s[:-1]).sum()); bad+=int((v[m]*t[m]<0).sum()); vm=max(vm,np.abs(v).max()); v1.append(abs(v[0]))
    w=[l for l in o.split('\n') if 'normal stress at the floor' in l and 'phase 1' in l]; k=int(w[0].split('up to')[1].split()[0]) if w else 0
    return k,vm,nf,bad,v1[0]
k,vm,nf,bad,_=run('floor',1.5e6); k2,vm2,nf2,bad2,v2=run('floor_below',0.45e6)
ok=k>0 and nf+nf2==0 and bad+bad2==0 and min(vm,vm2)>.1 and .5e-7<v2<2e-7
print('test_fd_floor: %s (%d, %d elements at the floor, %d sign changes of V, %d records with V against the stress; started below the floor: first V %.1e of 1e-7 m/s)'%('PASS' if ok else 'FAIL',k,k2,nf+nf2,bad+bad2,v2)); sys.exit(not ok)
