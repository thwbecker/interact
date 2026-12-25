"""Silver and Ciardo (2026), critical length of a rate-weakening patch near the free surface, with rsf_solve in QD: 30 degree fault, patch only, loaded at V0 by back slip, state 1.5 Dc/V0 at the start (theirs),
h/Lb = 0.1, a/b = 0.9, f 0.6, 100 MPa: below Lc/Lb = 3.62 (reverse) the perturbation decays, above it grows. The normal fault has another threshold (4.36 from our matrices, patch_stability.py). usage (repository root): patch_stability_qd.py outdir [rsf_solve]"""
import numpy as np,os,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','subduction2d'))
from plot_cascadia_cycles import read_series
mu,nu,sig,b,a,f0,V0,Dc=3e10,.25,100e6,.01,.009,.6,1e-9,1e-3; cs=3000.; Lb=mu/(1-nu)*Dc/(b*sig); B=os.path.abspath(sys.argv[2] if len(sys.argv)>2 else 'bin/rsf_solve')
def go(j):
    sgn,r,n,coup=j; L=r*Lb; h=.1*Lb; dz=2*L/n; o='%s_%.2f_n%d_c%d'%('thrust' if sgn>0 else 'normal',r,n,coup); os.makedirs(o,exist_ok=True); p=np.radians(30); s=np.array([np.cos(p),-np.sin(p)])
    x=(np.arange(n)+.5)*dz; tau0=f0*sig+mu/(2*cs)*V0; psi=f0+b*np.log(1.5)      # v0 = V0
    # slip rate from the shear stress tau0 and the perturbed state, with radiation damping
    v=V0
    for _ in range(100): v-=(sig*a*np.arcsinh(v/(2*V0)*np.exp(psi/a))+mu/(2*cs)*v-tau0)/(sig*a/v+mu/(2*cs))
    open(o+'/geom.in','w').write(''.join('%r %r 0 120.0 90 %r 0 0\n'%(float(q*s[0]),float(-h+q*s[1]),dz/2) for q in x))
    np.savetxt(o+'/ab.in',np.tile([a,b],(n,1)),fmt='%.6f'); np.savetxt(o+'/ic.in',np.tile([sgn*tau0,sgn*v],(n,1)),fmt='%.12e'); np.savetxt(o+'/vpl.in',np.full(n,sgn*V0),fmt='%.6e')
    c=[B]+('-geom_file geom.in -rsf_file ab.in -rsf_ic_file ic.in -rsf_vpl_file vpl.in -dc %g -sigma_init %g -v0 %g -f0 %g -shear_modulus %g -s_wave_speed %g -rtol 1e-9 -stop_time_yr 25 -dt_monitor_yr 1 -rsf_series_file s.bin -rsf_series_dt_yr 0.01 -calc_sigma_dot %d'%(Dc,sig,V0,f0,mu,cs,coup)).split()
    subprocess.run(c,cwd=o,stdout=open(o+'/log','w'),stderr=subprocess.STDOUT,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    t,f=read_series(o+'/s.bin'); t=np.asarray(t); m=np.array(f[0]).max(1)-np.log10(V0); e=[np.abs(m[(t>q)&(t<=q+5)]).max() for q in (0.5,5,10,15,20) if ((t>q)&(t<=q+5)).any()]
    return o,len(t),e
if __name__=='__main__':
    os.makedirs(sys.argv[1],exist_ok=True); os.chdir(sys.argv[1])
    J=[(1,r,200,1) for r in (3.4,3.5,3.6,3.7,3.8)]+[(-1,r,200,1) for r in (4.2,4.3,4.4,4.5)]+[(1,r,200,0) for r in (3.8,3.9,4.0,4.1)]
    with ThreadPoolExecutor(5) as p:
        for o,n,e in p.map(go,J): print('%-22s records %d, largest |log10 V/V0| in 5-yr windows: %s -> %s'%(o,n,' '.join('%.4f'%q for q in e),'grows' if e[-1]>e[1] else 'decays'),flush=True)
