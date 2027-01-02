#!/usr/bin/env python3
"""Waves in the rock around the faults during one dynamic event of rsf_solve: a 2-D plane-strain finite-difference
simulation driven by the slip rates on the faults that the run saved (-fd_snapshot_dt, fd_phase_<n>_snap.bin).

The slip is prescribed, so this does not redo the friction; it shows the radiation of the event, with the free surface at
depth zero. Method: velocity and stress on a staggered grid, second order in time and fourth in space (Virieux 1986; Levander
1988), free surface by mirrored stresses, slip as moment density on the grid, damping zones at the other three sides.
Resolved are waves longer than about 6 grid cells. Statics at large distance are disturbed by the damping zones.

usage: wavefield_2d.py casedir/run phase out.npz [--h 250] [--duration 200] [--every 1.0] [--box xmin xmax depth, km]
The simulation starts 5 s before the slip rate first reaches 0.1 m/s; the slow slip before that is left out.
  casedir/geom holds geom_*.in and rsf_ic.in; out.npz: x, z [km], t [s since the switch], vx, vz [m/s] (frames, every 2nd point), surface displacement
usage for the check against the exact static solution (edge dislocations in a half space): wavefield_2d.py --check"""
import argparse
import glob
import os
import sys
import numpy as np
from numba import njit, prange

MU, CS, NU = 3.0e10, 3464.0, 0.25          # as in docs/cascadia_2d_qd_fd.md: shear modulus [Pa], S velocity [m/s], Poisson's ratio


def read_snapshots(fn):
    """time since the switch [s], and slip rate [m/s], shear stress, normal stress [MPa], slip [m] as (record, element) arrays"""
    magic, n, nf = np.fromfile(fn, np.int32, 3)
    if magic != 0x46445331:
        sys.exit(fn + ": not a snapshot file of rsf_solve -fd_snapshot_dt")
    r = np.fromfile(fn, dtype=[("t", "<f8"), ("f", "<f4", (nf, n))], offset=12)
    return (r["t"],) + tuple(r["f"][:, k] for k in range(nf))


def read_faults(gdir):
    """element centres x, depth z (down) [m], half length [m], dip direction (+1: dips toward +x), dip [rad] and the sign that makes
    slip positive for thrust (splays that dip the other way have it reversed; from the sign of the initial shear stress)"""
    g = np.loadtxt(sorted(glob.glob(os.path.join(gdir, "geom_*.in")))[0])
    tau = np.loadtxt(os.path.join(gdir, "rsf_ic.in"))[:, 0]
    a = np.radians(g[:, 3])                                   # azimuth of the element in the x, y plane
    tx, tz = np.sin(a), -np.cos(a)                            # its direction, z down
    down = np.where(tz < 0, -1.0, 1.0)
    tx, tz = tx*down, tz*down                                 # now pointing down dip
    sense = np.ones(len(g))
    for k in np.unique(g[:, 7]):
        el = g[:, 7] == k
        sense[el] = np.sign(np.sum(tau[el]*g[el, 5]))
    return g[:, 0], -g[:, 1], g[:, 5], tx, tz, sense


def moment_density(tx, tz):
    """components xx, zz, xz (z down) of n_i u_j + n_j u_i for unit thrust slip: the upper side moves up dip"""
    ux, uz = -tx, -tz                                         # up dip
    nx, nz = tz, -tx                                          # normal to the element ...
    up = np.where(nz > 0, -1.0, 1.0)
    nx, nz = nx*up, nz*up                                     # ... pointing to the upper side
    return 2*nx*ux, 2*nz*uz, nx*uz + nz*ux


def spread(x, z, x0, h, nx, nz):
    """the four grid points around each position, and their weights"""
    fx, fz = (x - x0)/h, z/h
    i, k = np.floor(fx).astype(int), np.floor(fz).astype(int)
    wx, wz = fx - i, fz - k
    I = np.array([i, i+1, i, i+1])
    K = np.array([k, k, k+1, k+1])
    W = np.array([(1-wx)*(1-wz), wx*(1-wz), (1-wx)*wz, wx*wz])
    return np.clip(I, 0, nx-1), np.clip(K, 0, nz-1), W


@njit(parallel=True, fastmath=True, cache=True)
def step(vx, vz, sxx, szz, sxz, damp, c_rho, lam, mu, dth):
    """one time step without sources. Grid: sxx, szz at (i, k), vx at (i+1/2, k), vz at (i, k+1/2), sxz at (i+1/2, k+1/2);
    rows k = 2 is the surface, rows 0 and 1 above it hold mirrored stresses"""
    nx, nz = vx.shape
    a, b = 9.0/8.0, -1.0/24.0
    for i in prange(nx):                                      # free surface: szz = sxz = 0 there
        szz[i, 2] = 0.0
        szz[i, 1], szz[i, 0] = -szz[i, 3], -szz[i, 4]
        sxz[i, 1], sxz[i, 0] = -sxz[i, 2], -sxz[i, 3]
    for i in prange(2, nx-2):
        for k in range(2, nz-2):
            vx[i, k] += dth*c_rho*(a*(sxx[i+1, k] - sxx[i, k]) + b*(sxx[i+2, k] - sxx[i-1, k])
                                   + a*(sxz[i, k] - sxz[i, k-1]) + b*(sxz[i, k+1] - sxz[i, k-2]))
            vz[i, k] += dth*c_rho*(a*(sxz[i, k] - sxz[i-1, k]) + b*(sxz[i+1, k] - sxz[i-2, k])
                                   + a*(szz[i, k+1] - szz[i, k]) + b*(szz[i, k+2] - szz[i, k-1]))
            vx[i, k] *= damp[i, k]
            vz[i, k] *= damp[i, k]
    for i in prange(2, nx-2):
        for k in range(2, nz-2):
            exx = a*(vx[i, k] - vx[i-1, k]) + b*(vx[i+1, k] - vx[i-2, k])
            if k == 2:                                        # szz = 0 gives the vertical strain rate
                sxx[i, k] += dth*4*mu*(lam + mu)/(lam + 2*mu)*exx
                ezz = 0.0
            elif k == 3:                                      # second order next to the surface
                ezz = vz[i, k] - vz[i, k-1]
            else:
                ezz = a*(vz[i, k] - vz[i, k-1]) + b*(vz[i, k+1] - vz[i, k-2])
            if k > 2:
                sxx[i, k] += dth*((lam + 2*mu)*exx + lam*ezz)
                szz[i, k] += dth*((lam + 2*mu)*ezz + lam*exx)
            if k == 2:
                dxz = vx[i, k+1] - vx[i, k]
            else:
                dxz = a*(vx[i, k+1] - vx[i, k]) + b*(vx[i, k+2] - vx[i, k-1])
            sxz[i, k] += dth*mu*(dxz + a*(vz[i+1, k] - vz[i, k]) + b*(vz[i+2, k] - vz[i-1, k]))


def simulate(faults, slip_rate, tmax, h, box, every, pad=80e3, out=print):
    """slip_rate(t): slip rate of every element, thrust positive [m/s]. box: x from, x to, depth [m] of what is returned; the grid
    is larger by pad on three sides. Returns x, z, times, vx, vz frames and the displacement (x, and z up) at the surface"""
    xe, ze, half, tx, tz, sense = faults
    lam = 2*MU*NU/(1 - 2*NU)
    rho = MU/CS**2
    cp = np.sqrt((lam + 2*MU)/rho)
    dt = 0.5*h/cp
    x0 = box[0] - pad
    nx, nz = int((box[1] + pad - x0)/h) + 1, int((box[2] + pad)/h) + 3
    vx, vz, sxx, szz, sxz = (np.zeros((nx, nz), np.float32) for _ in range(5))
    d = np.zeros((nx, nz))                                    # damping grows with the square of the distance into the zone
    zone = 0.75*pad/h
    i, k = np.arange(nx)[:, None], np.arange(nz)[None, :]
    d += np.maximum(0, np.maximum(zone - i, i - (nx-1-zone)))**2 + np.maximum(0, k - (nz-1-zone))**2
    damp = np.exp(-0.04*(d/zone**2)).astype(np.float32)
    # long elements as several points, at most half a cell apart
    ns = max(1, int(np.ceil(2*half.max()/(0.5*h))))
    o = ((np.arange(ns) + 0.5)/ns*2 - 1)[:, None]
    px, pz = xe + o*half*tx, ze + o*half*tz
    el = np.tile(np.arange(len(xe)), ns)
    px, pz = px.ravel(), np.maximum(pz.ravel(), 0.0)
    mxx, mzz, mxz = (MU*m[el]*2*half[el]/ns/h**2 for m in moment_density(tx, tz))
    In, Kn, Wn = spread(px, pz, x0, h, nx, nz-2)              # normal stress points
    Is, Ks, Ws = spread(px, pz - 0.5*h, x0 + 0.5*h, h, nx, nz-2)
    Ks = np.maximum(Ks, 0)
    nt = int(np.ceil(tmax/dt))
    nev = max(1, int(round(every/dt)))
    ix = slice(int(pad/h), int((pad + box[1] - box[0])/h) + 1, 2)
    iz = slice(2, 2 + int(box[2]/h) + 1, 2)
    times, fx, fz = [], [], []
    ux, uz = np.zeros(nx), np.zeros(nx)
    for n in range(nt):
        v = slip_rate((n + 0.5)*dt)[el]*dt
        for f, I, K, W, m in ((sxx, In, Kn, Wn, mxx), (szz, In, Kn, Wn, mzz), (sxz, Is, Ks, Ws, mxz)):
            np.subtract.at(f, (I, K + 2), (W*(m*v)).astype(np.float32))
        step(vx, vz, sxx, szz, sxz, damp, 1/rho, lam, MU, dt/h)
        ux += vx[:, 2]*dt
        uz -= vz[:, 2]*dt
        if n % nev == 0:
            times.append((n + 1)*dt)
            fx.append(vx[ix, iz].copy())
            fz.append(-vz[ix, iz])
            if n % (20*nev) == 0:
                out("t %.1f s, largest particle velocity %.2f m/s" % (times[-1], max(abs(fx[-1]).max(), abs(fz[-1]).max())))
    xs = x0 + np.arange(nx)*h
    return xs[ix], np.arange(nz-2)[:len(range(*iz.indices(nz)))*2:2]*h, np.array(times), np.array(fx), np.array(fz), xs, ux, uz


def static_surface(x, x1, z1, x2, z2, slip=1.0):
    """exact surface displacement (x, up) from thrust slip on the segment from (x1, z1) down dip to (x2, z2) in a half space (edge
    dislocations at both ends; Freund and Barnett 1976, Segall 2010, ch. 3)"""
    dip = np.arctan2(z2 - z1, x2 - x1)

    def line(xd, d):
        q = (x - xd)/d
        uz = (np.sin(dip)*np.arctan(q) + (np.cos(dip) + q*np.sin(dip))/(1 + q*q))/np.pi
        ux = -(np.cos(dip)*np.arctan(q) + (np.sin(dip) - q*np.cos(dip))/(1 + q*q))/np.pi
        return ux, uz
    a, b = line(x1, z1), line(x2, z2)
    return slip*(a[0] - b[0]), slip*(a[1] - b[1])


def check():
    """buried thrust of 20 km at 20 degrees, 1 m of slip in 8 s: surface displacement after the waves have left, against the exact statics"""
    dip, n, L = np.radians(20.0), 80, 250.0
    s = (np.arange(n) + 0.5)*L
    f = (s*np.cos(dip), 5e3 + s*np.sin(dip), np.full(n, L/2), np.full(n, np.cos(dip)), np.full(n, np.sin(dip)), np.ones(n))
    r = simulate(f, lambda t: np.full(n, (1 - np.cos(2*np.pi*t/8))/8 if t < 8 else 0.0), 60.0, 250.0, (-60e3, 80e3, 40e3), 5.0, pad=150e3)
    xs, ux, uz = r[5:]
    near = (xs > -40e3) & (xs < 60e3)
    ex, ez = static_surface(xs, 0.0, 5e3, n*L*np.cos(dip), 5e3 + n*L*np.sin(dip))
    for name, a, b in (("horizontal", ux, ex), ("vertical", uz, ez)):
        c = np.sum(a[near]*b[near])/np.sum(b[near]**2)
        print("%-10s: range %.3f to %.3f m, exact %.3f to %.3f m, best factor %.3f, rms difference %.1f percent of the largest"
              % (name, a[near].min(), a[near].max(), b[near].min(), b[near].max(), c, 100*np.sqrt(np.mean((a[near] - b[near])**2))/abs(b[near]).max()))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run", nargs="?")
    p.add_argument("phase", nargs="?", type=int)
    p.add_argument("out", nargs="?")
    p.add_argument("--h", type=float, default=250.0)
    p.add_argument("--duration", type=float, default=200.0)
    p.add_argument("--every", type=float, default=1.0)
    p.add_argument("--box", type=float, nargs=3, default=(-40.0, 200.0, 80.0))
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    if a.check:
        check()
        return
    faults = read_faults(os.path.join(os.path.dirname(a.run.rstrip("/")), "geom"))
    t, v = read_snapshots(os.path.join(a.run, "fd_phase_%d_snap.bin" % a.phase))[:2]
    v = v*faults[5]
    start = max(t[np.argmax(abs(v).max(1) >= 0.1)] - 5.0, t[0])

    def slip_rate(s):
        s += start
        if s >= t[-1]:
            return np.zeros(v.shape[1])
        k = max(int(np.searchsorted(t, s)), 1)
        w = (s - t[k-1])/(t[k] - t[k-1])
        return (1 - w)*v[k-1] + w*v[k]
    x, z, tt, vx, vz, xs, ux, uz = simulate(faults, slip_rate, a.duration, a.h, [1e3*b for b in a.box], a.every)
    np.savez_compressed(a.out, x=x/1e3, z=z/1e3, t=tt + start, vx=vx, vz=vz, xs=xs/1e3, ux=ux, uz=uz)


if __name__ == "__main__":
    main()
