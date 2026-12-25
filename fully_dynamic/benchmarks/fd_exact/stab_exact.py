"""Exact linear response for stab.c. With slip D, state change phi = d ln(theta), s = V0/L (Rice et al., 2001, their linearised friction law, aging or slip law alike):
stress -(mu/2)|k| G D from elastodynamics = sigma (a p D/V0 + b phi) from friction, (p + s) phi = eps - p D/L; the slip rate p D is inverted by FFT on Re p = c right of all roots.
G(P), P = p/(|k| cs): sqrt(1 + P^2) antiplane, F of Rice et al. (section 3.3) in-plane."""
import numpy as np
def G(P, mode, kap):
    if mode == 3: return np.sqrt(1 + P*P)
    q = -P*P; s1 = np.sqrt(1 + P*P)
    return (4*s1*np.sqrt(1 + P*P*kap*kap) - (2 - q)**2)/(q*s1)
def response(t, mode, V0, lam, a=0.010, b=0.015, mu=3e10, cs=3300., cp=3300.*3**.5, sig=50e6, L=0.008):
    k = 2*np.pi/lam; s = V0/L; t = np.asarray(t, float); T = 2*t.max(); eta = mu/(2*cs)
    U = lambda p: p/V0*(-sig*b/(p + s))/(.5*mu*k*G(p/(k*cs), mode, cs/cp) + sig*a*p/V0 - sig*b*p/(L*(p + s)))
    v0 = -sig*b/(sig*a/V0 + eta)/V0; g = 5*s                       # the jump at t = 0, taken out as v0 exp(-g t)
    c = 18/T + (b - a)*sig*s/(a*sig + eta*V0); N = 2**21           # above the growth rate of k = 0, the largest
    p = c + 2j*np.pi*np.arange(N)/T; H = U(p) - v0/(p + g); H[0] *= .5
    y = np.exp(c*np.arange(N)*T/N)*2*(np.fft.ifft(H)*N).real/T
    return np.interp(t, np.arange(N)*T/N, y) + v0*np.exp(-g*t)
