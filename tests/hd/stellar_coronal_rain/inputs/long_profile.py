"""Hydrostatic loop with a constant field-aligned Spitzer flux on each leg."""
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

out = Path(__file__).resolve().parent
kb, mp, kappa = 1.380649e-16, 1.67262192369e-24, 1e-6
gm, radius = .43599 * 1.3271244e26, .409 * 6.957e10
half = 125e8
a = half * 2 / np.pi
center = np.sqrt(radius**2 - a**2)
cap = .90 * half
target = 4e6
low = PchipInterpolator([0,.07,.20,.38,.50,.55,.60,70],
                         np.log([3353,3100,4800,7500,10000,1e5,3e6,3e6]))

def height(s):
    return (np.sqrt(radius**2 + 2*center*a*np.sin(s/a)) - radius) / 1e8

def join_state(z):
    s = a * np.arcsin(z*1e8*(2*radius+z*1e8)/(2*center*a))
    t = np.exp(low(z))
    dz_ds = center * np.cos(s/a) / (radius + z*1e8)
    flux = kappa * t**3.5 * low.derivative()(z) * dz_ds / 1e8
    return s, t, flux

def apex_error(z):
    s,t,flux = join_state(z)
    # Linear decline of |F| over the final tenth of the leg.
    return (t**3.5 + 3.5*flux/kappa*((cap-s)+(half-cap)/2))**(1/3.5)-target

zj = brentq(apex_error,.50,.58)
sj,tj,flux = join_state(zj)

def temperature(s):
    d = np.maximum(s-cap,0)
    eff = np.maximum(s-sj-d*d/(2*(half-cap)),0)
    return np.where(s<sj, np.exp(low(height(s))), (tj**3.5+3.5*flux/kappa*eff)**(1/3.5))

sref = brentq(lambda s: temperature(s)-3e6,sj,cap)
s = np.unique(np.r_[np.linspace(0,1.3e8,6001), np.linspace(1.3e8,half,10001),sj,sref,cap])
z,t = height(s),temperature(s)
charge = PchipInterpolator(np.log([2500,5000,8000,15000,30000,1e5,3e6,5e6]),
                           [1e-4,1e-4,.03,.65,1,1.15,1.2,1.2])(np.log(t))
particles = 1.1 + charge
grav = gm / (radius + z*1e8)**2
integral = cumulative_trapezoid(1.4/particles*mp*grav/(kb*t),z*1e8,initial=0)
ref = np.searchsorted(s,sref)
p = 1.35e11*particles[ref]/charge[ref]*kb*t[ref]*np.exp(integral[ref]-integral)
nh = p/(particles*kb*t)
ne = charge*nh
rho = 1.4*mp*nh
q = np.where(s>=sj, -flux*np.minimum(1,(half-s)/(half-cap)),
             -kappa*t**3.5*low.derivative()(z)*center*np.cos(s/a)/(radius+z*1e8)/1e8)
assert np.isclose(t[-1],target) and np.isclose(ne[ref],1.35e11) and q[-1]==0
interior = (s>sj+1e7) & (s<cap-1e7)
assert np.max(abs(-kappa*t[interior]**2.5*np.gradient(t,s)[interior]/q[interior]-1))<.002
assert np.max(abs(np.gradient(np.log(p),z*1e8)[2:-2]/(-rho*grav/p)[2:-2]-1))<.002
np.savetxt(out/'long_leg.csv',np.c_[s/1e8,z,t,p,rho,ne,nh,q],delimiter=',',
           header='s_Mm,z_Mm,T_K,p_dyn_cm-2,rho_g_cm-3,ne_cm-3,nH_cm-3,F_Spitzer_formal_cgs',comments='')
