# Units: L, lam, d, R and h are in micrometres; frequencies are in Hz.
d = 0.8
R = 100.0


import numpy as np
import matplotlib.pyplot as plt

c = 299792458.0
lam = 1.55
h = 0.005
M = 40


# Si3N4 refractive index: Luke et al., Opt. Lett. 40, 4823 (2015)
def n_core(L):
    return np.sqrt(1 + 3.0249*L**2/(L**2 - 0.1353406**2)
                     + 40314*L**2/(L**2 - 1239.842**2))


# SiO2 refractive index: Malitson, J. Opt. Soc. Am. 55, 1205 (1965)
def n_clad(L):
    return np.sqrt(1 + 0.6961663*L**2/(L**2 - 0.0684043**2)
                     + 0.4079426*L**2/(L**2 - 0.1162414**2)
                     + 0.8974794*L**2/(L**2 - 9.896161**2))


# First derivative (central difference)
def fp(f, x):
    return (f(x+h)-f(x-h))/(2*h)


# Second derivative (central difference)
def fpp(f, x):
    return (f(x+h)-2*f(x)+f(x-h))/h**2


# Normalized frequency of the slab waveguide
def V(L, d):
    return np.pi*d/L*np.sqrt(n_core(L)**2-n_clad(L)**2)


# Root of f between a and b by bisection
def bisect(f, a, b):
    fa=f(a)
    fb=f(b)

    if fa==0:
        return a
    if fb==0:
        return b
    if fa*fb>0:
        raise ValueError("f(a) and f(b) must have opposite signs")

    for i in range(100):
        mid=(a+b)/2
        fm=f(mid)

        if fm==0 or mid==a or mid==b:
            return mid
        elif fa*fm<0:
            b=mid
        else:
            a=mid
            fa=fm

    return (a+b)/2


# Effective index of the TE0 mode
def neff(L, d):
    v=V(L,d)

    # Characteristic equation u*tan(u) = sqrt(v^2 - u^2), without the division by cos(u)
    def f(u):
        return u*np.sin(u)-np.sqrt(v**2-u**2)*np.cos(u)

    u=bisect(f,0,min(v,np.pi/2))

    return np.sqrt(n_core(L)**2-(u*L/(np.pi*d))**2)


print("n_eff =", neff(lam,d))


# Group index and dispersion parameter D in ps/nm/km
def dispersion(L, d):

    # Effective index at fixed thickness d
    def f(x):
        return neff(x,d)

    ng=neff(L,d)-L*fp(f,L)
    D=-(L/c)*fpp(f,L)*1e12

    return ng,D


ng,D=dispersion(lam,d)

print("n_g =", ng)
print("D (ps/nm/km) =", D)


# Ring resonances: m*L = 2*pi*R*neff(L) for modes around m0
m0=round(neff(lam,d)*2*np.pi*R/lam)

mu=np.arange(-M,M+1)
wavelengths=np.zeros(len(mu))
freq=np.zeros(len(mu))

for i in mu:
    m=m0+i

    # Resonance condition for mode number m
    def f(L):
        return m*L-neff(L,d)*2*np.pi*R

    wavelengths[i+M]=bisect(f,1.2,2.1)
    freq[i+M]=c/(wavelengths[i+M]*1e-6)

FSR=(freq[M+1]-freq[M-1])/2

lambda0=wavelengths[M]
ng0,D0=dispersion(lambda0,d)
FSR_ng=c/(ng0*2*np.pi*R*1e-6)

print("m0 =", m0)
print("FSR (GHz) =", FSR/1e9)
print("FSR from n_g (GHz) =", FSR_ng/1e9)


f0=freq[M]

# D2/2pi from two methods: resonance frequencies and beta2
D2=(freq[M+10]+freq[M-10]-2*f0)/100

D_SI=D0*1e-6
lambda_SI=lambda0*1e-6

beta2=-D_SI*lambda_SI**2/(2*np.pi*c)

D2_b=-(c/ng0)*beta2*2*np.pi*FSR**2

difference=np.abs(D2-D2_b)/np.abs(D2_b)*100

print("D2/2pi from resonances (MHz) =", D2/1e6)
print("D2/2pi from beta2 (MHz) =", D2_b/1e6)
print("Relative difference (%) =", difference)

# Integrated dispersion plot
Dint=freq-f0-mu*FSR

plt.plot(mu,Dint/1e6)
plt.xlabel("Relative mode number")
plt.ylabel("Integrated dispersion / 2pi (MHz)")
plt.grid()
plt.savefig("dint.png", dpi=300, bbox_inches="tight")
plt.close()


# D at the reference wavelength as a function of thickness d
def zero_dispersion(d):
    return dispersion(lam,d)[1]


# Zero-dispersion thickness, searched between 0.6 and 1.0 um
d_zero=bisect(zero_dispersion,0.6,1.0)

print("Zero-dispersion thickness (um) =", d_zero)
