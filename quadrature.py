"""Optional high precision checks, independent of the exact tests."""
import mpmath as m
m.mp.dps = 80
def avg(fn):
    return m.quad(fn, [0, m.pi, 2*m.pi])/(2*m.pi)
b = avg(lambda u: m.cos(m.sin(u)))
# Average squared residual over carrier and modulation phases,
# integrating analytically in carrier phase.
energy = avg(lambda u: ((m.cos(m.sin(u))-b)**2+m.sin(m.sin(u))**2)/2)
assert abs(b-m.besselj(0, 1)) < m.mpf("1e-73")
assert abs(energy-m.fsum(m.besselj(n, 1)**2 for n in range(1, 40))) < m.mpf("1e-73")
r = m.mpf(345888)/6900025
print("J0", m.nstr(b, 55))
print("E", m.nstr(energy, 55))
print("kappa*", m.nstr(m.sqrt(2/energy)/r, 55))
