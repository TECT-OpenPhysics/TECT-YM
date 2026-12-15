"""Controls for the joint Wilson plaquette time and volume limit."""
from fractions import Fraction as Q
from itertools import product
from math import exp, pi, sqrt, fsum
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def gap_controls():
    q = Q(1, 2**45)
    a0 = Q(28, 251)
    prev = {}
    count = 0
    for nsites in range(15, 130):
        m = (nsites-1)//2
        assert 2*m < nsites <= 2*(m+1)
        delta = 2*a0*(m+1)**2*q**m/(1-2*q)
        raw = 2*a0*q**m/(1-q)
        assert 2*a0*sum(q**j for j in range(m, m+6)) < raw < delta
        assert 2*a0*sum((j+1)**2*q**j for j in range(m, m+6)) < delta
        accumulated = nsites**2*Q(128, 127)*raw
        if nsites % 2 in prev:
            assert accumulated < 2*q*prev[nsites % 2]
        prev[nsites % 2] = accumulated
        count += 1
    # A rate shift of order N^-2 survives at time N^2.
    for nsites in (15, 30, 150):
        assert nsites**2*Q(1, nsites**2) == 1
    assert exp(-1) < 0.38
    return count


def geometry():
    points = 0
    for n in range(5, 22):
        indices = range(-(n//2), (n+1)//2)
        assert len(set(j % n for j in indices)) == n
        assert all(-n <= 2*j < n for j in indices)
        fixed = sum((2*j) % n == 0 for j in indices)
        assert fixed**3 == (1 if n % 2 else 8)
        assert Q(1, n**3)*sum(1 for _ in product(indices, repeat=3)) == 1
        points += n**3
    for n in range(32, 201):
        l = n//8
        assert 4*l+5 < n and 2*l-(l+1) >= l-2
        assert 2*(l+1) < n
    return points


def power_controls():
    # Test the separate physical mass extraction on synthetic spectral data.
    count = 0
    for scale, ratio in product((Q(1, 5), Q(1, 101)), (Q(1, 2), Q(15, 16))):
        w, v = Q(1, 12), Q(1, 5)
        for n in (16, 32, 64):
            err = Q(1, 2**n)
            for sgn in (-1, 1):
                r = scale + sgn*err
                for h in (1, 3, 9):
                    moment = (w+err)*r**h + v*(r*ratio)**h
                    limit = w*scale**h + v*(scale*ratio)**h
                    assert abs(moment/r**h-(w+err)) == v*ratio**h
                    lo = min(r, scale)
                    bound = abs(moment-limit)/lo**h + h*err/lo**(h+1)
                    assert abs(moment/r**h-limit/scale**h) <= bound
                    assert err <= bound + 2*v*ratio**h
                    count += 1
    return count


def theta(c):
    # One-dimensional Gaussian and the geometric majorant beyond the cutoff.
    j = 0
    while 2*exp(-c*(j+1)**2)/(1-exp(-c*(2*j+3))) > 1e-20:
        j += 1
    return (1+2*fsum(exp(-c*k*k) for k in range(1, j+1)))**3


def duality():
    values = (0.001, 0.01, 0.05, 0.125, 0.25, 0.5, 1, 5, 20)
    for u in values:
        direct = theta(2*pi*pi*u)
        dual = theta(1/(2*u))/(2*pi*u)**1.5
        assert abs(direct/dual-1) < 2e-13
        assert direct >= 1 and direct >= (2*pi*u)**(-1.5)*(1-2e-13)
    assert abs(theta(2*pi*pi*0.01)*(2*pi*0.01)**1.5-1) < 1e-13
    assert theta(2*pi*pi*5) == 1.0  # Rounded value only.
    return len(values)


def synthetic():
    # A toy positive band with an exact quartic and a quadratic weight.
    # D=1, Q4=|p|^4/32, W2=|p|^2/64. These are not Wilson parameters.
    w = 1/12
    for ratio in (1/16, 1/4):
        prev = None
        for n in (12, 24, 48):
            steps = int(ratio*n*n)
            indices = range(-(n//2), (n+1)//2)
            multiplicities = {}
            for i, j, k in product(indices, repeat=3):
                d = i*i+j*j+k*k
                multiplicities[d] = multiplicities.get(d, 0)+1
            terms = [(m, (2*pi/n)**2*d) for d, m in multiplicities.items()]
            exact = fsum(m*(w+p/64)*exp(-steps*(p/2+p*p/32)) for m, p in terms)
            lead = w*theta(2*pi*pi*ratio)
            correction = fsum(m*exp(-steps*p/2)*(p/64-w*steps*p*p/32)
                              for m, p in terms)
            assert abs(exact-lead-correction) < abs(exact-lead)
            if prev is not None:
                assert abs(exact-lead-correction) < prev/10
            prev = abs(exact-lead-correction)
    # The continuum coefficient uses E|Z|^2=3 and E|Z|^4=15.
    assert Q(3, 64)-Q(15, 12*32) == Q(1, 128)
    return 6


def audit():
    return dict(status="PASS", shift_periods=gap_controls(),
                grid_points=geometry(), physical_weight_tests=power_controls(),
                poisson_pairs=duality(), synthetic_band_cases=synthetic(),
                scope="Exact scalar controls and floating diagnostics only")


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True, indent=2))
