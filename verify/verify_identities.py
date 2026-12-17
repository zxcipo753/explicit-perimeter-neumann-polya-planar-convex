#!/usr/bin/env python3
"""Rational consistency checks of the displayed algebra, not a spectral proof."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# Sparse multivariate Laurent polynomials, rational coefficients.
class Poly(dict):
    def __init__(self, d):
        super().__init__()
        for powers, value in d.items():
            if len(powers) != 8 or any(type(power) is not int for power in powers):
                raise ValueError('Expected eight integer Laurent exponents')
            if type(value) not in (int, str, F):
                raise TypeError('Use an integer, rational string or Fraction')
            coefficient = F(value)
            if coefficient:
                self[powers] = coefficient

    def __add__(self, other):
        out = dict(self)
        for k,v in lift(other).items():
            out[k] = out.get(k,0) + v
        return Poly(out)
    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})

    def __sub__(self, other):
        return self + (-lift(other))

    def __rsub__(self, other):
        return -self + lift(other)

    def __mul__(self, other):
        out = {}
        for p,x in self.items():
            for q,y in lift(other).items():
                k = tuple(i+j for i,j in zip(p,q))
                out[k] = out.get(k,0) + x*y
        return Poly(out)
    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int:
            raise TypeError('Laurent powers must be integers')
        if n < 0:
            assert len(self) == 1
            (k,v), = self.items()
            return Poly({tuple(n*j for j in k): v**n})
        return lift(1) if n == 0 else self*(self**(n-1))

def lift(x):
    return x if isinstance(x,Poly) else Poly({(0,)*8:x})

a,b0,w,h,H,u,v,L = [Poly({tuple(int(i==j) for i in range(8)):1}) for j in range(8)]
half = F(1,2)

def wave():
    # Divide the vector Z by the plane wave, scale coordinate 0 by sqrt(2).
    p = half*(a**-1+a)
    b = half*(a**-1-a)
    assert not (p**2 - b**2 - 1)
    assert not (1-a**2-2*a*b)
    # x coefficient after dividing by i, y coefficient in the real basis.
    # Coordinate 0 includes the forcing i*g. For every j>=1 factor
    # out (-a)^j before checking the two neighboring coordinates.
    assert not (p-(a+b))
    assert not (-b-(a-p))
    assert not (p+half*(-a**-1-a))
    assert not (-b-half*(-a**-1+a))
    # Sum the geometric series for norm^2 and for BZ, clear denominators.
    assert not (2*b*(half*(1-a**2)+a**2) - p*(1-a**2))
    assert not (half*a**2*(1-a**2) + b**2*a**2 - half*a*p*(1-a**2))
    # Weighted end trial: integral t [4 t^2 - 6(1-t^2)^2]
    assert F(4,4)-6*(F(1,2)-F(2,4)+F(1,6)) == 0
    print("PASS Laurent identities for Z, BZ, forcing, norms and end trial")

# For (c+d*y)*exp(-s*y), return the multiplier polynomial of the
# exponential in an antiderivative. Check by differentiating exactly.
def primitive(c,d,s):
    C = -c*(s**-1)-d*(s**-2)
    D = -d*(s**-1)
    assert not (D-s*C-c)
    assert not (-s*D-d)
    return lambda y:C+D*y

def tents():
    # Laplace integral of the symmetric tent on [0,w] of area L.
    # u represents exp(-b0*w). Use exact endpoint coefficients 1,u,u^2.
    s=2*b0
    slope=4*L*w**-2
    left=primitive(lift(0),slope,s)
    right=primitive(w*slope,-slope,s)
    I=u*left(half*w)-left(0)+u**2*right(w)-u*right(half*w)
    assert not (2*b0**2*I-2*L*w**-2*(1-u)**2)
    # General tent with peak L at h, support [0,H].
    # Clear h*(H-h) first. u=exp(-s*h), v=exp(-s*H).
    left=primitive(lift(0),L*(H-h),s)
    right=primitive(L*h*H,-L*h,s)
    I=u*left(h)-left(0)+v*right(H)-u*right(h)
    assert not (2*b0**2*I-half*L*((H-h)*(1-u)-h*(u-v)))
    face = primitive(L,-L*H**-1,s)
    integral = v*face(H)-face(0)
    assert not (2*b0**2*integral - L*(b0-half*(1-v)*H**-1))
    print("PASS tent Laplace integrals, including supporting face and energy prefactors")

def slicing():
    length, height, inv_pi, gain, count = a, H, b0, w, L
    variation = 2*height
    slopes = 2*height*length**-1
    rounding = count*(1+height*inv_pi)
    ends = half*length*height*inv_pi
    interior = length*(half*inv_pi*(variation+height*slopes)
                       + gain*(variation*inv_pi+slopes))
    total = rounding+ends+interior+gain*height
    bound = (rounding+ends+half*inv_pi*(2*length*height+2*height**2)
             + gain*(2*length*height*inv_pi+3*height))
    assert total == bound
    print('PASS exact thin-slice summation, including cancellation of the interval length')

def commutator_sum():
    size = a
    linear = half*size*(size+1)
    squares = F(1,6)*size*(size+1)*(2*size+1)
    assert 3*(size**3-4*size*linear+4*squares) == size**3+2*size
    print('PASS commutator sum of squared shifts for arbitrary block size')

def quadratic():
    # j = A x^2/(4 pi) + c P x, x = sqrt(mu). With
    # r=x/sqrt(4 pi j/A), solve r^2+2 v r=1 by putting r=1/a.
    v=half*(a-a**-1)
    assert not (a**-2+2*v*a**-1-1)
    assert not ((a-v)**2-1-v**2)
    print("PASS algebra of the all-index inversion")

if __name__=='__main__':
    wave()
    tents()
    slicing()
    commutator_sum()
    quadratic()
