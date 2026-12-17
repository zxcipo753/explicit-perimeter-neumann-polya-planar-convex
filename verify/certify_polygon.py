"""Supplementary surplus examples for convex rational polygons at rational frequency.
Standard library only. Coordinates and k can be integers, strings or Fractions.
The shifted index zero is scaled by sqrt(2). No upper reflecting wall is used.
"""
from fractions import Fraction as F
from math import factorial, isqrt, gcd

if not __debug__:
    raise RuntimeError('Assertions required')

def rational(value):
    if type(value) not in (int, str, F):
        raise TypeError('Use an integer, rational string or Fraction')
    return F(value)

def cross(x,y,z):
    return (y[0]-x[0])*(z[1]-x[1])-(y[1]-x[1])*(z[0]-x[0])

def polygon_steps(vertices,k):
    k=rational(k)
    if k<=0:raise ValueError('Positive frequency required')
    v=[(rational(x)*k,rational(y)*k) for x,y in vertices]
    if len(v)<3 or len(set(v))!=len(v):
        raise ValueError('Use distinct vertices in counterclockwise order')
    for x,y in zip(v,v[1:]+v[:1]):
        signs=[cross(x,y,z) for z in v]
        if min(signs)<0 or max(signs)<=0:
            raise ValueError('A nondegenerate convex polygon in counterclockwise order is required')
    for x,y in zip(v,v[1:]+v[:1]):
        a,b=y[0]-x[0],y[1]-x[1]
        count=(abs(a)+abs(b)).__ceil__()
        assert count > 0 and a*a+b*b <= count**2
        d=a.denominator*b.denominator//gcd(a.denominator,b.denominator)
        for _ in range(count):
            yield int(a*d),int(b*d),2*d*count

def generator(v,a,b):
    # -i [[0,2z,...],[conj z,0,z,...],...] exactly on finite support
    w=[(0,0)]+v+[(0,0)]*2
    ans=[]
    for j in range(1,len(v)+2):
        x,y=w[j-1]
        u,t=w[j+1]
        ans.append((a*(t+y)+b*(u-x),b*(t-y)-a*(u+x)))
    ans[0]=tuple(2*z for z in ans[0])
    return ans

def step(v,a,b,d,order):
    # Accumulated denominator j! d^j. Entries of v use a fixed binary grid.
    col=acc=v
    den=1
    for j in range(1,order+1):
        col=generator(col,a,b)
        den*=d*j
        acc=[(x*d*j+u,y*d*j+t) for (x,y),(u,t) in zip(acc+[(0,0)],col)]
    v=[((2*x+den)//(2*den),(2*y+den)//(2*den)) for x,y in acc]
    while len(v)>1 and v[-1]==(0,0):
        v.pop()
    return v

def displacement(vertices,k=1,mode=0,order=13,bits=62):
    """Lower bound for the operator norm of V-I."""
    if any(type(value) is not int for value in (mode, order, bits)):
        raise TypeError('Precision and initial index must be integers')
    if mode<0 or order<1 or bits<1:
        raise ValueError('Invalid precision or initial index')
    h=1<<bits
    v=[(0,0)]*mode+[(h,0)]
    n=0
    for a,b,d in polygon_steps(vertices,k):
        n+=1
        v=step(v,a,b,d,order)
        assert len(v) <= mode+1+n*order
    # Before the nth rounding, support has <=mode+1+n*order components.
    r=isqrt(mode+1+n*order)+1
    error=n*(F(2,factorial(order+1))+F(r,h))
    if error>=1:
        raise ValueError('Increase order and bits to close the unit error induction')
    while len(v)<=mode: v.append((0,0))
    v[mode]=(v[mode][0]-h,v[mode][1])
    dist2=sum((x*x+y*y)*(1 if j==0 else 2) for j,(x,y) in enumerate(v))
    return max(F(0),F(isqrt(dist2//2),h)-error)

def surplus(vertices,k=1,**kwargs):
    """Lower bound on N^<(k^2)-A k^2/(4 pi), using pi<22/7."""
    return displacement(vertices,k,**kwargs)*F(7,44)

def demonstrate():
    shapes=[[(0,0),(1,0),(1,1),(0,1)],[(0,0),(5,0),(1,2)],
            [(0,0),(2,-1),(4,1),(3,3),(-1,2)],
            [(0,0),(17,0),(20,1),(17,3),(0,3)],
            [(0,0),(1,0),(1,1),(0,1)]]
    freqs=[F('3.14159'),F('4.15'),F('2.3'),F('1.5'),F('19.5')]
    assert len(shapes) == len(freqs) == 5
    for p,k in zip(shapes,freqs):
        value=displacement(p,k)
        fine=displacement(p,k,order=16,bits=75)
        assert value>F('0.28') and abs(value-fine)<F(1,10000000)
        # Output rational bounds rounded down, never nearest.
        print(len(p),'vertices, k =',k,'norm >=',F((10000*value).__floor__(),10000),
              'surplus >=',F((10000*value*F(7,44)).__floor__(),10000))
    print('PASS supplementary polygon examples at two precision settings')
if __name__=='__main__':demonstrate()
