"""Finite algebra and scalar constants. No analytic spectral assertions are automated."""
from fractions import Fraction as F
from math import factorial as fac, comb, gcd

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

def rational(value):
    if type(value) not in (int, str, F):
        raise TypeError('Use an integer, rational string or Fraction')
    return F(value)

def lcm(a,b): return a//gcd(a,b)*b
def arc(x,n):
    """Truncate arctan at an exact Fraction argument."""
    x = rational(x)
    assert 0 <= x <= 1 and type(n) is int and n >= 0
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n+1))
def pi_bounds():
    # Machin identity by the tangent addition law
    t=F(1,5)
    for i in range(2): t=2*t/(1-t*t)
    assert (t-F(1,239))/(1+t/239)==1
    lo,hi=F('3.14159'),F('3.14160')
    assert lo < 16*arc(F(1,5),5)-4*arc(F(1,239),2)
    assert hi > 16*arc(F(1,5),6)-4*arc(F(1,239),1)
    return lo,hi
lo,hi=pi_bounds()
m=F(35,512)
def moment(a,b):
    # Average of sin^a cos^b on the full circle for even exponents
    assert type(a) is int and type(b) is int and min(a,b) >= 0
    assert a%2==b%2==0
    return F(fac(a)*fac(b),4**((a+b)//2)*fac(a//2)*fac(b//2)*fac((a+b)//2))
def deriv(p):
    q={}
    for (a,b),c in p.items():
        for key,t in [((a-1,b+1),a),((a+1,b-1),-b)]:
            if t: q[key]=q.get(key,0)+t*c
    return q
def square(p):
    q={}
    for (a,b),c in p.items():
        for (i,j),d in p.items():
            key=(a+i,b+j)
            q[key]=q.get(key,0)+c*d
    return q
def supcheck(p,bound):
    # Convert squared polynomial to Bernstein basis on [0,1].
    # Degree elevation gives a convex-combination enclosure.
    bound = rational(bound)
    assert bound > 0
    q=square({key: rational(value) for key, value in p.items()})
    N=12000
    for i in range(N+1):
        r=0
        for (a,b),c in q.items():
            assert a%2==b%2==0 and 0 <= a+b <= 2*N
            j,k=a//2,b//2
            if j<=i and k<=N-i:
                r+=F(c*comb(i,j)*comb(N-i,k),comb(N,j+k)*comb(j+k,j))
        assert r<=bound**2,(i,r,bound**2)
def commutator():
    for a,b0,b1,u,v,b2 in [(4,F(1),F('2.60'),F(5,4),F(32),F('1.22')),
                          (3,F('1.47'),F('3.73'),F(41,16),F(941,16),F('1.71'))]:
        p={(a,4):16}
        for i in range(3):
            s=sum(c*moment(*k) for k,c in square(p).items())/2
            if a==4 and i==0:assert s==2*m
            if i: assert s==(u,v)[i-1], (a,i,s)
            if i<2 and (a,i)!=(4,0):supcheck(p,(b0,b1)[i])
            p=deriv(p)
        assert 6*b2*b2>2*u and (6*b2*b2-2*u)**2>u*v
    assert (2*F('1.47')+2*hi*((F('2.60')+F('1.22'))*F('1.47')+F('3.73')+F('1.71')))/(2*m)<530
    print('PASS trigonometric moments, suprema and commutator bound')
def signal():
    assert 256**2*F(8,15)**8*F(7,15)**7 < (7*lo*m)**2
    second = F(9,18)
    fourth = second*F(11,20)
    assert second == F(1,2) and fourth-second**2 == F(1,40)
    assert 1-2*second+F(2,3)*fourth == F(11,60) < F(7,12) < F('.595')
    center = F(13,3)
    assert 2*max(center+1-lo, 6-center)**2 < lo**2
    terms = [F(1)]
    for index in range(20):
        terms.append(-terms[-1]*F(676*(9+2*index),9*(2*index+1)*(2*index+2)*(18+2*index)))
    derivative = sum(2*index*term/center for index,term in enumerate(terms))
    error = F(1,10**8)
    for order in (0,1):
        assert 2**order*(2*center)**(41-order)/fac(41-order) < error
    assert F('.590')+error < sum(terms) < F('.591')-error
    assert F('-.0028')+error < derivative < F('-.0024')-error
    ceiling = F('.317')
    assert F(1,10) < ceiling**2 < F('.590')**2
    assert (F('.591')-ceiling)**2+F('.0028')**2/2 < (F('.592')-ceiling)**2
    assert F('.592') < F('.595')
    assert 2*(1-F('.595')) == F('.9')**2
    print('PASS normal chord signal (21 Taylor terms and sine-kernel comparison)')

def chords():
    # C( (500+j)/500 ) <= sum b_r (500+j)^{2r}
    b=[F(1)]
    for i in range(80):
        b.append(b[-1]*F(-4*(9+2*i),500**2*(2*i+1)*(2*i+2)*(18+2*i)))
    den=1
    for a in b: den=lcm(den,a.denominator)
    c=[a.numerator*(den//a.denominator) for a in reversed(b)]
    best=(-den,0)
    for j in range(500,10001):
        val=0
        for z in c: val=val*j*j+z
        best=max(best,(val,j))
    assert best[0]*1000<593*den
    assert best[1] == 2166
    assert 2*(1-F(593,1000)-F(2,1000))==F(9,10)**2
    print('PASS alternative: 9501 exact chord bounds, largest upper polynomial at',F(best[1],500))
def constants():
    x=F(9,10)
    assert x-x**3/6>F(3,4) and (3*(lo-x)-4)**2>7
    assert F('1.06')**4>F(5,4)
    assert (64*F('1.06')*(F(32,3)+F(8,5)))**2 < 3200**2*m
    D=12500
    t=F('.003')
    assert F(1,40)/hi-F(1,D)>F(4,10000)
    assert (1-1/(t*D))*F('1.04')>1
    assert t*400>F('1.04')
    p=F('.14')
    assert F('1.04')*(1/p+p)/2<F('3.9')
    assert 2*((1-2*t-p)*D-2)>F(4,5)*(2*D+800)
    assert F('.078')**2>2*t and F('.013')**2>F(2,D)
    assert 4*(t+F('.078')/(1-t))+F(4,D)+4*F('.013')<F('.4')
    assert F(4,5)*F('.9')**2==F('.648')
    assert F('1.8')*3200==5760
    assert (F('.648')-F(5760,50000))/(1590*hi)>F(1,10000)
    print('PASS phase inequality, contour constants, geometry and threshold')
def further_bounds():
    t,p,D=F('.007'),F('.15'),1250
    assert t*168>F('1.14') and (1-1/(t*D))*F('1.14')>1
    assert F('1.14')*(1/p+p)/2<F('3.9')
    assert 2*((1-2*t-p)*D-2)>F('.73')*(2*D+336)
    assert F('.119')**2>2*t and F('.04')**2==F(2,D)
    assert 4*(t+F('.119')/(1-t))+F(4,D)+4*F('.04')<F('.68')
    assert 2*(1-2*t)-F(4,D)>F('1.96')
    assert F('1.96')/F('2.64')>F('.73')
    assert F(1,40)/hi-F(1,D)>F(4,10000)
    assert F('.9')*F('.73')==F('.657')
    assert (F('.657')-F(3200,5000))/(2*hi)>F(1,400)
    assert (F('.657')-F(3200,10000))**2/(1590*hi)>F(1,50000)
    print('PASS second chord regime and shorter thresholds')
def slicing_and_inversion():
    # Thin slices: divide the error by sqrt(D H^3), D>=H>pi.
    g=1/lo-F(1,4)
    assert 0 < 1/hi-F(1,4) and g*hi < 1
    error=(1+1/lo)*2/lo+1/(2*lo**2)+(2/lo+2)/(2*lo)+g*(2/lo**2+3/lo)
    assert error < F(139,100) < F(3,2)
    for R,a,j in [(10000,F(1,50000),640000),(50000,F(1,10000),16000000)]:
        assert j>=R*R/(16*lo**2)+a*R
    assert (4*lo/10000)**2*2*lo>F(3,1000)**2
    print('PASS normalized slicing loss < 139/100, eigenvalue thresholds and cap')

if __name__=='__main__':
    constants()
    commutator()
    signal()
    further_bounds()
    slicing_and_inversion()
    chords()
