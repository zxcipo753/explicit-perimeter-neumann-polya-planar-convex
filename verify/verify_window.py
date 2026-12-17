#!/usr/bin/env python3
"""Rational enclosures for the middle-frequency strip estimate. No package dependencies or file inputs."""
from fractions import Fraction as F
from math import factorial, isqrt, comb

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
ONE = F(1)
S = 10**13
def up(x):
    return F(-((-x * S) // 1), S)
def down(x):
    return F((x * S) // 1, S)
def sqrt_up(x):
    return F(1 + isqrt(x*S*S//1), S)
def exp_neg(x):
    # Upper bound on exp(-x), x >= 0, by reciprocal Taylor sum.
    assert x >= 0
    h = ONE
    for j in range(32, 0, -1):
        h = ONE + down(h*x/j)
    return up(1/h)
def exp_pos(x):
    assert 0 <= x <= 69
    n = 210
    return sum(x**j/factorial(j) for j in range(n)) + 2*x**n/factorial(n)
def sinh_up(x):
    assert 0 < x <= F(3,2)
    return up(sum(x**j/factorial(j) for j in range(1,18,2)) + 2*x**19/factorial(19))

pl,ph = F('3.14159'),F('3.14160')
def atan_sum(x, last):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(last+1))
def scalar_checks():
    # Machin's identity, arctan(1/5) < 1/5 ensures the correct branch
    a=F(1,5)
    for i in range(2):
        a=2*a/(1-a*a)
    assert (a-F(1,239))/(1+a/239)==1
    assert pl < 16*atan_sum(F(1,5),5)-4*atan_sum(F(1,239),2)
    assert ph > 16*atan_sum(F(1,5),6)-4*atan_sum(F(1,239),1)
    # Small-width estimates, chord and selection of the rate
    assert 1-121/(16*pl**2)>F('.2')
    assert 1-6/(2*pl)>F('.04') and 2-7/(2*pl)>F('.8')
    assert 7/(2*ph)-1>F('.1') and F(6,3**2)<1
    for z in (F('.26'),F('5.2')):
        assert F('5.26')*(1-exp_neg(z))**2>z
    assert (1-exp_neg(F('2.5')))**2>F('.8')
    assert F('1.1')*(1-exp_neg(F(2)))**2>F('.8')
    assert F(21,20)*4/(pl*(1+1/F('1.415')))<F('.8')
    h=F('1.1')
    assert 1-exp_neg(h)*(1+h/(F('10.4')-h))>F('.627')
    assert sinh_up(F(4,5)) < 1
    assert F('1.415')**2>2 and F('1.414')**2<2
    # sinh(3t/2)/sinh(t)= (2 cosh(t)+1)/sqrt(2 cosh(t)+2)
    assert (2*F('1.415')+1)**2 < F('1.75')**2*(2*F('1.415')+2)
    assert F(21,20)*4/(ph*(1+1/F('1.414'))) > F('.77')
    assert F('.77')/F('.06')**2 > 2500*F('.06')
    # In the small surplus regime, |K_zeta-q| <= F_b+eps*(1+K_zeta)
    assert 2*ph/F(10**20)<F(1,10**18)
    assert 2*ph/(10**20*(1-(ph/10**20)**2/2)) < F(1,10**18)
    assert F('1.415')/(2*F('.06')) < 12
    assert 4/F('.06') < 67
    e=F(1,10**6)
    assert (2*67*F(1,10**9)+F(1,10**18))/(2*pl) < e/2
    assert 12*F(1,10**18)<(e/2)**2
    # |sqrt(K)-sqrt(K_zeta)|<=e/2 gives error <=2e(1+K_zeta) in K
    assert (1-2*e)*(1-F(20,21)-e/F('.77'))/(1+e)-2*e/F('.77')>F('.047')
    assert (1+2*e)*(F('1.75')**2+F(20,21)+e/F('.77'))/(1-e)+2*e/F('.77')<F('4.1')
    # real boundary kernel periodization
    assert 3*F('.193')**2 > F(1,9)
    r=exp_neg(pl*pl/F('1.5'))
    assert F('.193')+F(4,3)*r/(1-r)<F('.20')
    assert 3*F('.20')*4*ph**2<24
    # The contradiction after cubing the strip inequality
    for q0,h0 in [(2,F('68')),(F('.60'),F(60))]:
        assert F('.047')**3*q0 > 24*F('4.1')**2*F(1,10**36)*exp_pos(h0)
    assert F('.77')*F('.8')>F('.60') and F('.77')*F('.8')/F('.3')>2
    assert F(10000,10**40)==F(1,10**36)<F(1,400)
    assert F(1,50000)>F(1,10**40)
    print("PASS pi, scale, sector, area, strip and final constants")
def kernel_check():
    # sin(n*pi/3)/(sqrt(3)/2) for n=1,...,6, repeated.
    # sum sign_n z^(n-1)/n^2. Group into blocks.
    # For blocks k >= K, bound the first two terms by 2/(6k)^2, drop negatives.
    K=24
    # Beyond the first 2 blocks, each entire block increases on [0,1]:
    # pair n with n+3 and compare (n-1)/n^2 to (n+2)/(n+3)^2.
    tail=sum(sum(F(s,(6*k+i)**2) for i,s in [(1,1),(2,1),(4,-1),(5,-1)])
             for k in range(2,K)) + F(1,18*(K-1))
    peak=F(0)
    for i in range(500):
        lo,hi=F(i,500),F(i+1,500)
        p=sum(F(1,n*n)*hi**(n-1) for n in (1,2,7,8))
        p-=sum(F(1,n*n)*lo**(n-1) for n in (4,5,10,11))
        peak=max(peak,p+tail)
    assert F('1.733')**2>3
    assert F(3,2)*F('1.733')/(2*pl**2)*peak < F('.156')
    assert F(3,2)*F('1.733')/(2*pl**2)<F('.132')
    # A second check using just the first 8 terms and degree-6 Bernstein coefficients.
    c = [F((0,1,1,0,-1,-1)[n % 6],n*n) for n in range(1,9)]
    deriv = [j*c[j] for j in range(1,8)]
    lower = min(sum(deriv[j]*F(comb(i,j),comb(6,j)) for j in range(i+1)) for i in range(7))
    assert lower==F(641,9800)>0
    assert F(3,2)*F('1.733')/(2*pl**2)*sum(c) < F('.156')
    print("PASS integrated Poisson kernel (500 rational intervals, 7 Bernstein coefficients)")
def packing(b):
    # Simultaneous bounds for all beta >= b (called b in the proof)
    p=sqrt_up(1+b*b)
    q=up(F(21,20)*4*p/(b+p)/(pl*b*b))
    # half-angle atan(0.627/Q); lower bound x/sqrt(1+x^2)
    d=sqrt_up(1+(q/F('.627'))**2)
    w=down(2/d)
    m=up(F('1.1')*d/b)
    return w,m,q
def strip_check():
    rad=F('.36')
    ceiling=2500/(1-rad**2/2)
    peak=(F(0),F(0))
    count=0
    table = {
        1200: (60, F('.119'), F('50.818')),
        2100: (900, F('.1654'), F('67.650')),
        3000: (90, F('.210'), F('58.031')),
        10000: (700, F('.300'), F('26.961')),
    }
    row = []
    # [0.06, 1] including all endpoints, fine near the maximum
    grid=list(range(600,1200,10))+list(range(1200,2100,1))+list(range(2100,10001,10))
    for i,j in zip(grid,grid[1:]):
        b,u=F(i,10000),F(j,10000)
        w,m,q=packing(b)
        T=F(3,2)*u
        r=exp_neg(down(pl*w/(2*T)))
        assert 0<r<1
        def envelope(a):
            return min(F('.156')*a, F('.132')*a + F('.033')*a*a)
        M=F('.132')/(1-r)+F('.033')/(1-r**2)
        M=m*(M-F('.009'))
        if b<F('.22'):
            n=ceiling//m
            v=exp_neg(pl**2/T)
            bound=m*sum(envelope(r**j) for j in range(n))+(ceiling-n*m)*envelope(r**n)
            bound+=(5000-ceiling)*envelope(exp_neg(pl*rad/T))+F('.156')*5000*v/(1-v)
            M=min(M,bound)
        # D bound when b times minimum width <= 5.2
        narrow = 2500 if b<F('.13') else min(2500,F('5.26')*q/b)
        M=max(min(F('.156')*2500,M),F('.156')*narrow)
        value=up(6*sinh_up(T)*u*M)
        assert value < (F('68') if u<=F('.3') else 60),(i,value)
        row.append((value, b))
        if j in table:
            cells, start, bound = table[j]
            maximum, location = max(row)
            assert len(row) == cells and location == start and maximum < bound
            print('PASS', cells, 'cells ending at', u, 'peak at', start, 'below', bound)
            row.clear()
        peak=max(peak,(value,b))
        count+=1
    assert not row
    assert count == 1750 and peak == (F(338246505760737,5000000000000),F('.1654'))
    print('SUPPORT upper bound',peak[0], 'peak bin starts at',peak[1], 'bins',count)
    assert peak[0] < F('68')
    print("PASS all scale intervals and circle packing")

def shorter_bound():
    # Hand estimate, without the two interval loops
    b=F('.17')
    for x,cap in [(b,F('1.53')),(F('.5'),F('1.58'))]:
        p=sqrt_up(1+x*x)
        assert (2*p+1)**2 < cap**2 * (2*p+2)
    p=sqrt_up(1+b*b)
    assert F(21,20)*4*p/(pl*(p+b)) < F('1.15')
    assert F(3,2)*F('1.733')/(2*pl**2)*F(5,4) < F('.165')
    C=6*F('.165')
    assert C*F('1.53')*b*b*2500 < 110
    assert C*F('1.75')*F('5.26')*F('1.15')/b < 62
    for x,d,m,k in [(F('.5'),F('1.852'),F('2.04'),F('.89')),
                    (F(1),F('2.1'),F('2.31'),F('1.01'))]:
        assert x**4 + (F('1.15')/F('.627'))**2 < d**2
        assert d*F('1.1') <= m and 2*pl*k > 3*d
    assert C*F('1.58')*(F('2.04')/b)*(F(2,3)+F('.89')/b)<111
    assert C*F('1.75')*F('4.62')*F('3.02')<25
    assert F('.047')**3*F('.60') > 24*F('4.1')**2*5000*F(1,10**60)*exp_pos(F('55.5'))**2
    print("PASS alternative hand estimate, E < 111")

if __name__=='__main__':
    scalar_checks()
    kernel_check()
    strip_check()
    shorter_bound()
