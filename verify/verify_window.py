#!/usr/bin/env python3
"""Exact strip enclosures. Taylor and rounding helpers compute with Fractions.
Pass a Fraction, integer or exact rational string, never a binary float.
"""
from fractions import Fraction as F
from math import factorial, isqrt, comb

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
ONE = F(1)
S = 10**13

def rational(value):
    if type(value) is F:
        return value
    if type(value) not in (int, str):
        raise TypeError('Use an integer, rational string or Fraction')
    return F(value)

def up(x):
    x = rational(x)
    return F(-((-x * S) // 1), S)
def down(x):
    x = rational(x)
    return F((x * S) // 1, S)
def sqrt_up(x):
    x = rational(x)
    assert x >= 0
    return F(1 + isqrt(x*S*S//1), S)
def exp_neg(x):
    # Upper bound on exp(-x), x >= 0, by reciprocal Taylor sum.
    x = rational(x)
    assert x >= 0
    h = ONE
    for j in range(32, 0, -1):
        h = ONE + down(h*x/j)
    assert h >= 1
    return up(1/h)
def exp_pos(x):
    x = rational(x)
    assert 0 <= x <= 69
    n = 210
    return sum(x**j/factorial(j) for j in range(n)) + 2*x**n/factorial(n)
def sinh_up(x):
    x = rational(x)
    assert 0 < x <= F(3,2)
    return up(sum(x**j/factorial(j) for j in range(1,18,2)) + 2*x**19/factorial(19))

pl,ph = F('3.14159'),F('3.14160')
def atan_sum(x, last):
    x = rational(x)
    assert 0 <= x <= 1 and type(last) is int and last >= 0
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
    angle = ph/10**36
    assert 0 < 1-angle**2/2 < 1
    assert 2*angle < 2*angle/(1-angle**2/2) < F(1,10**18)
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
    assert 0 < r < 1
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
    assert F('1.733')**2>3
    assert F(3,2)*F('1.733')/(2*pl**2)<F('.132')
    c = [F((0,1,1,0,-1,-1)[n % 6],n*n) for n in range(1,9)]
    deriv = [j*c[j] for j in range(1,8)]
    lower = min(sum(deriv[j]*F(comb(i,j),comb(6,j)) for j in range(i+1)) for i in range(7))
    assert lower==F(641,9800)>0
    assert F(3,2)*F('1.733')/(2*pl**2)*sum(c) < F('.156')
    print("PASS integrated Poisson kernel (7 Bernstein coefficients)")
def packing(b):
    # Simultaneous bounds for all beta >= b (called b in the proof)
    b = rational(b)
    assert F('.06') <= b <= 1
    p=sqrt_up(1+b*b)
    q=up(F(21,20)*4*p/(b+p)/(pl*b*b))
    # half-angle atan(0.627/Q); lower bound x/sqrt(1+x^2)
    d=sqrt_up(1+(q/F('.627'))**2)
    w=down(2/d)
    m=up(F('1.1')*d/b)
    assert w > 0 and m > 0 and q > 0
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
    assert grid[0] == 600 and grid[-1] == 10000
    assert {1300, 2200, 3000}.issubset(grid)
    for i,j in zip(grid,grid[1:]):
        assert j-i == (1 if 1200 <= i < 2100 else 10)
        b,u=F(i,10000),F(j,10000)
        w,m,q=packing(b)
        T=F(3,2)*u
        r=exp_neg(down(pl*w/(2*T)))
        assert 0 < r < 1 and 1-r**2 > 0
        def envelope(a):
            return min(F('.156')*a, F('.132')*a + F('.033')*a*a)
        M=F('.132')/(1-r)+F('.033')/(1-r**2)
        M=m*(M-F('.009'))
        if b<F('.22'):
            n=ceiling//m
            v=exp_neg(pl**2/T)
            edge=exp_neg(pl*rad/T)
            assert 0 < v < 1 and 0 < edge < 1
            assert 0 <= ceiling-n*m < m
            bound=m*sum(envelope(r**j) for j in range(n))+(ceiling-n*m)*envelope(r**n)
            bound+=(5000-ceiling)*envelope(edge)+F('.156')*5000*v/(1-v)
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

def five_blocks():
    """Alternate bound using the linear kernel and a continuous capped sum."""
    length = 2500
    kernel = F('.156')
    rate = F('2.094')
    assert rate < 2*pl/3
    assert exp_pos(F(5,4)) < F(7,2)
    assert 4*F(5,4) < (F('.639')*F(7,2))**2
    for power, limit in ((2,80), (4,210)):
        cost = length*factorial(power)*F(3,2)**(power+1)*F('1.733')/(4*pl**(power+2))
        assert cost*(1+F(1,2**(power+2))) < limit
    assert 6*F('1.513')*kernel*length*F('.135')**2 < 65
    narrow = 6*kernel*F('5.26')*F('1.19')
    assert narrow*F('1.513')/F('.135') < 66 and narrow*F('1.75')/F('.2') < 52
    blocks = (('.16','1.881','1.513'), ('.18','1.842','1.513'), ('.2','1.812','1.513'),
              ('.3','1.79','1.53'), ('1','1.94','1.75'))
    left = F('.135')
    for row in blocks:
        right, bound, alpha = map(F,row)
        assert left < right
        start = sqrt_up(1+left**2)
        end = sqrt_up(1+right**2)
        coefficient = F('4.2')*start/(pl*(start+left))
        assert coefficient < F('1.19')
        assert right**4+(coefficient/F('.627'))**2 < bound**2
        assert (2*end+1)**2 < alpha**2*(2*end+2)
        capped = right <= F('.2')
        decay = rate*(right if capped else left)/bound
        denominator = 1-exp_neg(decay)
        assert denominator > 0
        if capped:
            steps = kernel*F('.639')*bound*sqrt_up(F('1.1')*length/rate)*decay/denominator
            assert 6*alpha*(steps+80*right**4+210*right**6) < F('67.9')
        else:
            assert 6*alpha*kernel*F('1.1')*bound/(left*denominator) < (68 if left < F('.3') else 43)
        left = right
    assert left == 1
    print('PASS alternative: five strip blocks, without the floor or the cell maximum')

if __name__=='__main__':
    scalar_checks()
    kernel_check()
    strip_check()
    five_blocks()
