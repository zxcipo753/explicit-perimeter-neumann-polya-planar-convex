"""Finite algebra and scalar constants. No analytic spectral assertions are automated."""
from fractions import Fraction as F
from math import factorial as fac, comb, gcd
def lcm(a,b): return a//gcd(a,b)*b
def arc(x,n):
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
    q=square(p)
    N=12000
    for i in range(N+1):
        r=0
        for (a,b),c in q.items():
            assert a%2==b%2==0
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
    for k in range(1,51):assert 3*sum((k-2*j)**2 for j in range(1,k+1))==k**3+2*k
    print('PASS trigonometric moments, suprema and commutator bound')
def chords():
    assert 256**2*F(8,15)**8*F(7,15)**7<(5*2*lo*m)**2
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
    assert 2*(1-F(593,1000)-F(2,1000))==F(9,10)**2
    print('PASS 9501 exact chord bounds, largest upper polynomial at',F(best[1],500))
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
    assert (64*F('1.06')*(F(32,3)+F(8,5)))**2<3200**2*m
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
    for R in [5000,10000]:
        assert (F('.657')-F(3200,R))/(2*hi)>F(R,2000000)
    print('PASS second chord regime and shorter thresholds')
    # Thin slices: divide the error by sqrt(D H^3), D>=H>pi.
    g=1/lo-F(1,4)
    assert (1/hi-F(1,4))>F(68,1000)
    assert g*hi<1
    error=(1+1/lo)*2/lo+1/(2*lo**2)+(2/lo+2)/(2*lo)+g*(2/lo**2+2/lo)+g/lo
    assert error<F(3,2)
    assert (1+F(3,10)*3)/2==F(19,20)
    # F(r)=r-r^3/3. Include the polar Jacobian.
    mass=F(1,4)-F(2,3)/6+F(1,9)/8
    grad=1-(2+F(2,3))/4+(1+F(1,9))/6
    assert mass==F(11,72) and grad==F(14,27)
    assert grad/mass/4==F(28,33) and 2-F(61,33)==1-F(28,33)==F(5,33)
    assert 17**2/(16*lo**2)<F(61,33)
    for R,a,j in [(5000,F(1,2000000),160000),(10000,F(1,50000),640000),(50000,F(1,10000),16000000)]:
        assert j>=R*R/(16*lo**2)+a*R
    assert (4*lo/10000)**2*2*lo>F(3,1000)**2
    assert F(3,1000)*2000<2*lo
    # With w=sqrt(1+u^2)+u verify w^2-2uw=1, and x+2u sqrt(x)=1.
    for i in range(1,101):
        w=F(i+1,i)
        u=(w-1/w)/2
        assert (w-u)**2==1+u**2 and 1/w**2+2*u/w==1
    assert 5000**2/(16*lo**2)+F(1,10**6)<158315
    assert 5000**2*2/(2-F(1,10**6))<5001**2
    assert 6*hi*F(1,10**6)<F(1,50000)
    c=[1,-F(4,3),F(1,3)]
    norm=sum(F(c[i]*c[j],2*i+2*j+2) for i in range(3) for j in range(3))
    energy=sum(F(4*i*j*c[i]*c[j],2*i+2*j) for i in [1,2] for j in [1,2])
    assert norm==F(19,135) and energy==F(22,27) and energy/norm==F(110,19)<F('2.41')**2
    assert (hi+F('4.82'))/2<F('3.981') and 1-F('3.981')/4>F('.0047')
    assert F('.0047')*2>F(1,125) and F('.0047')>F(16,4000)
    assert F(5,33)>max(F(1,125),4*F('4.82')/4000)
    print('PASS slicing loss, disk test, eigenvalue thresholds, inversion, area and endpoint tests')

def wedge():
    b=20
    p=F('20.03')
    tail=F(1,400000000)
    assert sum(F(20**j,fac(j)) for j in range(50))>1/tail
    assert 20**2<401<p*p
    x=hi/10**6
    assert x/(1-x*x/2)<F('3.15')/10**6
    assert F('1.415')**2>2
    for lo_a,hi_a,l,u,v in [(F(1,10),1,F('1.415'),F('.009'),F('.009')),(1,2,F('2.237'),F('.04'),F('.013'))]:
        assert l*l>1+hi_a**2
        linear=min(F(80)*a/(400+401*a*a) for a in (lo_a,hi_a))
        low=(linear-4*hi_a*l/b**3-2*p*l*l*tail*(F(1,b)+F(1,b*b)))/F('1.415')-2*p*l**4/b**4-50000*p*tail
        high2=2*F('3.15')/10**6*(hi_a+(2*p*l/b+50000*p*tail)**2/2)
        assert low>u>=v and v*v>high2,(low,high2)
    print('PASS evanescent wave and two wedge ranges')

def disk_check():
    # For J_n(x) at positive integer x, use the odd truncation T.
    # Denominator 2^(n+2T) T! (n+T)!. Horner's rule uses integers only.
    best=[(F(1),0),(F(1),0)]
    for m in range(3,797):
        x=m-1
        for i in (0,1):
            n=m+i
            T=2*m+1
            assert x*x < 4*(T+1)*(n+T+1) and T%2==1
            acc=-1
            prod=1
            for j in range(T,0,-1):
                prod*=4*j*(n+j)
                acc=acc*x*x+(prod if j%2 else -prod)
            num=acc*x**n
            den=(1<<n)*fac(n)*prod
            assert 100*num>(4-i)*den,(m,i)
            if num*best[i][0].denominator<den*best[i][0].numerator:
                best[i]=(F(num,den),m)
    e=F(1,2000)
    assert F(4,100)**2/e-1/(1-e)>2
    assert 1/(1-e)-F(3,100)**2/e<0
    assert 5000/(2*lo)<796
    assert (lo*e-(hi*e)**3/6)/hi>F(1,2100)
    assert (2*(lo*e-(hi*e)**3/6)-F(1,500))/(2*hi)>F(1,6000)
    print('PASS disk turning modes, 1588 integer Taylor checks, minimum locations',[p[1] for p in best])

# Exact Gaussian integers as ordered pairs. Series variable t=-ik/2.
# Basis coordinates multiply the zeroth component by sqrt(2), so the
# off-diagonal coefficients of the transport are now Gaussian integers.
def add(x,y):
    return (x[0]+y[0],x[1]+y[1])

def mul(x,y):
    a,b=x
    c,d=y
    return (a*c-b*d,a*d+b*c)

def scale(x,n):
    return (x[0]*n,x[1]*n)

def conj(x):
    return (x[0],-x[1])

def dot(x,y):
    ans=(0,0)
    for a,b in zip(x,y):
        ans=add(ans,mul(a,conj(b)))
    return ans

def step(z,v):
    # each entry in v is one column component
    w=[(0,0)]+v+[(0,0)]
    out=[add(mul(z,w[j+2]),mul(conj(z),w[j])) for j in range(len(v))]
    out[0]=scale(out[0],2)
    return out

def edge(z,col):
    # col[j] is j! times the coefficient of t^j
    out=[]
    for j in range(len(col)):
        val=[(0,0)]*len(col[0])
        for q in range(j+1):
            term=col[j-q]
            for _ in range(q):
                term=step(z,term)
            val=[add(x,scale(y,comb(j,q))) for x,y in zip(val,term)]
        out.append(val)
    return out

def test_polygon(vertices,N=9):
    # No truncation affects these orders: a product of j shifts travels <=j sites.
    edges=[(b[0]-a[0],b[1]-a[1]) for a,b in zip(vertices,vertices[1:]+vertices[:1])]
    area2=sum(x*dy-y*dx for (x,y),(dx,dy) in zip(vertices,edges))
    assert area2>0 and all(sum(v)==0 for v in zip(*edges))
    # At indices >N+1 every path of length <=N avoids the modified edge.
    # There the bilateral shifts commute and the closed product is identity.
    tr=[(0,0)]*N
    for p in range(N+4):
        size=p+N+4
        col=[[(0,0)]*size for j in range(N+1)]
        col[0][p]=(1,0)
        for z in edges:
            col=edge(z,col)
        if p>N+1:
            assert all(v==(0,0) for row in col[1:] for v in row)
        for j in range(N):
            # tr(V* dV/dt), written <V'e_p,Ve_p> using the diagonal metric.
            # Conjugating t changes its sign. Metric is diag(1/2,1,1,...).
            x=(0,0)
            for q in range(j+1):
                a,b=col[j-q+1],col[q]
                s=add(mul(a[0],conj(b[0])),scale(dot(a[1:],b[1:]),2))
                x=add(x,scale(s,(-1)**q*comb(j,q)))
            if p:
                assert all(v%2==0 for v in x)
                x=tuple(v//2 for v in x)
            tr[j]=add(tr[j],x)
    assert tr==[(0,0),(0,2*area2)]+[(0,0)]*(N-2),tr
    # For t=-ik/2, 4i A t dt/dk=-ikA.
    print('PASS trace derivative through degree',N-1,'for doubled area',area2)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    constants()
    commutator()
    chords()
    further_bounds()
    wedge()
    disk_check()
    for shape in [[(0,0),(3,0),(0,2)],[(0,0),(5,0),(5,2),(0,2)],
                  [(0,0),(2,-1),(4,1),(3,3),(-1,2)]]:
        test_polygon(shape)
