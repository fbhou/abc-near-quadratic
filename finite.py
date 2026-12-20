"""Directed bounds for selected finite profiles. Only integer and rational arithmetic.
Run using Python 3.9+. See the supplementary section of main.tex.
"""
from math import gcd, isqrt
from fractions import Fraction as Q
from functools import lru_cache
from check import check, log_bounds

S=10**16
P=500000

def ceil(x,y=1):
    return -((-x)//y)

def raw(n,d):
    # Return floor-rounded partial sum for S*log(n/d).
    check(d<=n<=2*d,"argument reduction")
    x,y=n-d,n+d
    v=S*x//y
    x,y=x*x,y*y
    a=0
    for k in range(1,41,2):
        a+=2*v//k
        v=v*x//y
    return a

L2=raw(2,1)
@lru_cache(None)
def prime_log(n):
    k=n.bit_length()-1
    a=k*L2+raw(n,1<<k)
    return a,a+100*(k+1)

@lru_cache(None)
def logs(x):
    x=Q(x)
    check(x>0,"positive log argument")
    if x<1:
        a,b=logs(1/x)
        return -b,-a
    n,d=x.numerator,x.denominator
    k=n.bit_length()-d.bit_length()
    if n<d<<k:k-=1
    a=k*L2+raw(n,d<<k)
    return Q(a,S),Q(a+100*(k+1),S)

def lo(x):return logs(x)[0]
def hi(x):return logs(x)[1]
def f(x,up):return x*logs(x)[up] if x else Q(0)

def primes(n):
    mask=bytearray(n+1)
    for i in range(2,isqrt(n)+1):
        if not mask[i]:mask[i*i::i]=bytes([1])*((n-i*i)//i+1)
    return [i for i in range(2,n+1) if not mask[i]]

def contact(n,L,w,S0,J,M,mass):
    # S0 is the sum of the two extra measures, M an upper bound on total mass.
    z=n*(L+1)
    exact=z<=P
    bound=min(z,P)
    shift=0
    reward=0
    area0=ceil(M*S)
    area1=ceil(S0*S)
    cols={j:ceil(a*S) for j,a in mass.items()}
    for p in primes(bound):
        l,u=prime_log(p)
        if n%p:
            # First complete interval begins at n*i0 + j.
            i0=(p+n//2)//n
            j=abs(p-n*i0)
            i1=min(L,(p-3)//2)
            if i0<=i1:
                check(j in cols and p>2*i1+1 and p<=n*i0+j and p>=5,"eligible shift")
                check(n*(i1+1)-j<=n*(p-1)//2,"shift support")
                # Count the first interval exactly. For the rest telescope
                # 1/((i+1/2)(i+3/2)) in place of 1/((i+a)(i+1-a)).
                part=S*(n-2*j)//((n*i0+j)*(n*(i0+1)-j))
                part+=S*(n-2*j)*4*(i1-i0)//(n*n*(2*i0+3)*(2*i1+3))
                reward+=l*part
        if exact:
            q=p
            while q<=z:
                if n%p==0:
                    area=ceil(area0,q)+(area1 if q<=n//2+w else 0)
                else:
                    area=ceil(area1,q)
                    for j in J:
                        a=q*j
                        t=(a+n//2)//n
                        jp=abs(a-n*t)
                        if t>L:continue
                        base=cols[jp] if not t else ceil(S*(n-2*jp)*(L+1-t),n*n*t*(L+1))
                        area+=min(ceil(cols[j],q),base)
                shift+=area*u
                q*=p
    if exact:
        c=Q(shift,S*S)
    else:
        c=M*(hi(z)+1)+2*S0*(n//2+w)*hi(2)
    return c,Q(reward,S*S)

def cut(n,L,w,v,k,display=True):
    w,v,k=map(Q,[w,v,k])
    b=n//2
    J=[j for j in range(1,b) if gcd(n,j)==1]
    g=len(J)
    factors=[p for p in primes(n) if n%p==0]
    check(n>=12 and n%6==0 and sum(b%p==0 for p in factors)>=2,"coefficient field")
    check(1<=w<=Q(b,3) and 0<v<w and L>=1,"width")
    dF=hi(n)-sum(lo(p)/(p-1) for p in factors)
    logfac=sum(hi(p)/(p-1) for p in factors)
    z=n*(L+1)
    def mu(r):return 2*r/(b*b-r*r)
    T,V=mu(w),mu(v)
    S0=T+V
    mass={}
    delta0=Q(0)
    C,d,tail,inf=Q(0),Q(0),Q(0),Q(0)
    gamma=Q(2415,1000)
    for j in J:
        a=Q(j,n)
        eta=1-2*a
        l,h,t=Q(1,n-j),Q(1,j),Q(1,n+j)
        mass[j]=h-l+eta*L/(n*(L+1))
        d+=(h-l)*a+eta/n*hi((L+1-a)/(1-a))
        tail+=(Q(1,2)-a)**2/(n*(L+1))
        inf+=eta/n*hi(L+1)*min(hi(2*n)+hi(L+1)/2,hi(4*n)+logfac)
        main=[(l,h,1)]
        if j==1:
            a1,a2=1/(b+w),1/(b+v)
            a3,a4=1/(b-v),1/(b-w)
            main=[(l,a1,1),(a1,a2,2),(a2,a3,3),(a3,a4,2),(a4,h,1)]
        for idx,(a1,a2,r) in enumerate(main):
            C+=Q(r*r,2)*(f(a2,1)-f(a1,0)-f(a2-a1,0)-gamma*(a2-a1))
            C+=Q(r,2)*(f(a2,1)-f(a1,0)-f(a2-t,0)+f(a1-t,1))
            for u,x,s in main[:idx]:
                C-=Q(r*s,2)*(f(a2-u,0)-f(a1-u,1)-f(a2-x,1)+f(a1-x,0))
        C+=eta/n*(1-gamma/2+Q(7,5)-lo(eta))
    M=sum(mass.values())+S0
    d+=S0/n
    inf+=M*hi(2)/2
    D=hi(2)*sum(Q(1,j) for j in J)/2+S0*hi(1+b+w)/2+S0**2*(b+w)/8
    cf,bonus=contact(n,L,w,S0,J,M,mass)
    equal=dF*(M+2*T+4*V)/2
    def triangle(y,log):
        return ((b-y-1)*mu(y)+log(b*b/(b*b-y*y)))/n
    dl=triangle(w,lo)+triangle(v,lo)-tail
    A=d+triangle(w,hi)+triangle(v,hi)
    bad=A*(hi(n)+hi(2))/2+S0*hi(n)+V*hi(2)
    const=inf+bad+(C+D+cf)/2+equal-bonus
    W=T*(1-Q(1,n))+V
    gap=dl-W/k
    check(gap>0 and const>0,"positive slack")
    bits=const//(gap*lo(2))+1
    check((1-Q(2,n))*bits*lo(2)>3*hi(2)+hi(n)+n*M/(2*g),"stability")
    if display:
        print(f"N {n} L {L} widths {w} {v} K {k} cutoff {bits}",
              "slack*10^12 >=",gap*10**12//1,"constant*10^6 <=",ceil(const*10**6))
    return bits

cases=[[30,30,"2.8","2.3","2.6"],
       [30,48,"2.4","2","2.5"],
       [30,80,"1.9","1.5","2.4"],
       [30,200,"1.4","1","2.3"],
       [30,300,"1.1","0.7","2.25"],
       [42,750,"1.4","0.9","2.2"],
       [60,1500,"1.6","1.1","2.15"],
       [90,5000,"1.6","1.1","2.1"],
       [210,40000,"2","1.6","2.05"],
       [420,640000,"1.6","1.1","2.02"],
       [840,5000000,"1.6","1.1","2.01"]]

def test():
    check(2*Q(S,41*3**41)*Q(9,8)<1,"log tail")
    check(hi(2)+sum(Q(1,x*x) for x in range(2,11))+Q(1,10)<Q(7,5),"auxiliary energy")
    for n in [2,3,17,37,53,113,121,256,511,8191,466049]:
        l,h=log_bounds(n)
        check(lo(n)<=l<=h<=hi(n),"log samples")
    for data in cases:cut(*data)

if __name__=="__main__":test()

