"""Rational checks for the near-quadratic estimate and example cutoffs."""
from fractions import Fraction as Q
from math import comb, gcd, floor, prod

def check(condition, msg):
    if not condition:
        raise ArithmeticError(msg)

def log_unit(x):
    x=Q(x)
    check(1<=x<=2,"log argument")
    y=(x-1)/(x+1)
    a=2*sum(y**j/j for j in range(1,50,2))
    return a,a+2*y**51/(51*(1-y*y))

def log_bounds(n):
    k=n.bit_length()-1
    l,u=log_unit(Q(n,2**k))
    a,b=log_unit(2)
    return l+k*a,u+k*b

def verify():
    l2,u2=log_bounds(2)
    s=log_bounds(12)[0]
    check(s>2 and 1+Q(1,2)*(s-l2)+Q(2,35)<s,"mass")
    check(1+Q(37,70)+Q(1,16)<Q(8,5),"center and tail")
    check(2+u2/s<Q(23,10),"height cost")
    check(18+(1+u2/4)/s<Q(37,2),"energy cost")
    check(2+Q(2,35)/s<Q(21,10),"bad primes")
    check(Q(23,10)+Q(37,2)+Q(21,10)<24,"total cost")
    cases=0
    for n in (12,24,36,48,60,72):
        for j in range(1,n//2):
            if gcd(n,j)!=1:
                continue
            for i in range(7):
                p=[comb(i,k)*prod(n*r-j for r in range(i-k+1,i+1))*
                   prod(n*r+j for r in range(k+1,i+1)) for k in range(i+1)]
                t=[sum(c*(comb(n*k+j,q)-comb(n*(i-k),q)) for k,c in enumerate(p))
                   for q in range(2*i+2)]
                check(t[:-1]==[0]*(2*i+1) and t[-1]!=0,"contact")
                check(sum(p)<=(2*n*(i+1))**i,"height")
                cases+=1
    print("Scalar checks passed. Polynomial spot checks:",cases)

def threshold(n,k):
    check(n>0 and n%12==0 and k>2,"input")
    coeff=Q(1,2)-Q(8,5*n)
    slack=coeff-(1-Q(1,n))/k
    if slack<=0:return None
    return floor(3*(n*n-4)*log_bounds(n)[1]**2/(slack*log_bounds(2)[0]))+1

examples=[("2.5",24),("2.25",36),("2.1",72),("2.05",132),
          ("2.01",636),("2.001",6384)]

if __name__=="__main__":
    verify()
    for k,n in examples:
        print("K",k,"N",n,"sufficient log2(c) >=",threshold(n,Q(k)))

