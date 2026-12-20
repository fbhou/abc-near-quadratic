"""Independent small-index checks of the prime and embedding calculations.
The proofs of the full statements are in main.tex.
"""
from fractions import Fraction as F
from math import comb, prod, gcd, factorial
from finite import check, contact, hi, lo, primes, cases

def strip(t,n):
    while gcd(t,n)>1:
        t//=gcd(t,n)
    return t

def row(n,j,i):
    d=strip(factorial(i),n)
    a=[comb(i,k)*prod(n*x-j for x in range(i-k+1,i+1))*
       prod(n*x+j for x in range(k+1,i+1)) for k in range(i+1)]
    check(all(x%d==0 for x in a),"content")
    check(sum(a)==n**i*factorial(2*i)//factorial(i),"binomial identity")
    return [x//d for x in a]

def overlap(x,y,q):
    a=b=0
    total=F(0)
    while a<len(x) and b<len(y):
        l,h=x[a]
        r,s=y[b]
        i,j=max(l,q*r),min(h,q*s)
        if i<j:total+=1/i-1/j
        if h<=q*s:a+=1
        else:b+=1
    return total

def test(n,L,w,v,K):
    b=n//2
    w,v=F(w),F(v)
    J=[j for j in range(1,b) if gcd(j,n)==1]
    bands={j:[[(F(n*i+j),F(n*(i+1)-j)) for i in range(L+1)]] for j in J}
    bands[1].extend([[(b-r,b+r)] for r in (w,v)])
    S=sum(1/(b-r)-1/(b+r) for r in (w,v))
    cols={j:F(1,j)-F(1,n-j)+F((n-2*j)*L,n*n*(L+1)) for j in J}
    computed,bonus=contact(n,L,w,S,J,sum(cols.values())+S,cols)
    first=second=F(0)
    rows={}
    count=paircount=0
    for p in primes(n*(L+1)):
        mod=strip(n,p)
        q=p
        while q<n*(L+1):
            for j in J:
                matched=[k for k in J if (q*j-k)%mod==0 or (q*j+k)%mod==0]
                check(len(matched)>0,"component")
                for k in matched:
                    paircount+=1
                    first+=sum(overlap(x,y,q) for x in bands[k] for y in bands[j])*hi(p)/len(matched)
            q*=p
        if n%p==0:continue
        a=(p+b)//n
        j=abs(p-a*n)
        sign=1 if p>a*n else -1
        for i in range(a,min(L,(p-3)//2)+1):
            if (j,i) not in rows:rows[j,i]=row(n,j,i)
            r=rows[j,i]
            left=[(n*k+j,c%p) for k,c in enumerate(r) if c%p]
            right=[(n*k+sign*p,c%p) for k,c in enumerate(r[::-1]) if c%p]
            check(left==right,"Laurent congruence")
            count+=1
            l,h=bands[j][0][i]
            second+=lo(p)*(1/l-1/h)
    check(first<=computed,"contact upper bound")
    check(second>=bonus,"bonus lower bound")
    print("N",n,"L",L,"aligned embedding/shift pairs",paircount,
          "polynomial congruences",count,"contact and bonus enclosures passed.")

if __name__=="__main__":
    for n,L,w,v,k in cases[:2]+cases[5:8]:
        test(n,min(L,48),w,v,k)

