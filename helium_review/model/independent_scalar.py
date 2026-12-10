"""Unequal external dimension differences, scalar V sector, rigorous rho majorant."""
from cidentity import *
from math import comb
from functools import lru_cache
sing=Q(7,10); gap=(sing-phi)/2; p_m=(phi+sing)/2
R=Q(1,4); cover=Q(1,5); N0=16; cutoff=420
def coefficients(D,A,B):
    # Columns theta^0..theta^3, coefficients ascending rho^j.
    X=D*(D-3); U=A+B; W=A*B
    M=(-32*(A*A+B*B)-80*A*B-20*(A+B))-2*X-2
    N=16*W-20*U+X-3
    F=16*W+4*U*X+X
    G=64*W*U-16*W+4*U*X
    return [[-X,-F,-G,G,F,X],[X-3,N,M,M,N,X-3],
            [arb(4),12*U+4,12*U,-12*U,-12*U-4,arb(-4)],
            [arb(-1),arb(-1),arb(2),arb(2),arb(-1),arb(-1)]]
def coeff_polys(D,A,B):
    LO=D.real.lower()
    a=coefficients(D,A,B)
    # indicial denominator equals n(n+D-1)(n+2D-3).
    den=[arb(N0)*(N0+LO-1)*(N0+2*LO-3),
         (N0+LO-1)*(N0+2*LO-3)+N0*(2*N0+3*LO-4),
         3*N0+3*LO-4,arb(1)]
    for i in range(4):
     v=sum((ar(R**j)*abs(sum((a[k][j]*comb(k,i)*(N0+D-j)**(k-i) for k in range(i,4)),arb(0))) for j in range(1,6)),arb(0))
     assert den[i]>v,(i,den[i],v)
    return a
def diagonalV(D,A,B):
    ax=coeff_polys(D,A,B)
    cc=[arb(1)]
    K=arb(1)
    for n in range(1,cutoff+1):
      if n==1:
        # Cancel the removable factor Delta-1 before evaluating.
        assert D.real>0
        cc.append(4*(A+B)+8*A*B/D)
        K=max(K,(abs(cc[-1])*ar(R)).upper())
        continue
      den=(n,n+D-1,n+2*D-3)
      assert all(abs(acb(x))>0 for x in den)
      acc=arb(0)
      for j in range(1,min(n,5)+1):
        T=n+D-j
        v=ax[0][j]+T*(ax[1][j]+T*(ax[2][j]+T*ax[3][j]))
        acc+=v*cc[n-j]
      for x in den:acc/=x
      cc.append(acc)
      if n<N0:K=max(K,(abs(cc[-1])*ar(R**n)).upper())
    assert K.is_finite()
    # Whole complex disk |z-1/2|<=1/32 has |rho|<1/5:
    # |z|<=17/32, Re sqrt(1-z)>=sqrt(15/32), and 17/32/(1+sqrt(15/32))^2<1/5.
    rho=z/(1+(1-z).sqrt())**2
    jet=zero
    for t in reversed(cc):jet=jet*rho+t
    f=(D*(4*rho).log()).exp()*jet
    assert abs(D.imag)<1 and D.real>0
    err=32*K*ar((cover/R)**(cutoff+1)/(1-cover/R))
    # |a-1|<=1/16, and real D>0 implies |(4*rho)^D|<=1.
    return S([f[i]+acb(arb(0,(err*16**i).upper()),arb(0,(err*16**i).upper())) for i in range(ctx.cap)])
def transverseV(D,A,B,spin=0,regular=False):
    g=A+B; h=A*B
    cAA=[a*a*(2-a)/4,(2-3*a)/4]
    cAB=[zero,-3*a*a+4*a,-one]
    cBB=[zero,a*a*(2-a),2-3*a]
    cA=[(-ar(Q(3,4))-g/2)*a*a,(-ar(Q(1,4))-g/2)*one]
    cB=[a*a*(2-a),(-3-2*g)*a]
    if spin==0:f=[diagonalV(D,A,B)]
    else:
        from cspinone import diagonal1
        f=[diagonal1(D,A,B,regular=regular,spin=spin)]
    eig=(D*(D-3)+spin*(spin+1))/2
    for j in (1,2):
      idx=j-1; acc=-(eig+h*a)*f[idx]
      for k,v in enumerate(f):
        for arr,dr,delta in [(cAA,v.derivative().derivative(),0),(cAB,k*v.derivative(),1),(cBB,k*(k-1)*v,2),(cA,v.derivative(),0),(cB,k*v,1)]:
          t=idx-k+delta
          if 0<=t<len(arr) and (delta==0 or k>=delta):acc+=arr[t]*dr
      f.append(-acc/(j*j*cB[0]))
    return f
def binom(p,n):
 out=acb(1)
 for i in range(n):out=out*(p-i)/(i+1)
 return out
def cross(f,p):
 return [sum((f[n-j]*binom(p,j)*(-1)**j*S([(-1)**i*binom(2*(p-j),i) for i in range(ctx.cap)]) for j in range(n+1)),zero)*(-p*arb(4).log()).exp() for n in range(3)]
