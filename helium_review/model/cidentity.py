from flint import arb, acb, acb_series as S, fmpq as Q, ctx
from pathlib import Path
import hashlib, json
ctx.prec=384; ctx.cap=25
zero=S([0]);one=S([1]);a=S([1,1]);z=a/2
phi=Q(519,1000)
def ar(q):
 q=Q(q);return arb(str(q.numerator))/arb(str(q.denominator))
def falling(p,n):
 r=Q(1)
 for j in range(n):r=r*(p-j)/(j+1)
 return r
def rising(p,n):
 r=Q(1)
 for j in range(n):r=r*(p+j)/(j+1)
 return r
def powm(p):return S([ar((-1)**i*falling(p,i)) for i in range(ctx.cap)])
def interval(lo,hi):return ar((lo+hi)/2)+arb(0,ar((hi-lo)/2).upper())

