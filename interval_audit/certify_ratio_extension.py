"""Rigorous additional isolated-action domains for the two submitted witnesses.

Run the original replay_shuttle.py first for identity and nonisolated spectrum.
This script proves the new isolated-action inequalities, with coefficientwise
complex-contour errors valid also on an unbounded OPE-ratio half-line.

Requires python-flint==0.9.0. No optimization; no original packet modifications.
"""
import argparse
from pathlib import Path
from hashlib import sha256

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('packet',nargs='?',type=Path,default=Path(__file__).resolve().parent.parent/'helium_review')
p.add_argument('--output',type=Path,default=Path(__file__).resolve().parent/'ratio-extension-results.json')
args=p.parse_args()
import sys
sys.path.insert(0,str(args.packet.resolve()))
from singlet_interval import Q,arb,acb,real,ball,json,analytic_bound,contracted,polynomials,scalar

assert scalar.ctx.prec>=384
raw=(args.packet/'model/fixed-point.json').read_bytes()
model_digest=sha256(raw).hexdigest()
assert model_digest=='7584e145708bab275751a909e3282a74071dcf80fc8e8401f04166517cef5418'
model=json.loads(raw)
assert model['external_dimensions']['p']=='32443/62500'
assert model['external_dimensions']['t']=='123629/100000'
assert model['scalar_lower_bounds_after_isolated']=={'0+':'3','1':'3','2+':'3','3':'1','4':'3'}
lo,hi=Q(5059,3353),Q(1267,839)
center,h=(lo+hi)/2,(hi-lo)/2
radius=Q(1,10**7)
R=Q(1,20);N=20
eta=real(2*R/(R-h)*(h/(2*(R-h)))**N)
angles=[arb.pi()*real(Q(2*i+1,2*N)) for i in range(N)]
rows=model['rows'];index=model['isolated_index_maps_zero_based']
plus={3,6,8,11,12,17,19,22}
assert all((r in plus)==(sign=='+') for _,r,_,_,_,sign,_,_ in rows)
witnesses=[
 ('shuttle-ope-7_5-d11.json','48ca74169b2d5ba5fd8dab6ff4f29b7c6e1309af4f7c1c0d7e355a6252b3ed37',Q(7,5),'finite'),
 ('shuttle-ope-11_5-d11.json','53db26a4688d484ccc8ada2f91722d76a8303cdd0bd923518112059fd8d15076',Q(11,5),'ray'),
]
results=[]
for name,digest,origin,kind in witnesses:
 raw=(args.packet/name).read_bytes();assert sha256(raw).hexdigest()==digest
 data=json.loads(raw);assert data['degree']==11
 assert data['ratio_center'][:3]==['121/100','1','91/50']
 degree=data['degree']
 coord=[(r,k) for r in range(1,23) for k in range(0 if r in plus else 1,degree+1,2)]
 alpha={key:real(Q(float.fromhex(x))) for key,x in zip(coord,data['alpha'],strict=True)}
 dims={k:ball(x,radius) for k,x in model['external_dimensions'].items()}
 ratios=[real(1) if i==1 else ball(x,radius) for i,x in enumerate(data['ratio_center'])]
 # q(s,x)=c0(s)+c1(s)*x+c2(s)*x^2, x=r-origin.
 # Bound each coefficient function separately on the s contour, using exact
 # quadratic reconstruction from x=0,+1,-1. These bounds, and their resulting
 # interpolation errors, remain valid when x is arbitrarily large.
 dims['s']=acb(ball(center,R),ball(0,R))
 point_sup=[]
 for x in (0,1,-1):
  ratios[3]=real(origin+x)
  point_sup.append(analytic_bound(model,dims,ratios,alpha))
 m0,mp,mm=point_sup
 coeff_sup=[m0,(mp+mm)/2,(mp+mm)/2+m0]
 coeff_err=[eta*m for m in coeff_sup]
 samples=[]
 for theta in angles:
  dims['s']=real(center)+real(h)*theta.cos()
  values=[]
  for x in (0,1,-1):
   ratios[3]=real(origin+x)
   values.append(contracted(dims,ratios,rows,index,coord,alpha,degree,real,polynomials,scalar))
  zero,pos,neg=values
  samples.append((zero,(pos-neg)/2,(pos+neg)/2-zero))
 cheb=[[sum(v[m]*(k*t).cos() for v,t in zip(samples,angles,strict=True))*(1 if k==0 else 2)/N
        for m in range(3)] for k in range(N)]
 coeff_lower=[(cheb[0][j]-sum(abs(v[j]) for v in cheb[1:])-coeff_err[j]).lower() for j in range(3)]
 coeff_upper=[(cheb[0][j]+sum(abs(v[j]) for v in cheb[1:])+coeff_err[j]).upper() for j in range(3)]
 result=dict(witness=name,witness_sha256=digest,ratio_origin=str(origin),
             singlet_band=[str(lo),str(hi)],nuisance_radius=str(radius),
             contour_radius=str(R),chebyshev_nodes=N,
             coefficient_contour_bounds=[str(x.upper()) for x in coeff_sup],
             coefficient_interpolation_errors=[str(x.upper()) for x in coeff_err],
             coefficient_lower=[str(x) for x in coeff_lower],coefficient_upper=[str(x) for x in coeff_upper])
 if kind=='finite':
  # For the shifted interval [a,b]=[-7/5,0], the quadratic Bernstein
  # controls use the three rows below. Centering at the tight endpoint
  # avoids losing its positivity to interval-dependency cancellation.
  a,b=real(-Q(7,5)),real(0)
  weights=[[real(1),a,a*a],[real(1),(a+b)/2,a*b],[real(1),b,b*b]]
  lower=[];errors=[]
  for w in weights:
   cs=[sum(w[j]*c[j] for j in range(3)) for c in cheb]
   e=sum(abs(w[j])*coeff_err[j] for j in range(3))
   lower.append((cs[0]-sum(abs(c) for c in cs[1:])-e).lower())
   errors.append(e.upper())
  assert all(v>0 for v in lower),list(map(str,lower))
  result.update(proved_ratio_domain={'lo':'0','hi':'7/5'},
                bernstein_control_lower=list(map(str,lower)),bernstein_control_errors=list(map(str,errors)),
                isolated_uniform_lower=str(min(lower)),
                argument='Positive degree-two Bernstein controls on the closed interval [0,7/5].')
 else:
  assert all(v>0 for v in coeff_lower),list(map(str,coeff_lower))
  result.update(proved_ratio_domain={'lo':'11/5','hi':'+infinity'},
                isolated_uniform_lower=str(coeff_lower[0]),
                argument='All three true power coefficients in x=r-11/5 are positive uniformly; x>=0.')
 results.append(result)
 print('Verified isolated extension',name,result['proved_ratio_domain'],result['isolated_uniform_lower'],flush=True)
receipt=dict(scope='Supplementary isolated-action certificate; combine with original replay identity and spectrum proof.',
             model_sha256=model_digest,exterior_centers={'p':'32443/62500','t':'123629/100000','sss/pps':'121/100','tts/pps':'91/50'},
             closed_coordinate_radius=str(radius),scalar_gaps=model['scalar_lower_bounds_after_isolated'],certificates=results)
args.output.write_text(json.dumps(receipt,indent=2)+'\n')
print('Saved',str(args.output),flush=True)
