"""Extend a verified full-band witness in the fourth isolated OPE coordinate."""
from hashlib import sha256
from singlet_interval import (HERE, MODEL, Q, arb, acb, real, ball, json, sys, analytic_bound,
                             contracted, polynomials, scalar)


def extend(verified):
    path = HERE / verified["witness"]
    assert sha256(path.read_bytes()).hexdigest() == verified["witness_sha256"]
    data = json.loads(path.read_bytes())
    model_bytes = (MODEL/"fixed-point.json").read_bytes()
    assert sha256(model_bytes).hexdigest()=="7584e145708bab275751a909e3282a74071dcf80fc8e8401f04166517cef5418"
    model = json.loads(model_bytes)
    lo, hi = map(Q, verified["s"])
    assert (lo,hi)==(Q(5059,3353),Q(1267,839))
    assert verified["ratio_center"] == data["ratio_center"]
    radius = Q(verified["nuisance_radius"])
    center, h = (lo+hi)/2, (hi-lo)/2
    R, n = Q(1,20), 20
    dims = {k:ball(x,radius) for k,x in model["external_dimensions"].items()}
    ratios = [real(1) if i==1 else ball(x,radius) for i,x in enumerate(data["ratio_center"])]
    rows = model["rows"]
    degree = data["degree"]
    plus = {3,6,8,11,12,17,19,22}
    coord = [(r,k) for r in range(1,23) for k in range(0 if r in plus else 1,degree+1,2)]
    alpha = {key:real(Q(float.fromhex(x))) for key,x in zip(coord,data["alpha"],strict=True)}
    # The scan domain is exactly 1 <= r <= 5/2. All certificates use closed cells.
    ratios[3] = ball(Q(7,4),Q(3,4))
    dims["s"] = acb(ball(center,R),ball(0,R))
    M = analytic_bound(model,dims,ratios,alpha)
    err = M*real(2*R/(R-h)*(h/(2*(R-h)))**n)
    angles = [arb.pi()*real(Q(2*i+1,2*n)) for i in range(n)]
    origin=real(data["ratio_center"][3])
    samples=[]
    for theta in angles:
        dims["s"]=real(center)+real(h)*theta.cos()
        values=[]
        for x in (0,1,-1):
            ratios[3]=origin+real(x)
            values.append(contracted(dims,ratios,rows,model["isolated_index_maps_zero_based"],
                                     coord,alpha,degree,real,polynomials,scalar))
        zero,pos,neg=values
        samples.append((zero,(pos-neg)/2,(pos+neg)/2-zero))
    # DCT only in s. Each Chebyshev coefficient is a quadratic in r.
    cheb=[[sum(v[m]*(k*t).cos() for v,t in zip(samples,angles,strict=True))*
           (1 if k==0 else 2)/n for m in range(3)] for k in range(n)]
    runs=[]
    for i in range(100,250):
        a,b=real(Q(i,100))-origin,real(Q(i+1,100))-origin
        def bern(coeff):
            x,y,z=coeff
            return (x+y*a+z*a*a,x+y*(a+b)/2+z*a*b,x+y*b+z*b*b)
        values=[bern(c) for c in cheb]
        lower=min((values[0][j]-sum(abs(v[j]) for v in values[1:])-err).lower()
                  for j in range(3))
        if lower>0:
            if runs and runs[-1][1]==i:
                runs[-1][1]=i+1
                runs[-1][2]=min(runs[-1][2],lower)
            else:
                runs.append([i,i+1,lower])
    assert any(Q(i,100)<=Q(data["ratio_center"][3])<=Q(j,100) for i,j,_ in runs)
    return dict(witness=path.name,s=verified["s"],nuisance_radius=str(radius),
                ratio_intervals=[dict(lo=str(Q(i,100)),hi=str(Q(j,100)),isolated_lower=str(floor))
                                 for i,j,floor in runs],analytic_sup=str(M),uniform_remainder=str(err.upper()))


def prove(receipt):
    verified=json.loads(receipt.read_bytes())
    path=HERE/verified["witness"]
    radius=Q(verified["nuisance_radius"])
    result=extend(verified)
    result.update(base_replay=receipt.name,base_digest=sha256(receipt.read_bytes()).hexdigest())
    suffix="-"+str(radius).replace("/","_") if "spectrum_method" in verified else ""
    (HERE/(path.stem+"-ratio-intervals"+suffix+".json")).write_text(json.dumps(result,indent=2)+"\n")
    print(result,flush=True)


if __name__=="__main__":
    prove(HERE/sys.argv[1])
