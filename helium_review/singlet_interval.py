"""Externally interpolated proof for one whole singlet interval with nuisance thickness."""
from math import comb
from hashlib import sha256
from box_replay import (HERE,MODEL,json,sys,Q,arb,acb,real,ball,polynomials,controls,scalar,principal_minors)
from flint import arb_mat,arb_poly,fmpq_mat,fmpq
from isolated_series import contracted


def identity(model,dims,coord,a):
    result=arb(0)
    for sec,r,i,j,tag,_,c,_ in model["rows"]:
        if sec!="0+":
            continue
        S=sum(dims[ch] for ch in tag)*real(Q(1,2))
        w=arb(1)
        for k in range(max(k for _,k in coord)+1):
            if (r,k) in a:
                result+=c*(1 if i==j else 2)*a[r,k]*w
            w*= (k-S)*real(Q(1,k+1))
    return result


def analytic_bound(model,dims,ratios,alpha):
    total=arb(0)
    seen={}
    for sec,r,i,j,tag,_,c,_ in model["rows"]:
        field={"0+":"s","1":"p","2+":"t"}.get(sec)
        if field is None:
            continue
        key=field,tag
        if key not in seen:
            di,dj,dk,dl=(acb(dims[x]) for x in tag)
            D=acb(dims[field])
            assert D.real>real("1/2")
            A,B=(dj-di)/2,(dk-dl)/2
            table=scalar.coeff_polys(D,A,B)
            cc=[acb(1),4*(A+B)+8*A*B/D]
            for n in range(2,scalar.N0):
                v=acb(0)
                for h in range(1,min(n,5)+1):
                    x=D+n-h
                    v+=cc[n-h]*(table[0][h]+x*(table[1][h]+x*(table[2][h]+x*table[3][h])))
                cc.append(v/(n*(n+D-1)*(n+2*D-3)))
            K=max((abs(v)*real(Q(1,4)**n)).upper() for n,v in enumerate(cc))
            # On |X|<=1/16: |rho|<1/5. Real parts of dj+dk and D are positive.
            S=(di+dj+dk+dl)/2
            assert (dj+dk).real>0
            pref=((S-dj-dk).real*arb(2).log()+(dj+dk).real*real(Q(17,16)).log()
                  +arb.pi()*(abs((dj+dk).imag)+abs(D.imag))).exp()
            seen[key]=5*K*pref
        ii=model["isolated_index_maps_zero_based"][sec]
        total+=abs(c)*(1 if i==j else 2)*abs(ratios[ii[i]]*ratios[ii[j]])*seen[key]*sum(
            abs(v)*16**k for (row,k),v in alpha.items() if row==r)
    assert total.is_finite()
    return total.upper()


def polynomial_spectrum(model,dims,coord,alpha,degree,center,h):
    # Represent s = center-h + 2h*u symbolically. The other dimensions are
    # independent real balls in every coefficient and 0 <= u <= 1.
    dims=dict(dims,s=arb_poly([real(center-h),real(2*h)]))
    weights=[[real(Q(comb(i,k),comb(degree,k))) for k in range(i+1)] for i in range(degree+1)]
    def bern(p):
        p=arb_poly(p)
        assert p.degree()<=degree
        return [sum(w*p[k] for k,w in enumerate(row)) for row in weights]
    identity_floor=min(v.lower() for v in bern(identity(model,dims,coord,alpha)))
    assert identity_floor>0
    floors=[None]*3
    count=0
    for key,m in controls(model,model["rows"],coord,alpha,degree,dims):
        b=[[bern(x) for x in row] for row in m]
        for i in range(degree+1):
            coeff=[[x[i] for x in row] for row in b]
            for j,v in enumerate(principal_minors(coeff)):
                assert v>0,(key,i,j,str(v))
                if floors[j] is None or v.lower()<floors[j]:
                    floors[j]=v.lower()
            count+=1
    return identity_floor,floors,count


def interpolated_spectrum(model,dims,coord,a,deg,center,h):
    rows=model["rows"]
    nodes=[Q(i,deg) for i in range(deg+1)]
    B=fmpq_mat([[fmpq(str(comb(deg,j)*t**j*(1-t)**(deg-j))) for j in range(deg+1)] for t in nodes])
    inverse=arb_mat(B.inv())
    cache=[]
    ids=[]
    for t in nodes:
        dims["s"]=real(center+(2*t-1)*h)
        cache.append(dict(controls(model,rows,coord,a,deg,dims)))
        ids.append([identity(model,dims,coord,a)])
    idfloor=min(v.lower() for v in (inverse*arb_mat(ids)).entries())
    assert idfloor>0,("identity",idfloor)
    floor=[None]*3
    count=0
    for key,mat in cache[0].items():
        n=len(mat)
        vals=arb_mat([[piece[key][i][j] for i in range(n) for j in range(n)] for piece in cache])
        bern=inverse*vals
        for u in range(deg+1):
            m=[[bern[u,i*n+j] for j in range(n)] for i in range(n)]
            for k,v in enumerate(principal_minors(m)):
                assert v>0,(key,u,k+1,str(v))
                if floor[k] is None or v.lower()<floor[k]:
                    floor[k]=v.lower()
            count+=1
    return idfloor,floor,count


def prove(path, center, h, nuisance, direct=False):
    proto=json.loads(path.read_bytes())
    raw=(MODEL/"fixed-point.json").read_bytes()
    assert sha256(raw).hexdigest()=="7584e145708bab275751a909e3282a74071dcf80fc8e8401f04166517cef5418"
    model=json.loads(raw)
    deg=proto["degree"]
    plus={3,6,8,11,12,17,19,22}
    coord=[(r,k) for r in range(1,23) for k in range(0 if r in plus else 1,deg+1,2)]
    a={k:real(Q(float.fromhex(x))) for k,x in zip(coord,proto["alpha"],strict=True)}
    rows=model["rows"]
    assert all((r in plus)==(sign=="+") for _,r,_,_,_,sign,_,_ in rows)
    dims={k:ball(x,nuisance) for k,x in model["external_dimensions"].items()}
    ratio_center=proto.get("ratio_center",model["fixed_OPE_direction"])
    assert len(ratio_center)==4 and Q(ratio_center[1])==1
    ratios=[real(1) if k==1 else ball(x,nuisance) for k,x in enumerate(ratio_center)]
    # Each spectral control entry and the identity are degree <= deg in s.
    spectrum=polynomial_spectrum if direct else interpolated_spectrum
    idfloor,floor,count=spectrum(model,dims,coord,a,deg,center,h)
    # For the isolated nonpolynomial action use Chebyshev interpolation and
    # the contour error formula on |s-center|=R. All nuisance intervals remain live.
    R=max(Q(1,20),4*h)
    dims["s"]=acb(ball(center,R),ball(0,R))
    M=analytic_bound(model,dims,ratios,a)
    count_nodes=20
    angles=[arb.pi()*real(Q(2*i+1,2*count_nodes)) for i in range(count_nodes)]
    values=[]
    for t in angles:
        dims["s"]=real(center)+real(h)*t.cos()
        values.append(contracted(dims,ratios,rows,model["isolated_index_maps_zero_based"],coord,a,
                                 deg,real,polynomials,scalar))
    c0=sum(values)/count_nodes
    variation=sum(abs(2*sum(v*(k*t).cos() for t,v in zip(angles,values,strict=True))/count_nodes)
                  for k in range(1,count_nodes))
    err=M*real(2*R/(R-h)*(h/(2*(R-h)))**count_nodes)
    isofloor=(c0-variation-err).lower()
    assert isofloor>0,("isolated",str(c0),str(variation),str(err))
    return dict(witness=path.name,witness_sha256=sha256(path.read_bytes()).hexdigest(),s=[str(center-h),str(center+h)],
                ratio_center=ratio_center,nuisance_radius=str(nuisance),identity_lower=str(idfloor),isolated_lower=str(isofloor),
                minor_lower=list(map(str,floor)),matrix_controls=count,chebyshev_nodes=count_nodes,
                analytic_radius=str(R),analytic_sup=str(M),uniform_remainder=str(err.upper()))


if __name__=="__main__":
    path=HERE/sys.argv[1]
    center,h,nuisance=map(Q,sys.argv[2:5])
    assert sys.argv[5:] in ([],["--direct"])
    res=prove(path,center,h,nuisance,direct=bool(sys.argv[5:]))
    if sys.argv[5:]:
        res["spectrum_method"]="direct polynomial Bernstein conversion"
    name=f"interval-{center}-{h}-{nuisance}".replace("/","_")+".json"
    if "ratio_center" in json.loads(path.read_bytes()):
        name=path.stem+"-"+name
    (HERE/name).write_text(json.dumps(res,indent=2)+"\n")
    print(res,flush=True)
