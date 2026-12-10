"""Solver-free verification of a mixed O(2) radial-state certificate on a rational box."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from hashlib import sha256
import json
import sys

from flint import acb, arb, fmpq
from finite_ray import principal_minors
if not __debug__:
    raise RuntimeError("Replay requires ordinary Python assertions.")

HERE = Path(__file__).resolve().parent
MODEL = HERE / "model"
sys.path.insert(0,str(MODEL))
import independent_scalar as scalar


def real(q):
    q = Q(q)
    return arb(fmpq(q.numerator,q.denominator))


def ball(q, radius):
    return real(q) + arb(0, real(radius).upper())


def polynomials(total, E0, step, degree):
    # H'/H = -total/(1-X) + sqrt(2) E / ((1+X) sqrt(1-X)).
    # Ascending powers of u in E=E0+step*u.
    root = arb(2).sqrt()
    coeff = [root*real(sum((-1)**(i-j)*Q(comb(2*j,j),4**j) for j in range(i+1)))
             for i in range(degree)]
    p = [[arb(1)]]
    for k in range(1,degree+1):
        row = [arb(0)]*(k+1)
        for i in range(k):
            for h,x in enumerate(p[k-i-1]):
                row[h] += (coeff[i]*(E0 if isinstance(E0,arb) else real(E0))-total)*x
                row[h+1] += coeff[i]*real(step)*x
        p.append([x*real(Q(1,k)) for x in row])
    return p


def controls(model,rows,coords,alpha,degree,dims):
    # Independently group the nine radial measures by charge and orbital parity.
    sectors = {"0+/even":3,"0-/odd":2,"1/even":3,"1/odd":2,"2+/even":3,
               "2-/odd":2,"3/even":1,"3/odd":2,"4/even":3}
    tags = {row[4] for row in rows}
    totals = {tag:sum(dims[ch] for ch in tag)*real(Q(1,2)) for tag in tags}
    def objective(row, p):
        return [sum(alpha[row,k]*p[k][i] for r,k in coords if r==row and k>=i)
                for i in range(degree+1)]
    for label,gap in sectors.items():
        sec,parity = label.split("/")
        n = len(model["operator_basis"][sec])
        knots = [Q(gap)+x for x in (0,Q(1,2),2,5,12,32)]
        for i,left in enumerate(knots):
            width = knots[i+1]-left if i+1<len(knots) else 1
            kernel = {tag:polynomials(totals[tag],left,width,degree) for tag in tags}
            power = [[[arb(0) for _ in range(n)] for _ in range(n)] for _ in range(degree+1)]
            for s,r,a,b,tag,_,c,alt in rows:
                if s!=sec:
                    continue
                scale = -c if parity=="odd" and alt else c
                for j,x in enumerate(objective(r,kernel[tag])):
                    power[j][a][b] += scale*x
                    power[j][b][a] = power[j][a][b]
            for j in range(degree+1):
                if i+1<len(knots):
                    w = [real(Q(comb(j,h),comb(degree,h))) for h in range(j+1)]
                    m = [[sum(v*power[h][a][b] for h,v in enumerate(w)) for b in range(n)] for a in range(n)]
                else:
                    m = power[j]
                yield (label,left,j),m


def replay(path, radius, singlet_radius=None):
    data = json.loads(path.read_bytes())
    model_bytes = (MODEL / "fixed-point.json").read_bytes()
    assert sha256(model_bytes).hexdigest()=="7584e145708bab275751a909e3282a74071dcf80fc8e8401f04166517cef5418"
    model = json.loads(model_bytes)
    center = dict(model["external_dimensions"],s=data["s"])
    singlet_radius = radius if singlet_radius is None else singlet_radius
    dims = {k:ball(q,singlet_radius if k=="s" else radius) for k,q in center.items()}
    ratios = [ball(q,radius) if i!=1 else real(1) for i,q in enumerate(model["fixed_OPE_direction"])]
    degree = data["degree"]
    plus = {3,6,8,11,12,17,19,22}
    coords = [(r,k) for r in range(1,23) for k in range(0 if r in plus else 1,degree+1,2)]
    alpha = {rk:real(Q(float.fromhex(v))) for rk,v in zip(coords,data["alpha"],strict=True)}
    rows = model["rows"]
    for _,r,_,_,_,sign,_,_ in rows:
        assert (r in plus) == (sign=="+")
    totals = {row[4]:sum(dims[ch] for ch in row[4])/2 for row in rows}
    smallest = [None]*3
    checked = 0
    for key,m in controls(model,rows,coords,alpha,degree,dims):
        for k,v in enumerate(principal_minors(m)):
            assert v>0, (key,k+1,str(v))
            if smallest[k] is None or v.lower()<smallest[k]:
                smallest[k]=v.lower()
        checked += 1
    identity, isolated = arb(0),arb(0)
    cache = {}
    for sec,r,a,b,tag,_,c,_ in rows:
        field = {"0+":"s","1":"p","2+":"t"}.get(sec)
        if field is None:
            continue
        i,j,k,l = [dims[ch] for ch in tag]
        if (field,tag) not in cache:
            # Full isolated scalar block, with the independent scalar
            # recurrence's certified disk remainder on every Taylor coefficient.
            raw = scalar.diagonalV(acb(dims[field]),acb((j-i)/2),acb((k-l)/2))
            pref = (arb(2).log()*(totals[tag]-j-k)).exp()
            coeffs = [arb(1)]
            for h in range(1,degree+1):
                coeffs.append(coeffs[-1]*(h-1-j-k)/h)
            cache[field,tag] = [pref*sum(coeffs[h]*raw[v-h].real for h in range(v+1))
                                for v in range(degree+1)]
        coupling = model["isolated_index_maps_zero_based"][sec]
        action = sum(alpha[r,h]*cache[field,tag][h] for row,h in coords if row==r)
        mult = c if a==b else 2*c
        isolated += mult*ratios[coupling[a]]*ratios[coupling[b]]*action
        if sec=="0+":
            unit = [arb(1)]
            for h in range(1,degree+1):
                unit.append(unit[-1]*(h-1-totals[tag])/h)
            identity += mult*sum(alpha[r,h]*unit[h] for row,h in coords if row==r)
    from isolated_series import contracted
    alternative = contracted(dims,ratios,rows,model["isolated_index_maps_zero_based"],coords,alpha,
                             degree,real,polynomials,scalar)
    assert isolated.overlaps(alternative), (str(isolated),str(alternative))
    isolated = isolated.intersection(alternative)
    assert identity>0 and isolated>0, (str(identity),str(isolated))
    result = dict(witness=path.name,sha256=sha256(path.read_bytes()).hexdigest(),center=center,
                  ratio_center=model["fixed_OPE_direction"],radius=str(radius),singlet_radius=str(singlet_radius),
                  matrix_controls=checked,minor_lower=list(map(str,smallest)),identity=str(identity),
                  isolated=str(isolated),isolated_lower=str(isolated.lower()))
    print(result,flush=True)
    return result


if __name__=="__main__":
    path = HERE / sys.argv[1]
    result = replay(path,Q(sys.argv[2]),Q(sys.argv[3]) if len(sys.argv)>3 else None)
    path.with_suffix(".verified.json").write_text(json.dumps(result,indent=2)+"\n")
