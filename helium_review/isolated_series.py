"""Contract the diagonal Taylor functional before summing the scalar radial recurrence."""
from fractions import Fraction as Q
from flint import acb, arb


def contracted(dims, ratios, rows, index, coords, alpha, degree, real, polynomials, sc):
    rho = 3-2*arb(2).sqrt()
    q = 4*rho
    operators = {"0+":"s","1":"p","2+":"t"}
    weights = {}
    for sec,r,i,j,tag,_,c,_ in rows:
        if sec not in operators:
            continue
        coef = c*(1 if i==j else 2)*ratios[index[sec][i]]*ratios[index[sec][j]]
        w = weights.setdefault((operators[sec],tag),[arb(0) for _ in range(degree+1)])
        for row,k in coords:
            if row==r:
                w[k] += coef*alpha[row,k]
    result = arb(0)
    for (field,tag),weights_k in weights.items():
        i,j,k,l = (dims[ch] for ch in tag)
        D = dims[field]
        A,B = (j-i)/2,(k-l)/2
        ax = sc.coeff_polys(acb(D),acb(A),acb(B))
        ax = [[acb(v).real for v in row] for row in ax]
        jets = polynomials(j+k,D,1,degree)
        act = [sum(weights_k[k]*jets[k][h] for k in range(h,degree+1)) for h in range(degree+1)]
        # Work with c_n*rho_*^n; the same recurrence certificate bounds the rest by K*q^n.
        terms = [arb(1),rho*(4*(A+B)+8*A*B/D)]
        K = max(arb(1),(abs(terms[1])/q).upper())
        rpow = [rho**j for j in range(6)]
        cutoff = 200
        for n in range(2,cutoff+1):
            v=arb(0)
            for h in range(1,min(5,n)+1):
                t=n+D-h
                num=ax[0][h]+t*(ax[1][h]+t*(ax[2][h]+t*ax[3][h]))
                v += terms[n-h]*rpow[h]*num
            den = n*(n+D-1)*(n+2*D-3)
            assert den>0
            terms.append(v/den)
            if n<sc.N0:
                K=max(K,(abs(terms[-1])/q**n).upper())
        action = arb(0)
        for n,v in enumerate(terms):
            poly = arb(0)
            for coef in reversed(act):
                poly = poly*n+coef
            action += v*poly
        error = arb(0)
        for h,coef in enumerate(act):
            step = q*real(Q(cutoff+2,cutoff+1))**h
            assert step<1
            error += abs(coef)*(cutoff+1)**h/(1-step)
        error *= K*q**(cutoff+1)
        pref = ((sum(dims[ch] for ch in tag)/2-j-k)*arb(2).log()+D*(4*rho).log()).exp()
        result += pref*(action+arb(0,error.upper()))
    return result
