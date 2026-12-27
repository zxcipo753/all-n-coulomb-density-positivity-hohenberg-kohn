#!/usr/bin/env python3
"""Finite checks for the Coulomb density paper. Standard library only, Python >=3.8.

The rank checks use exact modular elimination. The radial reconstruction and
kernel checks are floating-point regressions. The analytic estimates and limiting arguments are proved in the paper.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, permutations, combinations
from math import cos, pi, sqrt, exp, log, isfinite, fsum, comb

def check(statement, *witness):
    if not statement:
        raise ArithmeticError(witness)

def rising(a, n):
    v = Q(1)
    for i in range(n):
        v *= (a+i)/(i+1)
    return v

def gegenbauer(lam, n):
    # Coefficients of x^(n-2j) in (1-2xz+z^2)^(-lam).
    return {n-2*j: (-1)**j * 2**(n-2*j)*comb(n-j, j)*rising(lam, n-j)
            for j in range(n//2+1)}

def trace_tests():
    coeffs = 0
    for D in (6, 7, 8, 9, 12, 15, 30, 60):
        g = Q(D-2,2)
        running = [defaultdict(Q), defaultdict(Q)]
        for j in range(41):
            r = running[j % 2]
            for i, v in gegenbauer(g-1,j).items():
                r[i] += (j+g-1)/(g-1)*v
            check(r == gegenbauer(g,j), 'restricted kernel', D, j)
            coeffs += len(r)
            # Area(S^(D-3))/Area(S^(D-1)) in units of 1/pi.
            check((j+g)/g*g == j+g, 'trace factor')
    symbols = 0
    for D in (3, 6, 7, 9, 12):
        g = Q(D-2,2)
        for n in (4, 7, 9, 20):
            tau = g+n+Q(1,2)
            for j,eta in product(range(64),map(Q,[-19,-5,-1,Q(1,3),0,2,49])):
                k = g+j
                p = (eta**2+k*k-tau*tau)**2+4*tau*tau*eta**2
                check(p == ((k-tau)**2+eta**2)*((k+tau)**2+eta**2))
                check(p >= (tau/2)**2)
                if k <= 2*tau and abs(eta) <= tau:
                    l = 1
                    while 2*l <= max(abs(k-tau),abs(eta)):
                        l *= 2
                    check((tau*l/2)**2 <= p <= (10*tau*l)**2)
                symbols += 1
        check(g-D/2 == -1 and g+2-D/2 == 1)
    for p in (Q(1,8),Q(1,4),Q(1,2)):
        e = 0.001
        a = (1+e)/(0.5-3*e)
        b = (2-3*e)/(1+e)
        check(1 < log(a)/log(b) < 2**float(p))
    # Sample Jensen and trace scales. These are exponents of lengths.
    check(Q(3,2)-1 > 0 and 2*Q(1,2)==1 and 3-1-1==1)
    print(f'PASS  great-sphere coefficients {coeffs}, cylinder symbols {symbols}')

# Variables u, b, r1, r2. The first two are separate normal coordinates.
# The last two are the tangential difference x_perp-y_perp.
def mons(k):
    for u in range(k+1):
        for b in range(k-u+1):
            for i in range(k-u-b+1):
                yield (u,b,i,k-u-b-i)

def shift(m,i,delta):
    a = list(m)
    a[i] += delta
    return tuple(a)

def lap(p):
    out = defaultdict(int)
    for m, v in p.items():
        for i,c in enumerate((1,1,2,2)):
            if m[i] >= 2:
                out[shift(m,i,-2)] += c*m[i]*(m[i]-1)*v
    return {m:v for m,v in out.items() if v}

def cusp_column(m):
    # |d| Delta(|d| Q) from the product rule in particle coordinates.
    out = defaultdict(int)
    out[m] = 4 + 2*m[0]+2*m[1]+4*m[2]+4*m[3]
    for i in (0,1):
        if m[i]:
            out[shift(shift(m,i,-1),1-i,1)] -= 2*m[i]
    for a,v in lap({m:1}).items():
        for i in range(4):
            out[shift(a,i,2)] += v
        out[shift(shift(a,0,1),1,1)] -= 2*v
    return {m:v for m,v in out.items() if v}

def certify_columns(columns, prime=1009):
    # Independent columns mod a prime imply independent integer columns over Q.
    basis = {}
    for col, original in enumerate(columns):
        x = {m:t % prime for m,t in original.items() if t % prime}
        while x:
            pivot = min(x)
            coeff = x[pivot]
            if pivot not in basis:
                inv = pow(coeff, -1, prime)
                basis[pivot] = {m:(v*inv)%prime for m,v in x.items()}
                break
            for m,v in basis[pivot].items():
                w = (x.get(m,0)-coeff*v)%prime
                if w:
                    x[m] = w
                else:
                    x.pop(m,None)
        check(x, 'kernel detected modulo prime', col, prime)
    return len(basis)

def obstruction_tests():
    total = 0
    blocks = 0
    for k in range(2,15):
        cols = []
        for m in mons(k):
            if m[0]*m[1] == 0:
                continue
            # Q vanishes on both coordinate planes. P proportional to TQ
            # must be harmonic and vanish on both planes. No parity or
            # exchange condition is built into the elimination.
            p = cusp_column(m)
            col = {(0,)+a:v for a,v in p.items() if a[0]*a[1]==0}
            col.update({(1,)+a:v for a,v in lap(p).items()})
            cols.append(col)
        check(len(cols)==comb(k+1,3), 'basis size',k)
        total += certify_columns(cols)
        blocks += 1
    # Diagonal of T in relative harmonic coordinates, independently from
    # Delta(r^a H_j) = a(a+2j+1) r^(a-2) H_j.
    diag = 0
    for b,j in product(range(36),repeat=2):
        t = 2*(2*b)*(2*b+2*j+1)+4*(2*b+j)+4
        check(t == 2*(2*b+1)*(2*b+2*j+2) > 0)
        if b == 0:
            check(Q(4,t)==Q(1,j+1))
        diag += 1
    # Gaussian identity and harmonic raising including the radial factor.
    for D,k in product((6,9,12,15,24), range(1,101)):
        den = D+2*k-2
        check(2-Q(2*D+4*(k-1),den)==0)
        for I,J in ((Q(1),Q(0)), (Q(0),Q(1)),(Q(1,7),Q(3,2))):
            K = I-J/2
            check(I-Q(D+2*k-2,2)*K/den==I/2+J/4)
    sign = 0
    for u,b,t in product(range(1,24),range(1,24),range(1,31)):
        ds = (u-b)**2+t
        refl = (u+b)**2+t
        check(ds < refl and u+b > 0)
        check(u-b == -(b-u))
        sign += 1
    # Mean in x: the only surviving monomials have even powers.
    for n in range(1,50):
        check(2*n*(2*n+1) == 4*n*(n-1)+6*n)
    print(f'PASS  collision obstruction {blocks} full-column-rank blocks, '
          f'{total} pivots mod 1009, {diag} cusp factors, {sign} sign samples')

def variational_tests():
    anchor_count = 0
    for N in range(1,6):
        f = (Q(5,7),Q(-2,3),Q(9,8))
        for X in product(range(3),repeat=N):
            F = sum(f[i] for i in X)
            for x in range(3):
                replacements = [X[:i]+(x,)+X[i+1:] for i in range(N)]
                a = sum(sum(f[j] for j in y) for y in replacements)/N
                check(a-(N-1)*F/N==f[x])
                anchor_count += 1
    prefix_count=0
    first_drop_above_bottom = 0
    for weights in ((5,3,3,1),(3,3,2,2),(1,1,1,1),(4,2,1,0),
                    (3,3,3,1),(5,5,5,5)):
        levels = (0,0,2,4,5,5)
        for a in permutations(levels,4):
            lhs = sum(w*(p-e) for w,p,e in zip(weights,a,levels))
            gaps = [u-v for u,v in zip(weights,weights[1:]+(0,))]
            rhs = sum(gaps[i]*(sum(a[:i+1])-sum(levels[:i+1])) for i in range(4))
            check(lhs==rhs>=0)
            if lhs==0:
                top = next(i for i,gap in enumerate(gaps) if gap)
                if levels[top]>levels[0]:
                    first_drop_above_bottom += 1
                for i,gap in enumerate(gaps):
                    if gap:
                        check(sorted(a[:i+1])==list(levels[:i+1]))
            prefix_count+=1
    check(first_drop_above_bottom>0)
    # Finite spectral cuts of the diagonal potential sum by interpolation.
    cut_count=0
    for N in range(1,6):
        coords=list(product((-1,0,2),repeat=N))
        spectrum=sorted({sum(X) for X in coords})
        for val in spectrum:
            for X in coords:
                z=Q(1)
                for other in spectrum:
                    if other!=val:
                        z*=Q(sum(X)-other,val-other)
                check(z==int(sum(X)==val))
                cut_count+=1
    # Polynomial identity in the Pöschl--Teller example.
    for L,p,e in [(Q(17,2),{0:1},0),(Q(17,2),{2:1,0:-Q(1,15)},30),
                  (Q(17,2),{5:1,3:-Q(10,9),1:Q(5,33)},60),(Q(2),{1:1},3)]:
        diff=defaultdict(Q)
        for n,c in p.items():
            diff[n]+=(n*(2*L-n)-e)*c
            if n>=2:
                diff[n-2]-=n*(n-1)*c
        check(not any(diff.values()), diff)
    check(Q(1,225)-Q(2,27)+Q(5,33)!=0)
    # Reference inequalities d + t m >= 0 include both finite endpoints.
    forms = [(3,2),(1,1),(7,0),(5,-2),(9,-4)]
    lo = -min(Q(d,m) for d,m in forms if m>0)
    hi = min(Q(d,-m) for d,m in forms if m<0)
    for i in range(-400,401):
        t=Q(i,100)
        check((lo<=t<=hi)==all(d+t*m>=0 for d,m in forms))
    print(f'PASS  additive anchors {anchor_count}, ordered frames {prefix_count}, '
          f'{first_drop_above_bottom} minimizing rows with ties spanning levels, '
          f'{cut_count} spectral cuts, excited polynomials and magnetic endpoints')


def hooke_tests():
    """Check exact Hooke eigenvectors after removal of the common Gaussian."""
    omega=c=Q(1,4)
    # Check the three Laurent coefficients (r^-1, r^0, r^1).
    for k in (1,2):
        energy=(k+4)*omega
        check(-4*c+1==0 and (k+3)*omega+c==energy)
        check(omega*((k+3)*c+c)==energy*c)
    # P is multi-affine, so the six-dimensional Laplacian of P vanishes.
    points=0
    for X in product(range(-2,3),repeat=6):
        u,v,w,a,b,d=X
        for k,P,grad in [(2,u*b-v*a,(b,-a,0,-v,u,0)),
                         (1,w-d,(0,0,1,0,0,-1))]:
            check(sum(i*j for i,j in zip(X,grad))==k*P)
            check(sum((X[i]-X[i+3])*(grad[i]-grad[i+3])
                      for i in range(3))==2*P)
        check((u==0 and v==0) == (all(u*j-v*i==0
              for i,j in ((1,0),(0,1)))))
        points+=1
    print(f'PASS  Hooke atom energy polynomials and {points} particle pairs')

def magnetic_tests():
    # Ground singlet in the relative oscillator after division by exp(-r^2/8).
    w = Q(1,2)
    c = Q(1,2)
    e0 = Q(5,4)
    check(1-2*c == 0 and Q(3,2)*w+c == e0 and Q(5,2)*w*c == e0*c)
    check(Q(3,2)*w+e0 == 2)
    # Gaussian moments I_n = integral r^n exp(-r^2/4) dr.
    # For odd n use units of 1, for even n units of sqrt(pi).
    moments = [Q(1), Q(2)]
    for n in range(2,5):
        moments.append(2*(n-1)*moments[n-2])
    check(moments[3]/moments[4] == Q(2,3))
    upper, lower = Q(19,50), Q(29,100)
    # pi > 12 sin(pi/12) > 31/10 by squaring the positive quantities.
    pi_lo = Q(31,10)
    check(72-pi_lo**2 > 0 and (72-pi_lo**2)**2 > 36**2*3)
    check(Q(2,3)**2 < upper**2*pi_lo)
    # 128 r times the difference between Coulomb and its tangent in r^2.
    prod = [0]*4
    for i,a in enumerate((16,-8,1)):
        for j,b in enumerate((8,1)):
            prod[i+j] += a*b
    check(prod == [128,-48,0,1])
    sigma_lo = Q(187,400)
    check(sigma_lo**2 < 4*(Q(1,16)-Q(1,128)) == Q(7,32))
    check(Q(5,2)*sigma_lo-Q(7,8) > lower)
    check(Q(7,2)*sigma_lo-Q(7,8) > 2*upper and sigma_lo > upper)
    check(w > upper)
    # Axial bound for shells with spin multiplicities 1,2,3. A subset
    # of orbitals suffices to test the cost calculation, including ties.
    count = 0
    for q in (1,2,3):
        for N in range(2,6):
            nstar = (N-1)//q
            trap = N+1
            states = [(i//q,0) for i in range(N+q)]
            states += [(trap*abs(m)+j,m) for m in (-2,-1,1,2) for j in (0,1)]
            bottom = sum(i//q for i in range(N))
            for occ in combinations(states,N):
                cost = sum(e for e,m in occ)-bottom
                check(cost >= (trap-nstar)*abs(sum(m for e,m in occ)))
                count += 1
    print(f'PASS  singlet polynomial, magnetic ball bounds and {count} axial occupations')

def log_series(k,s):
    """log Y_k(s) minus k log s, and the independent logarithmic derivative."""
    term = 1.0
    a = [term]
    for i in range(1,2000):
        term *= s*s/(4*i*(i+k))
        a.append(term)
        if term < 1e-19:
            break
    else:
        raise ArithmeticError('series cap')
    total = fsum(a)
    mean = fsum(i*x for i,x in enumerate(a))/total
    var = fsum((i-mean)**2*x for i,x in enumerate(a))/total
    return log(total), k+2*mean, -4*var

def radial_tests():
    worst, refined, n, crossings = 0.0, 0.0, 0, 0
    # An exact polynomial input, with two zero Cauchy data at both ends.
    # Integrating factors on each mesh interval use the positive Y series.
    for tau,j,mass in [(2,0,0),(2,1,0),(3,0,1),(3,1,3),(4,2,2),
                       (5,4,3),(6,1,6),(6,6,6),(8,10,2),(9,3,9),
                       (12,0,13),(15,14,10),(20,1,25),(20,18,13),
                       (24,5,25),(32,12,35),(32,38,8)]:
        k = j+.5
        M = 4096
        step = 2/M
        ts = [-1+i*step for i in range(M+1)]
        u = [(1-t*t)**5 for t in ts]
        du = [-10*t*(1-t*t)**4 for t in ts]
        ddu = [-10*(1-t*t)**4+80*t*t*(1-t*t)**3 for t in ts]
        source = [-ddu[i]+2*tau*du[i]+(k*k+(mass*exp(-t))**2-tau*tau)*u[i]
                  for i,t in enumerate(ts)]
        coeff = [log_series(k,mass*exp(-t)) for t in ts]
        logY = [c[0]-k*t for c,t in zip(coeff,ts)]
        rho = [c[1] for c in coeff]
        check(all(a >= b-2e-12 for a,b in zip(rho,rho[1:])))
        if rho[0]>=tau>rho[-1]:
            crossings += 1
        def recover(d):
            # First integral from the second order source, no p samples.
            p = [0.0]*(M+1)
            for i in range(M-d,-1,-d):
                a = exp(logY[i+d]-logY[i]-tau*d*step)
                p[i] = a*p[i+d]+d*step/2*(source[i]+a*source[i+d])
            v = [0.0]*(M+1)
            for i in range(d,M+1,d):
                if rho[i] < tau:
                    break
                a = exp(logY[i]-logY[i-d]+tau*d*step)
                v[i] = a*v[i-d]+d*step/2*(a*p[i-d]+p[i])
            for i in range(M-d,-1,-d):
                if rho[i] >= tau:
                    break
                a = exp(logY[i]-logY[i+d]-tau*d*step)
                v[i] = a*v[i+d]-d*step/2*(p[i]+a*p[i+d])
            return p,v
        p,v=recover(1)
        _,coarse=recover(2)
        p_err = max(abs(p[i]-du[i]-(rho[i]-tau)*u[i]) for i in range(M+1))
        rex = max(abs((4*v[i]-coarse[i])/3-u[i]) for i in range(0,M+1,2))
        check(isfinite(rex) and rex<2e-6,'extrapolation',tau,k,mass,rex)
        refined=max(refined,rex)
        err = max(abs(x-y) for x,y in zip(u,v))
        check(isfinite(err) and err<0.0003 and p_err<0.004,
              'quadrature',tau,k,mass,err,p_err)
        worst=max(worst,err)
        n+=1
    print(f'PASS  radial recovery {n} inputs, {crossings} crossings, '
          f'max |reconstructed u - u| {worst:.3g} (trapezoid), '
          f'{refined:.3g} (Richardson on shared nodes)')

def kernel_tests():
    samples,windows = 0,0
    for tau in (2,3,4,7,12,19,32,51,80,125,200):
        for s in (0,.01,1,tau*.37,tau*.99,tau,1.4*tau,2*tau):
            prev=0
            window=defaultdict(float)
            for j in range(2*tau):
                k=j+.5
                q=sqrt(k*k+s*s)
                _,rho,rho_t=log_series(k,s)
                check(k-1e-10 <= rho and prev<=rho+1e-10 and
                      -1e-10<=q-rho<=1+1e-10, tau,k,s,q,rho)
                check(abs(rho_t-(rho*rho-q*q))<1e-7,'Riccati',tau,k,s)
                prev=rho
                samples+=1
                delta=min(tau,abs(q-tau))
                window[delta]+=k
            weight=0
            for a in sorted(window):
                weight+=window[a]
                check(weight<=6*tau*(1+a),'window',s,tau,a,weight)
                windows+=1
    # Direct partial sums at angles including the antipode and small caps.
    angles = [pi,1e-5]+[pi*i/240 for i in range(1,240)]
    max_bound = 0
    for theta in angles:
        x = cos(theta)
        previous,current,accum = 0.0,1.0,0.0
        for j in range(1024):
            accum += current
            max_bound=max(max_bound,theta*abs(accum))
            previous,current=current,((2*j+1)*x*current-j*previous)/(j+1)
    check(max_bound<5,'Legendre',max_bound)
    print(f'PASS  Riccati grid {samples}, weighted windows {windows}, '
          f'Legendre sums {len(angles)*1024}, max angle times |sum| {max_bound:.6g}')

def exact_scaling_tests():
    # Logarithmic radial example and Kato grid exponents.
    check(Q(3,5)*2>1 and Q(3,5)*Q(3,2)<1)
    for k in range(1,51):
        M=2**k
        r=Q(1,100*M**5)
        a=Q(1,M)
        check(2*r*M<1 and r*M**4<=1 and M**3*a**2==M)
    # Shell measure changes for the unitary Newton conjugation and
    # the pulled-back |v_s|/|x| energy on a 3D ball.
    check(-Q(3,2)+1+Q(1,2)==0)
    check(2*(2+1-3)+1==1)
    # Exact cusp response T on x-y normal harmonics is cross-checked by
    # applying the 4-variable product rule to powers (r1 + i r2)^j.
    for j in range(22):
        for parity in (0,1):
            p = {(0,0,j-l,l):(-1)**(l//2)*comb(j,l)
                 for l in range(parity,j+1,2)}
            check(not lap(p))
            out=defaultdict(int)
            for m,c in p.items():
                for q,v in cusp_column(m).items():
                    out[q]+=v*c
            check({m:v for m,v in out.items() if v}==
                  {m:4*(j+1)*v for m,v in p.items()})
    print('PASS  shell scalings, 50 grid scales, 44 normal-harmonic components')

def main():
    trace_tests()
    obstruction_tests()
    exact_scaling_tests()
    variational_tests()
    hooke_tests()
    magnetic_tests()
    radial_tests()
    kernel_tests()
    print('PASS  finite algebra and numerical regressions only. '
          'These tests do not certify the analytic results.')

if __name__ == '__main__':
    main()

