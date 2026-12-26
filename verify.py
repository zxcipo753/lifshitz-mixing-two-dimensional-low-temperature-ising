#!/usr/bin/env python3
"""Finite exact checks for the mixing time upper bound. Python >= 3.8, standard library only.

These are checks of identities, implementation conventions, and specific
examples. They do not certify asymptotic estimates or external theorems.
"""
from collections import defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions required. Run python3 -B verify.py")

def adjacent(a):
    x, y = a
    return ((x-1,y), (x+1,y), (x,y-1), (x,y+1))

def edge(a,b):
    return (a,b) if a < b else (b,a)

def dual(a,b):
    (x,y),(i,j) = edge(a,b)
    if x == i:
        return ((i,j),(i+1,j))
    return ((i,j),(i,j+1))

def partner(a,b):
    x,y = a
    dx,dy = b[0]-x,b[1]-y
    return x-dy,y-dx

def trace(edges, start, stop):
    # No external information about the ground configuration is used.
    nbr = defaultdict(list)
    for a,b in edges:
        nbr[a].append(b)
        nbr[b].append(a)
    assert {z for z,v in nbr.items() if len(v)%2} == {start,stop}
    out = [start]
    prev,x = None,start
    while True:
        vs = nbr[x]
        if prev is None:
            y, = [z for z in vs if partner(x,z) not in vs]
        elif len(vs) < 3:
            dest = [z for z in vs if z != prev]
            if not dest:
                break
            y, = dest
        else:
            y = partner(x,prev)
            if y not in vs:
                break
        out.append(y)
        prev,x = x,y
        assert len(out)<=1+len(edges)
    assert out[-1] == stop
    return tuple(out)

def steps(p):
    return frozenset(edge(a,b) for a,b in zip(p,p[1:]))

def reserve(p):
    return reserves_on_edges(steps(p))

@lru_cache(maxsize=8192)
def reserves_on_edges(E):
    return E | frozenset(edge(a,partner(a,b)) for x,y in E
                         for a,b in ((x,y),(y,x)))

def raw_case(w,h,add_top=0,add_right=0):
    # The switches are the OLD corners until the last site of the strip.
    assert 0 <= add_top < w and 0 <= add_right < h and not add_right*add_top
    sites = sorted({(x,y) for x in range(w) for y in range(h)} |
                   {(x,h) for x in range(w-add_top,w)} |
                   {(w,y) for y in range(h-add_right,h)})
    ix = {z:1<<j for j,z in enumerate(sites)}
    bonds = sorted({edge(a,b) for a in sites for b in adjacent(a)})
    edges = [dual(*ab) for ab in bonds]
    nb, nv = len(edges), len(ix)
    em = {e:1<<i for i,e in enumerate(edges)}
    assert len(em) == nb
    def mask(E):
        return sum(em.get(e,0) for e in E)
    def sign(m,a,pure=False):
        if a in ix:
            return bool(m & ix[a])
        return pure or min(a)>=0
    def graph(m,pure):
        return sum(1<<i for i,(a,b) in enumerate(bonds)
                   if sign(m,a,pure)!=sign(m,b,pure))
    # u=exp(-2 beta)=1/4. Multiply every weight by 4**nb.
    mass = [4**(nb-i) for i in range(nb+1)]
    def wt(g):
        return mass[bin(g).count("1")]
    even = {graph(m,True) for m in range(1<<nv)}
    assert len(even) == 1<<nv
    @lru_cache(None)
    def z0(removed):
        return sum(wt(e) for e in even if not e & removed)
    fibers = defaultdict(list)
    odd = {}
    for m in range(1<<nv):
        g = graph(m,False)
        path = trace([e for i,e in enumerate(edges) if (g>>i)&1], (0,h),(w,0))
        fibers[path].append((m,g))
        odd[g] = m
    assert len(odd) == 1<<nv
    checks = [0]*5
    for p,rows in fibers.items():
        checks[0] += 1
        checks[1] += len(set(p)) < len(p)
        ep = steps(p)
        full = reserve(p)
        gp,qp = mask(ep),mask(full)
        assert len(ep) == len(p)-1
        ground = odd[gp]
        collar = {z for i,ab in enumerate(bonds) if qp>>i&1
                   for z in ab if z in ix}
        cm = sum(ix[z] for z in collar)
        assert len(rows) == 1<<(nv-len(collar))
        assert all(((m ^ ground)&cm)==0 and g&qp==gp for m,g in rows)
        assert all(sign(ground,a)==sign(ground,b)
                   for a in sites if a not in collar for b in adjacent(a))
        total = sum(wt(g) for m,g in rows)
        assert total*4**len(ep)==z0(qp)
        # All cut pairs, including those with equal spatial endpoints.
        for i,j in combinations(range(len(p)),2):
            part = p[i:j+1]
            es = steps(part)
            if p[i]!=p[j]:
                assert trace(es,p[i],p[j])==part
            else:
                checks[2] += 1
            q = reserves_on_edges(es)
            # Extra reservations at cuts MUST be omitted. Only
            # reservations made by internal visits are applied below.
            cheap = es | {edge(v,partner(v,z)) for a,v,b in zip(part,part[1:],part[2:])
                          for z in (a,b)}
            assert not cheap & (ep-es) and cheap<=q<=full
            assert len(q-cheap)<=8
            checks[3] += 1
        # Anchor the pin to the actual exterior, then grow one site inward.
        for start,root,dest in [((w-1,h-1),(w,h-1),(w-2,h-1)),
                                ((0,0),(-1,0),(1,0))]:
            if root in ix:
                continue
            for pins in [(start,), (start,dest)]:
                forest = mask(dual(a,b) for a,b in zip((root,)+pins,pins))
                assert all((not g&forest)==all(sign(m,a)==sign(m,root)
                                                 for a in pins) for m,g in rows)
                if gp & forest:
                    continue
                current = sum(wt(g) for m,g in rows if not g & forest)
                assert current*4**len(ep)==z0(qp|forest)
                assert current*z0(0) >= total*z0(forest)
                checks[4] += 1
    return checks

def check_contours():
    tests = [(3,3,0,0),(4,3,0,0),(3,3,1,0),(3,3,2,0),
             (3,3,0,1),(3,3,0,2)]
    counts = [sum(z) for z in zip(*(raw_case(*case) for case in tests))]
    assert counts==[5491,2899,4420,612316,7879]
    # Counterexample to the stronger rule that keeps all cut reservations.
    p = ((0,3),(0,2),(1,2),(1,3),(2,3),(3,3),(3,2),(3,1),(3,0))
    assert reserve(p[:3])&steps(p[2:])=={((1,2),(1,3))}
    print("contours, repeated visits, return segments, segments, pin comparisons", *counts)


def increasing_transport(lower,upper,mask):
    # Integral flow on the Boolean lattice. A unit can only gain pluses.
    zlo,zhi = sum(lower.values()),sum(upper.values())
    allmass = zlo*zhi
    source,sink = -1,-2
    flow = defaultdict(dict)
    def arc(x,y,capacity):
        flow[x][y] = capacity
        flow[y][x] = 0
    for x in upper:
        arc(source,x,lower.get(x,0)*zhi)
        arc(x,sink,upper[x]*zlo)
        left = mask&~x
        while left:
            bit = left & -left
            arc(x,x|bit,allmass)
            left ^= bit
    total = 0
    while total < allmass:
        q,parent = deque([source]),{source:source}
        while q and sink not in parent:
            x = q.popleft()
            for y,available in flow[x].items():
                if available and y not in parent:
                    parent[y] = x
                    q.append(y)
        if sink not in parent:
            break
        y,send = sink,allmass
        while y!=source:
            send = min(send,flow[parent[y]][y])
            y = parent[y]
        y = sink
        while y!=source:
            x = parent[y]
            flow[x][y] -= send
            flow[y][x] += send
            y = x
        total += send
    return total==allmass

def check_exposure():
    # All spins of the 4 by 4 rectangle, including the omitted corners and B.
    n = 4
    R = set(product(range(n),repeat=2))
    ix = {z:1<<i for i,z in enumerate(sorted(R))}
    def sign(m,z):
        return bool(ix[z]&m) if z in R else min(z)>=0
    top = {z for z in R if max(z)==n-1}
    base = {z for z in R if min(z)==0}
    corners = {(0,n-1),(n-1,0)}
    B = {(1,1)}
    def discover(m,seeds,stop_sign,omitted,abort):
        seen = set()
        q = list(seeds-omitted)
        while q:
            z = q.pop()
            if z in seen or z not in R or z in omitted:
                continue
            if z in abort:
                return None
            seen.add(z)
            if sign(m,z)!=stop_sign:
                q.extend(adjacent(z))
        return frozenset(seen)
    histories, warm = defaultdict(int), defaultdict(list)
    W = {z for z in R if sum(z)<3}|corners
    extra = 0
    minus_proj,warm_proj = defaultdict(int),defaultdict(int)
    mW = sum(ix[v] for v in W)
    corner_bit = ix[n-1,n-1]
    minus_ne = warm_ne = 0
    # For the all-minus exterior, a spin bit of zero is also used off R.
    all_bonds = {edge(a,b) for a in R for b in adjacent(a)}
    blist = [(ix.get(a,0),ix.get(b,0)) for a,b in all_bonds]
    def mass(count):
        return 4**(len(all_bonds)-count)
    for m in range(1<<len(R)):
        weight = mass(sum(bool(m&a)!=bool(m&b) for a,b in blist))
        minus_proj[m&mW] += weight
        if m&corner_bit:
            minus_ne += weight
        P = discover(m,top,True,corners,B)
        if P is not None:
            H = discover(m,base,False,corners,B)
            if H is not None and P.isdisjoint(H):
                rest = R-P-H
                assert B <= rest and corners<=rest
                extra += len(P|H)>len((top|base)-corners)
                for z in rest-corners:
                    for y in adjacent(z):
                        if y in rest:
                            continue
                        # All exterior bonds of non-corner sites have the
                        # prescribed sign. Later pinning only changes bonds
                        # touching the boundary of the omitted squares.
                        assert y in (P|H) and sign(m,y)==(y in P)
                key = P,H,m & sum(ix[v] for v in P|H)
                histories[key] += 1
        if any(sign(m,v) for v in corners):
            continue
        # Expose all boundary-connected pluses and their minus rim.
        S = discover(m,top,False,corners,set()) | corners
        if any(sign(m,v) for v in W&S):
            continue
        assert all(not sign(m,y) for z in R-S for y in adjacent(z)
                   if y not in R-S)
        # The weight after exposure equals one constant times the
        # all-minus weight of the unrevealed sites.
        def disagreement_count(domain):
            return sum(sign(m,z)!=sign(m,y) for z in domain
                       for y in adjacent(z) if y not in domain or y<z)
        dob = disagreement_count(R)
        diff = dob-disagreement_count(R-S)
        warm_proj[m&mW] += mass(dob)
        if m&corner_bit:
            warm_ne += mass(dob)
        warm[S, m & sum(ix[v] for v in S)].append(diff)
    assert extra and histories and warm
    assert increasing_transport(warm_proj,minus_proj,mW)
    # The assertion would be false on the full box. The NE corner is
    # an increasing one-site witness of the reverse strict inequality.
    pn = F(warm_ne,sum(warm_proj.values()))
    pm = F(minus_ne,sum(minus_proj.values()))
    assert pn==F(1888087524103019,2033358293543318)>F(9,10)
    assert pm==F(43908307164159139,9880306389480515588)<F(1,100)
    print("ordered spin transport, states at both margins",len(warm_proj),len(minus_proj))
    print("NE plus probabilities, warm and minus",pn,pm)
    for (P,H,_),count in histories.items():
        assert count==1<<len(R-P-H)
    for (S,_),rows in warm.items():
        assert len(rows)==1<<len(R-S) and min(rows)==max(rows)
    print("spin histories, completions, extended completions, warm histories, warm completions",
          len(histories),sum(histories.values()),extra,len(warm),sum(map(len,warm.values())))


def check_marks():
    # A finite renewal model, distinct marks 1,2 have identical displacement.
    # This tests the bookkeeping, not the asymptotics of the Ising increments.
    law = [(1,0,F(1,2)),(2,-1,F(1,6)),(2,-1,F(1,6)),(2,-2,F(1,6))]
    X,Y,k = 12,-6,4
    dc = [X*i//k for i in range(1,k)]
    @lru_cache(None)
    def mass(x,y):
        if x<=0 or y>0 or y < -x:
            return F(x==0 and y==0)
        return sum(p*mass(x-t,y-h) for t,h,p in law)
    def gen(x,y):
        if x==0 and y==0:
            yield ()
        for j,(t,h,p) in enumerate(law):
            if mass(x-t,y-h)>0:
                for tail in gen(x-t,y-h):
                    yield (j,)+tail
    norm = mass(X,Y)
    weights = defaultdict(F)
    rows = []
    for u in gen(X,Y):
        a,b,p,marks = 0,0,F(1),[]
        gaps = [[]]
        for j in u:
            t,h,q = law[j]
            p *= q
            if len(marks)<len(dc) and a<=dc[len(marks)]<a+t:
                marks.append((j,dc[len(marks)]-a,b))
                gaps.append([])
            else:
                gaps[-1].append(j)
            a += t
            b += h
        assert len(marks)==k-1
        f = (sum((index+1)*(z+1)**2 for index,z in enumerate(u))
             + 6*u[0]*u[-1]+sum(u)**2)%23
        weights[tuple(marks)] += p/norm
        rows.append((tuple(marks),tuple(map(tuple,gaps)),p/norm,f))
    assert sum(weights.values())==1
    for c,val in weights.items():
        x,y,p = 0,0,F(1)
        for d,(j,r,H) in zip(dc,c):
            t,h,q = law[j]
            p *= q*mass(d-r-x,H-y)
            x,y = d-r+t,H+h
        assert val==p*mass(X-x,Y-y)/norm
    # First renewal at or beyond X/3 and last one at or below 2X/3.
    # No absolute index of an unexposed gap enters either exterior.
    prefix,suffix,pair = defaultdict(F),defaultdict(F),defaultdict(F)
    for c,g,p,f in rows:
        word = list(g[0])
        for i,cut in enumerate(c):
            word.append(cut[0])
            word.extend(g[i+1])
        heights = [(0,0)]
        for j in word:
            t,h,_ = law[j]
            x,y = heights[-1]
            heights.append((x+t,y+h))
        i = min(i for i,(x,y) in enumerate(heights) if x>=X//3)
        j = max(i for i,(x,y) in enumerate(heights) if x<=2*X//3)
        left = tuple(word[:i]),heights[i]
        right = tuple(word[j:]),heights[j]
        prefix[left] += p
        suffix[right] += p
        pair[left,right] += p
    assert sum(pair.values())==1
    zero = 0
    for a,pa in prefix.items():
        l,y = a[1]
        for b,pb in suffix.items():
            r,z = b[1]
            ratio = mass(r-l,z-y)*norm/(mass(X-l,Y-y)*mass(r,z))
            assert pair.get((a,b),F(0))==pa*pb*ratio
            zero += ratio==0
    assert zero
    print("prefix-suffix density ratios, infeasible pairs",len(prefix)*len(suffix),zero)
    def avgvar(key,fun):
        sums = defaultdict(lambda: [F(0),F(0),F(0)])
        for c,g,p,f in rows:
            z = fun(c,f)
            acc = sums[key(c,g)]
            acc[0] += p
            acc[1] += p*z
            acc[2] += p*z*z
        return sum(sxx-sx*sx/s for s,sx,sxx in sums.values())
    mu = defaultdict(F)
    for c,g,p,f in rows:
        mu[c] += p*f/weights[c]
    strip = lambda z,i: z[:i]+z[i+1:]
    actual = lambda c,f: f
    projected = lambda c,f: mu[c]
    residual = avgvar(lambda c,g:c,actual)
    assert residual>0
    assert residual <= sum(avgvar(lambda c,g:(c,strip(g,j)),actual)
                           for j in range(k))
    for i in range(k-1):
        left = avgvar(lambda c,g:strip(c,i),projected)
        right = avgvar(lambda c,g:(strip(c,i),g[:i],g[i+2:]),actual)
        assert 0<left<=right
    print("finite marked bridges, distinct cut records, two-gap Jensen checks",
          len(rows),len(weights),k-1)

def check_gaussian_precision():
    # Exact positive pivots of A-delta*diag(A) with A the bridge precision.
    cases = 0
    for k in range(2,101):
        for X in (k,2*k-1,17*k+3,173*k+73):
            a = [F(1,(i+1)*X//k-i*X//k) for i in range(k)]
            delta = F(1,8*k*k)
            pivot = None
            for i in range(k-1):
                diag = (1-delta)*(a[i]+a[i+1])
                pivot = diag if i==0 else diag-a[i]**2/pivot
                assert pivot>0
            cases += 1
    print("rational precision matrices with positive shifted pivots",cases)


def check_curves():
    # One unit of certified rounding error via integer square roots.
    # The parameter triples (m, K, w) are sample scale separations,
    # not numerical evaluations of exp(sqrt(log N)).
    count = clipped = 0
    for m,K in [(2**16,1<<368),(2**18,1<<738)]:
        B,r = m**4,m*m
        A = K*K
        den = 10**6*K*K*B
        w = K**101
        def floor_height(t,a,div=1):
            z = (a*a*((w-t)*t*div*div+w*B*a*a))//(div**4*w)
            return isqrt(z)
        for a in (A+1,K**4,K**29,K**46):
            anum = max(A*den,(den-1)*a)
            # Both the near-cap region, including clipping, and the bulk.
            low = (a*a+isqrt(a**4*(1+4*B)))//2+1
            for d in (low,2*r*a*a,w//3,w//2):
                for t in set([d,w-d]):
                    ell = d//K
                    center = floor_height(t,a)
                    after = floor_height(t,anum,den)
                    u2 = 2*after+3
                    if u2>2*d:
                        continue
                    assert u2<2*center
                    l = floor_height(t-ell,a)
                    h = floor_height(t+ell,a)
                    # Lower enclosure for the drop below the old midpoint.
                    diff = 2*center-l-h-2
                    assert diff>0 and (diff*256*K*K*m**3)**2 >= a*a*d
                    assert 2*(center+1)-u2 <= 4*(center+1)//den + 1
                    # Use integer rounding toward the southwest for both corners.
                    xl,yt = t-ell+l+100*r,w-t+ell+l+100*r
                    xr,yb = t+ell+h+100*r,w-t-ell+h+100*r
                    width,height = xr-xl,yt-yb
                    assert 0<xl<xr and 0<yb<yt
                    assert min(width,height)>=ell and max(width,height)<=3*w//K
                    assert abs(width-height)*r<=3*width
                    margin = min(2*t+u2-2*xl,2*xr-2*t-u2,
                                 2*w-2*t+u2-2*yb,2*yt-2*w+2*t-u2)
                    assert margin>ell
                    above = u2-l-h-200*r
                    assert above>0 and above*above > 10000*ell*r*r
                    # At the two critical inner-cut corners the old height
                    # plus the shift dominates even after the inward trim.
                    assert 100*r-2-r > r
                    count += 1
                    clipped += xr>w or yt>w
        assert 100*B*A*A<K**6 and 100*r*A*A<K**6
    assert count and clipped
    print("certified curve samples, including patches beyond a plus edge",count,clipped)

def even_partition(w,h,pad):
    # Dual rectangle [-pad,w+pad] x [-pad,h+pad]. Scan columns
    # of primal spins in the all-plus model. Every deleted dual edge
    # forces primal agreement. Common factors 4**|E| cancel in ratios.
    W,H = w+2*pad,h+2*pad
    bonds = []
    for i in range(W):
        for j in range(H):
            x,y = i-pad,j-pad
            mid = x,y
            group = [(dual(mid,(x-1,y)),1<<j if i else 0),
                     (dual(mid,(x,y-1)),1<<(j-1) if j else 0)]
            if i==W-1:
                group.append((dual(mid,(x+1,y)),0))
            if j==H-1:
                group.append((dual(mid,(x,y+1)),0))
            bonds.append((1<<j,group))
    @lru_cache(None)
    def z0(removed):
        tab = {0:1}
        for bit,bgroup in bonds:
            new = defaultdict(int)
            for prev,val in tab.items():
                for spin in (False,True):
                    t = val
                    for e,source in bgroup:
                        if bool(prev&source)==spin:
                            t *= 4
                        elif e in removed:
                            break
                    else:
                        new[(prev&~bit)+bit*spin] += t
            tab = new
        return sum(tab.values())
    ref = z0(frozenset())
    return lambda p:F(z0(reserve(p)),ref*4**(len(p)-1))

def check_end_density():
    # Two finite nested dual rectangles. q_large plays the role of
    # reference weight for this algebra check only. Test the exact
    # telescoping identity and compare conditional 2 by 2 determinants.
    w,h = 8,6
    small = even_partition(w,h,0)
    large = even_partition(w,h,1)
    ref,physical = {},{}
    ninterval = 0
    def cone(p,i):
        x,y = p[i]
        return (all(a<=x and y<=b<=y+2*(x-a) for a,b in p[:i])
                and all(a>=x and y>=b>=y-2*(a-x) for a,b in p[i+1:]))
    for a,b in product(range(2),repeat=2):
        word = ("SSEE","SESE")[a]+"ESEESE"+("EESS","ESES")[b]
        p = [(0,h)]
        for letter in word:
            x,y = p[-1]
            p.append((x+(letter=="E"),y-(letter=="S")))
        p = tuple(p)
        assert p[-1]==(w,0)
        c = [0]+[i for i in range(1,len(p)-1) if cone(p,i)]+[len(p)-1]
        l,r = c.index(4),c.index(10)
        assert r==l+2
        m = len(c)-1
        def q(i,j):
            return large(p[c[i]:c[j]+1])
        def omega(i,j):
            # Interval from increment i through increment j inclusive.
            return q(i,j+1)*q(i+1,j)/(q(i,j)*q(i+1,j+1))
        comb = F(1)
        for i in range(m):
            comb *= q(i,i+1)
        survive = F(1)
        for i,j in combinations(range(m),2):
            rat = omega(i,j)
            ninterval += 1
            assert rat>=1
            comb *= rat
            if i<l<=j or i<r<=j:
                survive /= rat
        assert comb==large(p)<=small(p)
        assert large(p)*survive==q(0,l)*q(l,r)*q(r,m)
        inside = omega(l,l+1)
        assert inside>1
        for mark in (0,1):
            cond = survive*(inside-1)**mark/inside
            ref[a,b,mark] = large(p)*cond
            physical[a,b,mark] = small(p)*cond
    def determinant(table,u):
        return table[0,0,u]*table[1,1,u]-table[1,0,u]*table[0,1,u]
    for u in (0,1):
        assert determinant(ref,u)==0
        assert determinant(physical,u)!=0
    print("interval factors, reference zero determinants, physical nonzero determinants",
          ninterval,2,2)


def check_true_cuts():
    # See Appendix A. Graph certificates for the non-product example.
    def path(a,b):
        codes = ["ESESWSEE","ESESWWSEEE"]
        word = codes[a]+"ESSEESSE"+codes[b][::-1]
        p = [(0,10)]
        for c in word:
            x,y = p[-1]
            p.append((x+(c=="E")-(c=="W"),y-(c=="S")))
        return tuple(p)
    def line(v,a,b):
        return tuple((v,i) for i in range(a,b+1))
    q = {(i,j):reserve(path(i,j)) for i,j in product(range(2),repeat=2)}
    A,B = q[1,0]-q[0,0],q[0,1]-q[0,0]
    assert A=={((0,6),(0,7)),((0,8),(1,8)),((-1,7),(0,7)),((0,7),(0,8))}
    assert B=={edge((10-x,10-y),(10-v,10-w)) for (x,y),(v,w) in A}
    for a,b in q:
        p = path(a,b)
        assert len(p)==25+2*a+2*b and p[-1]==(10,0)
        assert trace(steps(p),p[0],p[-1])==p
        assert q[a,b]==q[0,0]|(A if a else set())|(B if b else set())
        for x,y in [(3,7),(5,5),(7,3)]:
            i = p.index((x,y))
            assert all(u<=x and y<=v<=y+2*(x-u) for u,v in p[:i])
            assert all(u>=x and y>=v>=y-2*(u-x) for u,v in p[i+1:])
    cycle = (((-1,7),(0,7))+line(0,-1,6)[::-1]+
             tuple((x,-1) for x in range(1,12))+line(11,0,3)+
             line(10,3,11)+tuple((x,11) for x in range(-1,10))[::-1]+
             line(-1,7,10)[::-1])
    assert cycle[0]==cycle[-1] and len(set(cycle))==len(cycle)-1
    assert all(y in adjacent(x) for x,y in zip(cycle,cycle[1:]))
    assert not steps(cycle)&q[0,0]
    assert ((-1,7),(0,7)) in steps(cycle)&A
    assert ((10,3),(11,3)) in steps(cycle)&B
    graph = {edge(v,z) for v in product(range(11),repeat=2) for z in adjacent(v)
             if 0<=min(z) and max(z)<=10}
    rem = graph-q[0,0]
    components = []
    while rem:
        part = {next(iter(rem))}
        while True:
            vertices = {z for e in part for z in e}
            larger = part|{e for e in rem if any(z in vertices for z in e)}
            if part==larger:
                break
            part = larger
        rem -= part
        components.append((len(part),len(A&part),len(B&part)))
    assert sorted(components)==[(79,0,3),(79,3,0)]
    print("ten-square certificate, components and simple cycle length",
          sorted(components),len(cycle)-1)

if __name__ == "__main__":
    check_contours()
    check_exposure()
    check_end_density()
    check_true_cuts()
    check_marks()
    check_gaussian_precision()
    check_curves()
    print("All finite checks passed.")
