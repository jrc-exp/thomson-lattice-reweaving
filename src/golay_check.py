"""Standalone integer crosscheck. No NumPy, no solver or generator imports.
Run with an optional path to the JSON certificate. The standard cyclic
generator is taken in ascending powers of x, modulo x^11-1.
"""
from pathlib import Path
import itertools,json,hashlib,sys
from collections import Counter
from datetime import datetime,timezone
def crosscheck(h):
    # Create the classical code independently and use the orthogonal
    # complement of its generator rows to test all possible trit strings.
    g=[-1,0,1,-1,1,1,0,0,0,0,0]
    shifts=[g[11-i:]+g[:11-i] for i in range(6)]
    msg=itertools.product(range(3),repeat=6)
    C={tuple(sum(a*b for a,b in zip(m,t))%3 for t in zip(*shifts)) for m in msg}
    def w(t):return sum(z!=0 for z in t)
    assert Counter(map(w,C))=={0:1,5:132,6:132,8:330,9:110,11:24}
    def synd(x):return tuple(sum(a*b for a,b in zip(x,y))%3 for y in shifts)
    D={v for v in itertools.product(range(3),repeat=11) if not any(synd(v))}
    assert Counter(map(w,D))=={0:1,6:132,9:110} and D<=C
    assert Counter(w(v)+(sum(v)%3!=0) for v in C)=={0:1,6:264,9:440,12:24}
    # Verify the radius-two balls around the 729 classical words partition
    # all 3^11 strings. Use exact cardinality and the proved pair distances.
    assert len(C)*(1+11*2+55*4)==3**11
    inv=h['identity']
    # Verify the inverse matrix by checking all 20 independent unit columns.
    # Normalize the 21st and 22nd integers from sum T=2 sum S.
    def split(v):return [v[j:j+2] for j in range(0,len(v),2)]
    def triple(u):return [sum(x) for x in zip(*u)]
    def encode3(u):
        z=triple(u)
        T=[]
        for mask in h['T_edges']:
            A=triple([u[j] for j in mask])
            T.append([(i+j)//3 for i,j in zip(A,z)])
            assert all((i+j)%3==0 for i,j in zip(A,z))
        S=[triple([u[j] for j in mask]) for mask in h['S_edges']]
        return T+S
    def combine(e):
        w=[0,0]
        for j,(a,b) in enumerate(e):
            if j==0:c=(a,b)
            if j==1:c=(-a-b,a)
            if j==2:c=(b,-a-b)
            w[0]+=c[0];w[1]+=c[1]
        return w
    def recover(t):return [[sum(2*s[i] for s in t[4:])-sum(a[i] for a in t[:4]) for i in range(2)]]
    def whole(t):return t[:4]+recover(t)+t[4:]
    for j in range(20):
        v=[int(i==j) for i in range(20)]
        u=split([row[j] for row in inv])
        assert encode3(u)==whole(split([3*t for t in v]))
        for f in h['faces']:assert combine([u[k] for k in f])==[0,0]
    for row in inv:
        assert len(row)==20 and all((a+b)%3==0 for a,b in split(row))
    # Enumerate all 59,049 possibilities for the independent ten residues.
    # Divisibility by 3 in all 60 reconstructed coefficients is equivalent
    # to membership in the classical dual, with the stated permutation.
    proj=[row[::2] for row in inv]
    p=h['permutation'];ok=set()
    for u in itertools.product(range(3),repeat=10):
        t=list(u);t.insert(4,(2*sum(u[4:])-sum(u[:4]))%3)
        if any(sum(a*b for a,b in zip(row,u))%3 for row in proj):continue
        ok.add(tuple(t[j] for j in p))
    assert ok==D
    for ex in h['examples']:
        u=ex['u'];v=encode3(u)
        assert v==ex['y'] and tuple((v[j][0]-v[j][1])%3 for j in p) in D
        def norm(x):return x[0]*x[0]+x[1]*x[1]+x[0]*x[1]
        third=norm(triple(u))-sum(norm(q) for q in v)
        assert third==3*(ex['profile']['n']-2)
    return {'cyclic_count':len(C),'orthogonal_count':len(D),'all_ternary':3**11,'ten_symbol_assignments':3**10,
            'all_classes_match':True,'independent_basis_columns':20,'observed':len(h['examples'])}
if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'benchmarks/golay_a.json'
    data=path.read_bytes();result=crosscheck(json.loads(data))
    print(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(timespec='seconds'),certificate_hash=hashlib.sha256(data).hexdigest(),
                          checker_hash=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),**result)))

