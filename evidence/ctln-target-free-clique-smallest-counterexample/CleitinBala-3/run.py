"""Exact standard-parameter CTLN minimum, from active orders two through nine.

Run with assertions enabled. README.md gives the enumeration proof, the
arithmetic bounds, and the provenance of the nine-neuron positive control.
"""
import json
import os
import time
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import comb, floor

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np


def _det(matrix):
    a = [list(r) for r in matrix]
    n = len(a)
    prev = parity = 1
    for i in range(n-1):
        if not a[i][i]:
            pivot = next((k for k in range(i+1,n) if a[k][i]),None)
            if pivot is None:
                return 0
            a[i],a[pivot] = a[pivot],a[i]
            parity *= -1
        for k in range(i+1,n):
            for j in range(i+1,n):
                num = a[i][i]*a[k][j] - a[k][i]*a[i][j]
                a[k][j], rem = divmod(num,prev)
                assert rem == 0
        prev = a[i][i]
    return parity*a[-1][-1]


def _test_last(matrix, coeff):
    n = len(matrix)
    if any(c <= 0 for c in coeff):
        return False
    for k in range(1,n):
        h = [[coeff[d] if 0 <= (d := 2*j+1-i) <= n else 0
              for j in range(k)] for i in range(k)]
        if _det(h) <= 0:
            return False
    # H_n = c_n H_{n-1}, so positivity of c_n and these determinants suffices.
    for col in range(n):
        m = [[4 if j == col else entry for j,entry in enumerate(row)] for row in matrix]
        if _det(m) <= 0:
            return False
    return True


def _batch(masks, n):
    if not masks:
        return
    rows = np.asarray(masks,dtype=np.int64)
    eye = np.eye(n,dtype=np.int64)
    a = 3 + 3*((rows[:,:,None] >> np.arange(n)) & 1) + eye
    b = np.broadcast_to(eye,a.shape)
    coeff = np.ones((len(a),1),dtype=np.int64)
    # Faddeev recurrence for det(sI+A). Each power has row sums bounded
    # by (6n)^r and |c_h| <= binomial(n,h)*(6n)^h. Therefore products,
    # partial sums, traces and subtractions below fit signed int64.
    assert 2*n*2**n*(6*n)**n < 2**63
    for k in range(1,n+1):
        ab = a @ b
        tr = np.trace(ab,axis1=1,axis2=2)
        assert np.all(tr % k == 0)
        positive = tr > 0
        if not positive.any():
            return
        c = tr[positive] // k
        a = a[positive]
        coeff = np.column_stack((coeff[positive],c))
        b = c[:,None,None]*eye - ab[positive]
    for matrix,c in zip(a.tolist(),coeff.tolist()):
        if _test_last(matrix,c):
            raise ArithmeticError('stable positive nonclique: '+str(matrix))


def _tables(k):
    masks = range(1<<k)
    degree_set = [[sum(1<<r for r in masks if r.bit_count()==d and r>>i&1==0)
                   for d in range(k)] for i in range(k)]
    ordered = {}
    compatible, canonical = {}, {}
    for i in range(k):
        for j in range(i+1,k):
            # If columns i,j have the same earlier bits and degree, choosing
            # bit i before bit j makes the current row mask lexicographically least.
            ordered[i,j] = sum(1<<r for r in masks if r>>i&1 or not r>>j&1)
            for r in masks:
                if r>>i&1:
                    continue
                allowed = allowed_canon = 0
                for s in masks:
                    if s>>j&1:
                        continue
                    # Compare the rows of I+3N directly in the only two
                    # cases where one could dominate the other.
                    other = ~((1<<i)|(1<<j))
                    u,v = r>>j&1,s>>i&1
                    if ((u and not v and not(s & other & ~r)) or
                        (v and not u and not(r & other & ~s))):
                        continue
                    allowed |= 1<<s
                    swapped = s ^ (((s>>i ^ s>>j)&1)*((1<<i)|(1<<j)))
                    if r <= swapped:
                        allowed_canon |= 1<<s
                compatible[i,j,r] = allowed
                canonical[i,j,r] = allowed_canon
    return degree_set,ordered,compatible,canonical


def _enumerate_core(k, max_n, deliver):
    degree_set,ordered,compatible,canonical = _tables(k)
    limit = (7*(max_n*(max_n-1)//2)-1)//9
    # c_2 = 7 choose(n,2) - 9*(sum of row degrees + reciprocal pairs).
    # This is largest at max_n, so its budget is safe for every padded graph.
    row = [0]*k
    for degrees in combinations_with_replacement(range(1,k),k):
        degree_sum = sum(degrees)
        budget = limit - degree_sum
        if budget<0:
            continue
        options = [degree_set[i][d] for i,d in enumerate(degrees)]

        def visit(i, history, opts, left):
            choices = opts[i]
            # A degree-preserving transposition of two later columns with
            # equal prefix leaves all earlier rows fixed. Apply its ordering.
            latest = {}
            for j in range(i+1,k):
                key = (degrees[j],history[j])
                if key in latest:
                    choices &= ordered[latest[key],j]
                latest[key] = j
            while choices:
                bit = choices & -choices
                choices -= bit
                r = bit.bit_length()-1
                extra = (r & history[i]).bit_count()
                if extra > left:
                    continue
                row[i] = r
                if i == k-1:
                    deliver(tuple(row),degree_sum+budget-left+extra)
                    continue
                new_opts = opts.copy()
                new_history = history.copy()
                for j in range(i+1,k):
                    # If i and j were interchangeable before row i, the
                    # first changed row in their swap is i. In the globally
                    # least labeling, it is no larger than the swapped row j.
                    table = canonical if degrees[i]==degrees[j] and history[i]==history[j] else compatible
                    new_opts[j] &= table[i,j,r]
                    if not new_opts[j]:
                        break
                    if r>>j&1:
                        new_history[j] |= 1<<i
                else:
                    visit(i+1,new_history,new_opts,left-extra)
        visit(0,[0]*k,options,budget)


def _nine_witness():
    # Missing-arc row masks from https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54.
    masks = (160,24,290,128,320,130,10,272,10)
    n = len(masks)
    assert any(masks) and all(not (r>>i&1) for i,r in enumerate(masks))
    a = [[3+int(i==j)+3*(r>>j&1) for j in range(n)] for i,r in enumerate(masks)]
    # Python integers throughout the positive control.
    b = [[int(i==j) for j in range(n)] for i in range(n)]
    coeff = [1]
    for k in range(1,n+1):
        ab = [[sum(a[i][h]*b[h][j] for h in range(n)) for j in range(n)] for i in range(n)]
        c,rem = divmod(sum(ab[i][i] for i in range(n)),k)
        assert rem==0
        coeff.append(c)
        b = [[c*int(i==j)-ab[i][j] for j in range(n)] for i in range(n)]
    assert coeff == [1,36,90,678,1314,2988,4593,4113,3546,1729]
    assert _test_last(a,coeff)
    for subset in range(1,1<<n):
        idx = [i for i in range(n) if subset>>i&1]
        principal = [[a[i][j] for j in idx] for i in idx]
        assert _det(principal) != 0
        for col in range(len(idx)):
            replaced = [[4 if j==col else x for j,x in enumerate(row)] for row in principal]
            assert _det(replaced) != 0


def through_seven():
    _nine_witness()
    batches = {n:[] for n in range(2,8)}
    counts = {n:0 for n in batches}

    def deliver(rows,cost):
        for n in range(len(rows),8):
            if 9*cost >= 7*(n*(n-1)//2):
                continue
            batches[n].append(rows+(0,)*(n-len(rows)))
            counts[n] += 1
            if len(batches[n])==1024:
                _batch(batches[n],n)
                batches[n].clear()

    # In a positive uniform-drive solution, a zero missing-input row has
    # maximum activity. No other node can receive a missing edge from it:
    # subtracting its equation gives x_i+3*x_j+... = x_j, impossible.
    # Accordingly every zero row is an isolated vertex of N; the remaining
    # cores have all row degrees >=1. An empty core is precisely a clique.
    # A core of size one is impossible in a loopless digraph.
    for k in range(2,8):
        _enumerate_core(k,7,deliver)
    for n,batch in batches.items():
        _batch(batch,n)
    return counts


def det(a):
    a=[list(map(Fraction,r)) for r in a]
    sign=1
    p=1
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:
            return 0
        if j!=i:
            a[i],a[j]=a[j],a[i]
            sign*=-1
        p*=a[i][i]
        for k in range(i+1,len(a)):
            q=a[k][i]/a[i][i]
            for j in range(i+1,len(a)):
                a[k][j]-=q*a[i][j]
    return p*sign


def possible(weight):
    c2=196-9*weight
    passes=[]
    def dfs(coeff, basis):
        k=len(coeff)
        if k==9:
            passes.append(coeff)
            return
        # Strictly Hurwitz implies the even and odd parts have purely
        # imaginary, interlacing zeros. Their polynomials in x=s^2 have
        # respectively four and three negative roots; Maclaurin bounds their
        # elementary symmetric polynomials by powers of their mean root size.
        if k%2==0:
            j=k//2
            bound=floor(comb(4,j)*Fraction(c2,4)**j)
        elif k==3:
            bound=32*c2-1
        else:
            j=(k-1)//2
            bound=floor(32*comb(3,j)*Fraction(coeff[3],3*32)**j)
        base=sum(comb(8-j,k-j)*3**j*b for j,b in enumerate(basis))
        mod=3**k
        for v in range(1+(base-1)%mod, bound+1,mod):
            new=coeff+[v]
            # For H_h all entries involve only c_0..c_(2h-1).
            if k%2 and k<=7:
                h=(k+1)//2
                if det([[new[t] if 0<= (t:=2*j-i+1)<=k else 0 for j in range(h)] for i in range(h)])<=0:
                    continue
            if k==8 and any(det([[new[t] if 0<=(t:=2*j-i+1)<=8 else 0 for j in range(h)] for i in range(h)])<=0 for h in range(5,8)):
                continue
            dfs(new,basis+[(v-base)//mod])
    dfs([1,32,c2],[1,8,-weight])
    return passes


PATTERNS = (1+((np.arange(256,dtype=np.uint16)[:,None] >> np.arange(8))&1)).astype(np.float32)

def exact_tail(rows,coeff):
    n=len(rows)
    for k in range(1,n):
        h=[[coeff[t] if 0<=(t:=2*j-i+1)<=n else 0 for j in range(k)] for i in range(k)]
        if _det(h)<=0:return False
    matrix=[[3+int(i==j)+3*(row>>j&1) for j in range(n)] for i,row in enumerate(rows)]
    assert _det(matrix)==coeff[-1]>0
    return all(_det([[1 if k==j else v for k,v in enumerate(row)] for row in matrix])>0
               for j in range(n))


def controls():
    # Independent exact principal-minor coefficients for the order-nine control.
    from itertools import combinations
    n=9
    rows=[160,24,290,128,320,130,10,272,10]
    matrix=[[3+int(i==j)+3*(row>>j&1) for j in range(n)] for i,row in enumerate(rows)]
    coeff=[1]
    for k in range(1,n+1):
        coeff.append(sum(_det([[matrix[i][j] for j in sub] for i in sub])
                         for sub in combinations(range(n),k)))
    assert coeff==[1,36,90,678,1314,2988,4593,4113,3546,1729] and exact_tail(rows,coeff)
    # Positive control for the vectorized eight-vertex coefficient pipeline.
    cc=check(np.array([0],np.uint64),np.array([0]),np.array([0]),np.array([0]),[0]*9)
    assert cc is not None
    c=cc[1][0].tolist()
    assert c==[comb(7,k)+(25*comb(7,k-1) if k else 0) for k in range(9)]
    assert exact_tail([0]*8,c)


def check(packed, weight, reciprocal, walks_cycles, survivors):
    mats = PATTERNS[packed.view(np.uint8).reshape(-1,8)]
    square = mats @ mats
    m3 = walks_cycles.astype(np.int64)-8*reciprocal
    weight = weight.astype(np.int64)
    def trace_product(a,b):
        # Every scalar product and sequential sum is an exactly representable integer.
        return np.einsum('bij,bji->b',a,b,dtype=np.float64).astype(np.int64)
    m2p = 64+2*weight
    m3p = 8*m2p+8*weight+3*m3
    classes = [np.ones(len(mats),np.int64), np.full(len(mats),8,np.int64), -weight, m3]
    powers = [None, classes[1], m2p, m3p]
    shifted = [classes[0], 32*classes[0], 196-9*weight, 560-54*weight+27*m3]
    cube = fourth = None
    for k in range(4,9):
        if k==4: power=trace_product(square,square)
        elif k==5:
            cube=square @ mats
            power=trace_product(cube,square)
        elif k==6:power=trace_product(cube,cube)
        elif k==7:
            fourth=square @ square
            power=trace_product(fourth,cube)
        else:power=trace_product(fourth,fourth)
        powers.append(power)
        num=sum((1 if j%2 else -1)*classes[k-j]*powers[j] for j in range(1,k+1))
        assert np.all(num%k==0)
        classes.append(num//k)
        c=sum(comb(8-j,k-j)*3**j*classes[j] for j in range(k+1))
        shifted.append(c)
        if k%2==0:
            j=k//2
            good=(c>0)&(c*4**j <= comb(4,j)*shifted[2]**j)
        else:
            j=(k-1)//2
            good=(c>0)&(c*96**j <= 32*comb(3,j)*shifted[3]**j)
        if k==5:
            good &= 32*shifted[2]*shifted[3]-32**2*shifted[4]-shifted[3]**2+32*c>0
        survivors[k]+=int(np.count_nonzero(good))
        if not good.any():return
        packed=packed[good]
        mats=mats[good]; square=square[good]
        if cube is not None:cube=cube[good]
        if fourth is not None:fourth=fourth[good]
        classes=[val[good] for val in classes]
        powers=[None]+[val[good] for val in powers[1:]]
        shifted=[val[good] for val in shifted]
    return packed, np.stack(shifted,axis=1)

"""Benchmark the vectorized row-generation and c3 gate for one degree band."""


@cache
def row_choices(n,i,d):
    return [a for a in range(1<<n) if not ((a>>i)&1) and a.bit_count()==d]


@cache
def pair_table(n,j,dj,i,di):
    pair = np.zeros((2,256), dtype=np.uint64)
    for a in row_choices(n,j,dj):
        for k,b in enumerate(row_choices(n,i,di)):
            v, w = (a>>i)&1, (b>>j)&1
            outside = ~((1<<j)|(1<<i))
            if (v and not w and not(b&outside&~a)) or (w and not v and not(a&outside&~b)):
                continue
            swapped = b ^ ((((b>>i)^(b>>j))&1)*((1<<i)|(1<<j)))
            pair[0,a] |= 1<<k
            if a <= swapped:pair[1,a] |= 1<<k
    return pair


@cache
def budget_table(n,i,d):
    choices=row_choices(n,i,d)
    return np.array([[sum(1<<u for u,r in enumerate(choices) if (r&hist).bit_count()<=left)
                      for hist in range(256)] for left in range(8)],dtype=np.uint64)


def degree_band(degrees, stop=0, cap=19, algebra=False):
    n = len(degrees)
    arcs = sum(degrees)
    row_opts = [row_choices(n,i,d) for i,d in enumerate(degrees)]
    pairs, ordered, budgets = {}, {}, []
    for i, choices in enumerate(row_opts):
        for j in range(i):
            pairs[j,i] = pair_table(n,j,degrees[j],i,degrees[i])
        for j in range(i+1,n):
            for h in range(j+1,n):
                if degrees[j]!=degrees[h]:continue
                ordered[i,j,h] = np.uint64(sum(1<<u for u,r in enumerate(choices)
                                                if ((r>>j)&1) or not ((r>>h)&1)))
        budgets.append(budget_table(n,i,degrees[i]))
    transpose = np.array([sum(1<<(8*j) for j in range(n) if r>>j&1) for r in range(256)],
                         dtype=np.uint64)
    select = transpose * np.uint64(255)
    ones = np.uint64(0x0101010101010101)
    dsum = np.array([sum(degrees[j] for j in range(n) if r>>j&1) for r in range(256)],dtype=np.uint16)
    masks = [np.array(q,dtype=np.uint8) for q in row_opts]
    hist_counts = [0]*n
    leaves = passed = 0
    target = cap-arcs
    survivors=[0]*9
    def visit(i, packed, columns, rp, sc):
        nonlocal leaves, passed
        if stop and leaves>=stop:return
        for start in range(0,len(packed),16384):
            p,t,v,s = (a[start:start+16384] for a in (packed,columns,rp,sc))
            if stop and leaves>=stop:return
            hist_counts[i] += len(p)
            history = [(t >> (8*j)).astype(np.uint8) for j in range(n)]
            opts = budgets[i][np.minimum(target-v,7),history[i]]
            for j in range(i):
                row = (p>>(8*j)).astype(np.uint8)
                if degrees[i] == degrees[j]:
                    same = ((history[i]^history[j])&((1<<j)-1)) == 0
                    opts &= pairs[j,i][same.view(np.uint8), row]
                else:
                    opts &= pairs[j,i][0,row]
            for j in range(i+1,n):
                for h in range(j+1,n):
                    if degrees[j]==degrees[h]:
                        opts &= np.where(history[j]==history[h], ordered[i,j,h], np.uint64(2**64-1))
            bits = np.unpackbits(opts.view(np.uint8).reshape(-1,8), axis=1, bitorder='little')
            parent, child = np.nonzero(bits[:,:len(masks[i])])
            if not len(parent):continue
            r = masks[i][child]
            hi = history[i][parent]
            pc = p[parent]
            new_rp = v[parent] + np.bitwise_count(r&hi)
            tri = np.bitwise_count(pc & (hi.astype(np.uint64)*ones) & select[r])
            new_sc = s[parent] + dsum[r] + tri
            if i+1==n:
                cost = arcs+new_rp.astype(np.int16)
                c2 = 196-9*cost
                c3 = 560-54*cost+27*(new_sc.astype(np.int16)-8*new_rp.astype(np.int16))
                leaves += len(r)
                viable=(c3>0)&(c3<32*c2)
                passed += int(np.count_nonzero(viable))
                if algebra and viable.any():
                    codes=(pc | (r.astype(np.uint64)<<(8*i)))[viable]
                    costs=cost[viable]; reciprocals=new_rp[viable].astype(np.int64); scs=new_sc[viable]
                    for begin in range(0,len(codes),16384):
                        section=slice(begin,begin+16384)
                        tail=check(codes[section],costs[section],reciprocals[section],scs[section],survivors)
                        if tail is not None:
                            for code,coef in zip(tail[0].tolist(),tail[1].tolist()):
                                rows=[(code>>(8*j))&255 for j in range(8)]
                                if exact_tail(rows,coef):
                                    raise ArithmeticError(f"Stable positive counterexample: {rows}")
            else:
                visit(i+1, pc | (r.astype(np.uint64)<<(8*i)), t[parent] | (transpose[r]<<i),
                      new_rp,new_sc)
    tic = time.monotonic()
    visit(0, np.zeros(1,np.uint64), np.zeros(1,np.uint64), np.zeros(1,np.uint8), np.zeros(1,np.uint16))
    return {"degrees":degrees,"leaves":leaves,"c3_pass":passed,"input_prefixes":hist_counts,
            "seconds":time.monotonic()-tic, "coefficient_survivors":survivors[4:]}



def check_eight_full(progress=False):
    from itertools import combinations_with_replacement
    import sys
    assert np.little_endian  # packed bytes encode rows in vertex order
    controls()
    sums=[0]*7
    start=time.monotonic()
    for L in range(2,19):
        by_size=[0]*7
        for k in range(2,9):
            if k>L or k*(k-1)<L:continue
            for deg in combinations_with_replacement(range(1,k),k):
                if sum(deg)!=L:continue
                ans=degree_band(deg,cap=18,algebra=True)
                for j,v in enumerate([ans['leaves'],ans['c3_pass'],*ans['coefficient_survivors']]):
                    by_size[j]+=v
        sums=[a+b for a,b in zip(sums,by_size)]
        if progress:
            print(L,*by_size,round(time.monotonic()-start,3),flush=True,file=sys.stderr)
    return sums


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('The certificate requires assertions; omit -O.')
    print('Representatives sent to the small-order checker:', through_seven(), flush=True)
    for cost in (19, 20, 21):
        if possible(cost):
            raise ArithmeticError(f'Unexcluded Hurwitz polynomial at cost {cost}')
    print('Eight-neuron traversal and successive filter counts:',
          check_eight_full(progress=True), flush=True)
    print(json.dumps({'interval': ['9', '9']}))
