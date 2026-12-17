"""Integer-coefficient tests of the polynomial support detector and prime additions."""
from itertools import permutations
from math import comb

# Ascending coefficient lists. The empty list is zero.
def trim(a, p=0):
    a = [v % p if p else v for v in a]
    while a and not a[-1]:
        a.pop()
    return a

def add(*terms):
    a = [0]*max(map(len,terms))
    for t in terms:
        for j,v in enumerate(t):
            a[j] += v
    return trim(a)

def times(k, a):
    return trim([k*x for x in a])

def mul(*terms):
    result = [1]
    for term in terms:
        a = [0]*(len(result)+len(term))
        for i,x in enumerate(result):
            for j,y in enumerate(term):
                a[i+j] += x*y
        result = trim(a)
    return result

def power(a,n):
    return mul(*([a]*n))

def divide(a, m, p=0):
    assert m[-1] == 1
    a = trim(a,p)
    q = [0]*max(0,len(a)-len(m)+1)
    while len(a)>=len(m):
        i = len(a)-len(m)
        q[i] = a[-1]
        a = trim(add(a,[0]*i+times(-a[-1],m)),p)
    return trim(q,p),a

def diff(a):
    return trim([j*a[j] for j in range(1,len(a))])

def det(columns):
    terms = []
    for perm in permutations(range(len(columns))):
        inv = sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
        terms.append(times((-1)**inv,mul(*(columns[j][i] for i,j in enumerate(perm)))))
    return add(*terms)

def wronskian(polys):
    cols = []
    for a in polys:
        col = [a]
        for _ in range(len(polys)-1):
            col.append(diff(col[-1]))
        cols.append(col)
    return det(cols)

def taylor(a, s, j):
    return sum(comb(i,j)*a[i]*s**(i-j) for i in range(j,len(a)))

def multiplicity(a,s):
    return next(j for j in range(len(a)) if taylor(a,s,j))

def check_wronskians():
    t = [0,1]
    f = add(times(6,power(t,2)),power([-1,1],3),[2])
    assert f == power([1,1],3) and multiplicity(f,-1)==3
    # Two independent bases, in ranks 3 and 4.
    for roots,exps,s in [([0,1],[2,3],-1),([0,1,-1,2],[1,2,3,4],3)]:
        terms = [power([-r,1],n) for r,n in zip(roots,exps)]
        if len(terms)==2:
            terms = [times(6,terms[0]),terms[1],[-2]]
        w = wronskian(terms)
        assert w
        d,r = len(roots),len(terms)
        support = mul(*([-a,1] for a in roots))
        # Remove the integer factors from the rank-three product.
        denom = mul(*(power([-a,1],e) for a,e in zip(roots,exps)))
        numerator,remain = divide(mul(power(support,r-1),w),denom)
        assert not remain and len(numerator)-1 <= (r-1)*d-comb(r,2)
        cols = [[[taylor(a,s,j)] for j in range(r-1)] for a in terms]
        coeffs = [(-1)**i*det(cols[:i]+cols[i+1:])[0] for i in range(r)]
        defect = add(*(times(k,a) for k,a in zip(coeffs,terms)))
        order = multiplicity(defect,s)
        assert r-1 <= order <= (r-1)*d-comb(r-1,2)
        assert wronskian([defect]+terms[1:]) == times(coeffs[0],w)
        print("Rank, normalized degree, order at test point",r,len(numerator)-1,order)

def main():
    check_wronskians()
    m = power([-2,1],4)
    p1 = add([1],m)
    assert taylor(p1,1,0)%4 == 2
    assert all(taylor(p1,1,i)%2==0 for i in range(4))
    modulus = mul(m,p1)
    order = next(n for n in range(1,100) if divide([0]*n+[1],modulus,3)[1]==[1])
    assert order == 72
    q,rem = divide([-1]+[0]*71+[1],modulus,3)
    assert not rem
    p2 = add([1],mul(q,modulus))
    # Choose the lift with constant term 3 mod 9.
    p2 = next(a for j in range(3) for a in [add(p2,times(3*j,modulus))] if a[0]%9 == 3)
    assert trim(p2,3)==[0]*72+[1] and p2[-1]==1
    assert not divide(add(p2,[-1]),modulus)[1]
    print("Eisenstein degrees",len(p1)-1,order,"second constant mod 9",p2[0]%9)
    # Frobenius obstruction over F5.
    mod = mul([0]*8+[1],power([1,1],6),power([2,1],3))
    false = trim(add([1],[0]*125+[1],times(-1,power([1,1],25))),5)
    assert false and not divide(false,mod,5)[1]
    print("PASS")

if __name__=="__main__":
    main()
