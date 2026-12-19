"""Certify the example ranks using integer symmetric elimination."""
from pathlib import Path
import csv
from fractions import Fraction as F
base=Path(__file__).resolve().parent
with open(base/'amplitudes.csv') as fp:
    inp=csv.reader(fp)
    next(inp)
    groups=[[] for _ in range(8)]
    for line in inp:
        j,k,*v=map(int,line)
        assert 0<=j<8 and k==len(groups[j]) and len(v)==18
        assert min(v)>=0 and 10**14-10**8<sum(a*a for a in v)<=10**14
        groups[j].append(v)
assert all(len(x)==128 for x in groups)
with open(base/'rounded.csv') as fp:
    brackets=[list(map(int,x)) for x in csv.reader(fp)]
assert len(brackets)==8
def inertia(A):
    """Positive inertia from ratios of successive leading determinants."""
    D=len(A)
    last=1
    count=0
    for i in range(D):
        u=A[i][i]
        if not u:raise ArithmeticError('zero minor')
        count+=(u*last>0)
        for j in range(i+1,D):
            for k in range(j,D):
                num=A[j][k]*u-A[i][j]*A[i][k]
                r,e=divmod(num,last)
                assert not e
                A[j][k]=r
        last=u
    return count
def ranks(e,tol):
    lo=sum(sum(e[k:])>tol*10**8 for k in range(18))
    hi=sum((sum(e[k:])+18-k)>tol*10**8 for k in range(18))
    assert lo==hi
    return lo
def thresholds(i,group,ee):
    assert len(ee)==18 and all(e>0 for e in ee)
    C=[[sum(v[j]*v[k] for v in group) for k in range(18)] for j in range(18)]
    for k,e in enumerate(ee):
        for inc in (0,1):
            A=[[a-(j==l)*(e+inc)*128*10**6 for j,a in enumerate(row)] for l,row in enumerate(C)]
            assert inertia(A)==k+1-inc
    def lower(tol,length):
        return max((ranks(ee,tol+length**2/(12*m*m))+m-1)//m for m in range(1,19))
    tab=(lower(F(1,100),F(0)),lower(F(1,100),F(1,10)),lower(F(1,100),F(1,2)))
    print('Re',4000*2**(i%4),'radial order count',1+i//4,'bounds',*tab)
    return tab
tables=[thresholds(i,g,e) for i,(g,e) in enumerate(zip(groups,brackets))]
assert [t[0] for t in tables]==[13,14,14,13,2,6,11,11]
assert F(101,1000)**2>F(101,10000)
assert 1-F(1,100)-2*F(101,1000)>F(78,100)
print('PASS all 144 eigenvalue intervals and bipartite bound constants')
