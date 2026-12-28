#!/usr/bin/env python3
"""Finite checks for the Thue-Morse draft. Standard library only. Run without -O."""
from itertools import product
from math import gcd
assert __debug__, "Run this program without -O"
I = (1,0,0,1)
def mul(a,b):
    return (a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],
            a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3])
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def scale(k,b): return tuple(k*y for y in b)
def red(M,m): return tuple(x%m for x in M)
def tr(x): return x[0]+x[3]
def det(x): return x[0]*x[3]-x[1]*x[2]
def act(x,v): return x[0]*v[0]+x[1]*v[1],x[2]*v[0]+x[3]*v[1]
def wedge(q,r):return q[0]*r[1]-q[1]*r[0]
def digit(j):return (0,1,1,j)
def transfer(word,mod=0):
    a=I
    for t in word:
        a=mul(digit(t),a)
        if mod:a=red(a,mod)
    return a
def trans(a):return a[0],a[2],a[1],a[3]
def vp(n,p):
    if n==0:return 10**8
    k=0
    while n%p==0:n//=p;k+=1
    return k
def canon(x,m):
    if gcd(x[0],m)==1:return 0,(x[1]*pow(x[0],-1,m))%m
    return 1,(x[0]*pow(x[1],-1,m))%m
def actual():
    words=[w for n in range(1,4) for w in product((1,2,3),repeat=n)]
    count=levels=digits=0
    for u,v in product(words,repeat=2):
        if u+v==v+u:continue
        count+=1
        a,b=u,v
        x,y=transfer(a),transfer(b)
        for n in range(6):
            xx,yy=mul(y,x),mul(x,y)
            if n>=2:
                levels+=1
                assert transfer(a)==x and transfer(b)==y
                t=tr(x)
                assert t==tr(y) and det(x)==det(y)==1 and t>2
                h=sub(x,y)
                z=sub(add(x,y),scale(t,I))
                assert det(h)!=0 and det(h)==tr(xx)+2-t*t
                assert mul(z,z)==scale(tr(xx)-2,I)
                assert sub(add(xx,yy),scale(tr(xx),I))==scale(t,z)
                assert mul(z,h)==sub(xx,yy)==scale(-1,mul(h,z))
                assert tr(mul(yy,xx))-2==t*t*(tr(xx)-2)
                if n==2 and len(u)==len(v)==1:
                    i,j=u[0],v[0]
                    assert tr(xx)-2==(i*j+2)**2*((i*j)**2+(i+j)**2)
                    digits+=1
                if n==2:
                    prefixes=[transfer(a+b+b),transfer(a+b+b+a+b),transfer(a+b+b+a+b+a)]
                    p3,p5,p6=prefixes
                    assert p5==mul(y,mul(x,p3)) and p6==mul(x,p5)
                    assert transfer(a+b+b)==mul(mul(y,y),x)
            a,b=a+b,b+a
            x,y=xx,yy
    print(f'Ordered noncommuting codes checked {count}. Matrix levels {levels}. Single-letter identities {digits}.')
def projective():
    checked=0
    for p,h in [(2,2),(3,1),(5,1),(7,1)]:
        for e in product((-1,0,1),repeat=4):
            t=add(I,scale(p**h,e))
            for q in ((1,0),(0,1),(1,1),(1,3),(p,1)):
                l=vp(wedge(q,act(t,q)),p)
                if l>20:continue
                k=l+3;mod=p**k
                v=q;s=set()
                for i in range(p**3):
                    s.add(canon(v,mod))
                    if i:
                        assert vp(wedge(q,v),p)==l+vp(i,p)
                    v=red(act(t,v),mod)
                assert len(s)==p**3
                assert canon(v,mod)==canon(q,mod)
                checked+=1
    print(f'Full residue balls checked {checked} across primes 2, 3, 5 and 7.')
def order3(m=12):
    # Construct positive digit words with prescribed transfers at a finite precision.
    # The code depends on m. This is a stress test of the last branch, not an
    # example of convergence to torsion for a fixed infinite tower.
    l=m+2
    modulus=3**(l+m+1)
    r=(0,-1,1,-1)
    z=add(scale(2,r),I)
    h=scale(3**l,mul(z,(0,1,1,0)))
    assert mul(z,z)==scale(-3,I) and mul(z,h)==scale(-1,mul(h,z))
    def word(a):
        # A(m) A(t) is upper unipotent, A(t) A(m) lower unipotent mod m.
        # U(x) L(y) U(z) covers any determinant-one matrix with (2,1) a unit.
        y=a[2]%modulus
        x=(a[0]-1)*pow(y,-1,modulus)%modulus
        s=(a[3]-1)*pow(y,-1,modulus)%modulus
        w=(s or modulus,modulus,modulus,y,x or modulus,modulus)
        assert transfer(w,modulus)==red(a,modulus)
        return w
    u,v=[word(add(r,scale(sign*pow(2,-1,modulus),h))) for sign in (1,-1)]
    assert u+v!=v+u
    x,y=transfer(u,modulus),transfer(v,modulus)
    b=[]
    for n in range(2*m):
        if n%2==0:
            g=red(mul(mul(y,y),x),modulus)
            assert min(vp(i,3) for i in sub(g,I))==l+n//2
            b.append(g)
        x,y=red(mul(y,x),modulus),red(mul(x,y),modulus)
    for inside in (False,True):
        q=(1,0) if not inside else act(z,(1,0))
        lines=set()
        for mask in range(1<<m):
            a=I;length=0
            for j in range(m-1,-1,-1):
                if mask>>j&1:
                    index=length//4**j
                    assert length%4**j==0
                    assert [(index+i).bit_count()%2 for i in range(3)]==[0,1,1]
                    a=red(mul(b[j],a),modulus)
                    length+=3*4**j
            if mask<2**5:
                digits=tuple(d for i in range(length) for d in (u,v)[i.bit_count()%2])
                assert transfer(digits,modulus)==a
            lines.add(canon(act(a,q),modulus))
        assert len(lines)==1<<m
        print(f'Order-three finite model, starting on fixed residue line {inside}, {len(lines)} distinct classes mod 3^{l+m+1}.')
    print('Test code U',u,'V',v)
def at_two():
    # Test the comparison of the central displacement with the error using actual words.
    count=0
    for i,j in product(range(1,8),repeat=2):
        if i==j or i*j%2:continue
        mod=2**96;x,y=digit(i),digit(j)
        q=(1,0)
        for n in range(19):
            if n==18:
                l=vp(wedge(q,act(x,q)),2)
                assert l<70 and min(vp(z,2) for z in sub(x,y))>=l+7
                assert red(x,4) in (I,red(scale(-1,I),4))
                a=I;classes=set()
                for k in range(128):
                    classes.add(canon(act(a,q),2**(l+7)))
                    a=red(mul((x,y)[k.bit_count()%2],a),mod)
                assert len(classes)==128
                count+=1
            x,y=red(mul(y,x),mod),red(mul(x,y),mod)
    print('Two-adic prefix tests at level 18 with 128 distinct classes each',count)
if __name__=='__main__':
    actual();projective();at_two();order3()

