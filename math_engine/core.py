import cmath, math

def companion(c):
    k=len(c)
    return [list(c)]+[[int(j==i-1) for j in range(k)] for i in range(1,k)]

def multiply(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def power(a,n):
    r=[[int(i==j) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n%2: r=multiply(r,a)
        n//=2
        if n: a=multiply(a,a)
    return r

def matrix_term(c,s,n):
    k=len(c)
    if n<k: return s[n]
    return multiply(power(companion(c),n-k+1),[[x] for x in s[::-1]])[0][0]

def characteristic(c): return [1]+[-x for x in c]

def eigenvalues(c):
    if len(c)==1: return [complex(c[0])]
    if len(c)==2:
        a,b=c; d=cmath.sqrt(a*a+4*b); return [(a+d)/2,(a-d)/2]
    a,b,d=[-x for x in c]; p=b-a*a/3; q=2*a**3/27-a*b/3+d
    delta=cmath.sqrt((q/2)**2+(p/3)**3)
    z=max([-q/2+delta,-q/2-delta],key=abs)
    u=z**(1/3) if abs(z)>1e-14 else 0j
    v=-p/(3*u) if abs(u)>1e-14 else 0j
    w=complex(-.5,math.sqrt(3)/2)
    return [u*w**j+v*w**(-j)-a/3 for j in range(3)]

def inverse(a):
    k=len(a); m=[[complex(x) for x in row]+[complex(i==j) for j in range(k)] for i,row in enumerate(a)]
    for j in range(k):
        p=max(range(j,k),key=lambda i:abs(m[i][j]))
        if abs(m[p][j])<1e-9: raise ValueError('Singular matrix')
        m[j],m[p]=m[p],m[j]; t=m[j][j]; m[j]=[x/t for x in m[j]]
        for i in range(k):
            if i!=j:
                t=m[i][j]; m[i]=[x-t*y for x,y in zip(m[i],m[j])]
    return [r[k:] for r in m]

def spectral(c,s):
    roots=eigenvalues(c); k=len(c)
    p=[[r**(k-1-i) for r in roots] for i in range(k)]
    d=[[r if i==j else 0j for j in range(k)] for i,r in enumerate(roots)]
    if any(abs(a-b)<1e-5 for i,a in enumerate(roots) for b in roots[i+1:]): return roots,p,d,None,None
    pi=inverse(p)
    vand=[[r**i for r in roots] for i in range(k)]
    weights=[r[0] for r in multiply(inverse(vand),[[x] for x in s])]
    return roots,p,d,pi,weights
