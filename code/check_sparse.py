"""Two exact partition-function algorithms at finite times."""
from fractions import Fraction
from itertools import combinations
from math import comb


def kernel(n,x):
    if abs(x)>n or (n+x)%2:
        return 0
    return Fraction(comb(n,(n+x)//2),2**n)


def dense(n, factors):
    mass = {0: Fraction(1)}
    for i in range(1,n+1):
        mass = {x: (mass.get(x-1,0)+mass.get(x+1,0)) * factors.get((i,x),1)/2
                for x in range(-i,i+1,2)}
    return sum(mass.values())


def sparse(factors):
    arrivals = {}
    for (i,x), weight in sorted(factors.items()):
        subtotal = kernel(i,x)
        for (j,y), earlier in arrivals.items():
            if j<i:
                subtotal += earlier*kernel(i-j,x-y)
        arrivals[i,x] = (weight-1)*subtotal
    return 1+sum(arrivals.values())


if __name__ == '__main__':
    sites = [(1,-1),(1,1),(2,0),(3,3),(5,-3),(6,2),(9,-1),(9,5)]
    total = 0
    for k in range(len(sites)+1):
        for selection in combinations(sites,k):
            factors = {v: 2+(v[0]-v[1])%5 for v in selection}
            assert dense(12,factors) == sparse(factors)
            total += 1
    print("configurations",total,"length",12,"full configuration value",sparse(factors))
