"""The test P(x)=|x|^2 in the occupation identity forces a mass bound (lemma on the mass).

For a summary with exact forecast (Z = u), A_g |x|^2 = (1-lam) + sum_z k_z (|u-R_z|^2 - |R_z|^2).
Check on random finite charts with exact arithmetic, then the consequence
  nu(Gamma) = 1 + sum_z pi_z |R_z - q|^2 - int sum_z k_z |u - R_z|^2 dnu  <=  2 + n R^2
on two small examples.
"""
from fractions import Fraction as Fr
import random

random.seed(7)
def dot(a, b):
    return sum(x * y for x, y in zip(a, b))
def sub(a, b):
    return [x - y for x, y in zip(a, b)]
def nrm2(a):
    return dot(a, a)

dim = 4
for trial in range(200):
    nz, nv = random.randint(1, 3), random.randint(1, 3)
    R = [[Fr(random.randint(-5, 5), 3) for _ in range(dim)] for _ in range(nz)]
    V = [[Fr(random.randint(-5, 5), 3) for _ in range(dim)] for _ in range(nv)]
    w = [Fr(random.randint(1, 9)) for _ in range(nz + nv)]
    s = sum(w)
    tz = [x / s for x in w[:nz]]
    cv = [x / s for x in w[nz:]]
    u = [sum(tz[z] * R[z][c] for z in range(nz)) + sum(cv[l] * V[l][c] for l in range(nv)) for c in range(dim)]
    e = sum(tz)
    b = e + sum(cv[l] * nrm2(sub(V[l], u)) for l in range(nv))
    if b == 0:
        continue
    lam = e / b
    k = [t / b for t in tz]
    lhs = (sum(cv[l] * nrm2(V[l]) for l in range(nv)) - nrm2(u)) / b
    rhs = (1 - lam) + sum(k[z] * (nrm2(sub(u, R[z])) - nrm2(R[z])) for z in range(nz))
    assert lhs == rhs, (lhs, rhs)
print("A_g|x|^2 formula: 200 random exact charts OK")

# example 2 (law diffusion): R_a=((1,1),(1,0)), R_b=((1,1),(0,1)), q=((1,1),(1/2,1/2)), nu mass 3/2
Ra = [1, 1, 1, 0]; Rb = [1, 1, 0, 1]; q = [1, 1, Fr(1, 2), Fr(1, 2)]
bound = 1 + Fr(1, 2) * nrm2(sub(Ra, q)) + Fr(1, 2) * nrm2(sub(Rb, q))
print("example 2: 1 + sum pi |R-q|^2 =", bound, " (nu mass 3/2; killing charts sit at R_z, so equality)")
# example 3 (Never mixing): R_z=(0,(1,0)), R_dag=(0,(0,1)), q=(0,(1/2,1/2)); nu = 3/4 chart Q + 1/2 atom
Rz = [0, 1, 0]; Rd = [0, 0, 1]; q3 = [0, Fr(1, 2), Fr(1, 2)]
bound3 = 1 + Fr(1, 2) * nrm2(sub(Rz, q3)) + Fr(1, 2) * nrm2(sub(Rd, q3))
kterm = Fr(3, 4) * Fr(2, 3) * nrm2(sub(q3, Rz))   # chart Q: mass 3/4, k_z = 2/3, source q
print("example 3: 1 + sum pi|R-q|^2 - int k|u-R|^2 =", bound3 - kterm, " (nu mass 5/4)")
