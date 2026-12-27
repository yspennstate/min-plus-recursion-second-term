"""Exact check of the one-step identity for the distribution function.

For X_0 = 1 and X_{n+1} = A+B or min(A,B) (probability 1/2 each):
    P(X_{n+1} <= k) = P(X_n <= k) - (1/2) P(A <= k, B <= k, A+B > k),
where A, B are independent copies of X_n.  Depths 1..8, all integer
thresholds k in 0..2^n, integer arithmetic only.  Run: python3 check_identity.py
"""
from collections import defaultdict

weights = {1: 1}          # law of X_0 as integer weights
checked = 0
for n in range(1, 9):
    new = defaultdict(int)
    total = sum(weights.values())
    for i, wi in weights.items():
        for j, wj in weights.items():
            new[i + j] += wi * wj
            new[min(i, j)] += wi * wj
    if sum(new.values()) != 2 * total**2:
        raise SystemExit('FAIL: total mass')
    cumulative = 0
    for k in range(2**n + 1):
        cumulative += new.get(k, 0)
        mass = sum(w for i, w in weights.items() if i <= k)
        crossing = sum(wi * wj for i, wi in weights.items() if i <= k
                       for j, wj in weights.items() if j <= k and i + j > k)
        if cumulative != 2 * total * mass - crossing:
            raise SystemExit(f'FAIL at depth {n}, threshold {k}')
        checked += 1
    weights = dict(new)
print(f'PASS: {checked} exact identities')
