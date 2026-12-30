"""Direct sixth moments in small cyclic examples, and the general tree count."""
from itertools import product
from math import comb


def tree():
    # Height and number of upward steps from the root.
    counts = {(0, 0): 1}
    for _ in range(12):
        after = {}
        for (h, j), n in counts.items():
            up = h+1, j+(h == 0)
            after[up] = after.get(up, 0)+n
            if h:
                after[h-1, j] = after.get((h-1, j), 0)+n
        counts = after
    return [counts[0, j] for j in range(1, 7)]


def independent_test(m, colors, vertices, special, dephased):
    # Set the two loop bases equal to the standard and Walsh bases.
    # Each active loop has its own variable. All off-loop entries are scalar.
    # After balance the scalar phases cancel. Combine adjacent letters
    # of the same basis as vectors of integer exponents.
    for delta, h, l in product(range(1, m), range(m), range(m)):
        stack = []
        for i, x, y in zip(colors, vertices, vertices[1:]):
            a, b = (i+h) % m, (i+h-delta) % m
            r, s = (x+l) % m, (y+l) % m
            for j, t, sign in ((a,r,1), (b,r,-1), (b,s,1), (a,s,-1)):
                if j != t or (dephased and j == 0):
                    continue
                basis = j == special
                if not stack or stack[-1][0] != basis:
                    stack.append((basis, [0]*m))
                stack[-1][1][j] += sign
                if not any(stack[-1][1]):
                    stack.pop()
        if stack:
            return False
    return True


def direct(m):
    # Use one representative for both translations. A walk is balanced
    # exactly if its departures and arrivals agree as multisets.
    samples = [(0,)+s for s in product(range(m), repeat=5)]
    cases = [(0,False), (1,True), (2,True)]
    failed = [0]*len(cases)
    balanced = 0
    for i in samples:
        for r in samples:
            rr = r+(0,)
            if sorted(zip(i, r)) != sorted(zip(i, rr[1:])):
                continue
            balanced += 1
            if any(i[t] == i[t-1] or r[t] == r[t-1] for t in range(6)):
                # Any immediate reversal leaves a shorter balanced walk.
                continue
            for n, case in enumerate(cases):
                if not independent_test(m, i, rr, *case):
                    failed[n] += 1
    print('cyclic side', m, 'balanced', balanced, 'losses (free axes, fixed axes at special 1 and 2)', *failed)
    return balanced, failed


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions.')
    b = tree()
    assert b == [42, 42, 28, 14, 5, 1]
    print('height counts', *b)
    for m in range(3, 7):
        reduced = sum(c*m**i*(m-1)**(5-i) for i, c in enumerate(b))
        gap = 24*comb(m, 2)*comb(m, 3)//(m*m)
        assert gap == 2*(m-1)**2*(m-2)
        print('order', m*m, 'scalar', reduced+gap, 'ordinary extremal', reduced, 'loss', gap)
        if m <= 4:
            total, lost = direct(m)
            assert total == reduced+gap
            assert lost == [gap, gap, gap if m == 3 else (m-1)*(m-2)*(2*m-3)]
