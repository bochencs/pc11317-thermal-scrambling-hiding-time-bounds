"""Small consistency checks for PROOF-11317.md. No package dependencies."""

from cmath import exp
from fractions import Fraction as F
from itertools import combinations, product
from math import cosh, sin, sqrt, tanh


# Pauli products are i**phase X**x Z**z. Each mask acts across all qubits.
def multiply(left, right):
    p, x, z = left
    q, y, w = right
    return (p + q + 2 * bin(z & y).count("1")) % 4, x ^ y, z ^ w


def phase(word, shift):
    return (word[0] + shift) % 4, *word[1:]


def axis(name, index):
    bit = 1 << index
    return int(name == "Y"), bit * (name in "XY"), bit * (name in "YZ")


def exact_tree(depth, group_size):
    # Vertices 1,...,2^(D+1)-1 have heap order, extra qubit a is vertex 0.
    count = 2 ** (depth + 1)
    gamma = {-1: axis("Z", 0), 0: axis("Y", 0)}
    edges = {(-1, 0): axis("X", 0)}
    for child in range(1, count):
        parent = child // 2
        if child == 1:
            edge = multiply(axis("Z", 0), axis("Z", 1))
        else:
            edge = multiply(axis("X" if child % 2 == 0 else "Y", parent), axis("Z", child))
        if child >= 2**depth:
            for extra in range(group_size - 1):
                edge = multiply(edge, axis("Z", count + (group_size - 1) * (child - 2**depth) + extra))
        edges[parent, child] = edge
        gamma[child] = phase(multiply(gamma[parent], edge), -1)
    for word in gamma.values():
        assert multiply(word, word) == (0, 0, 0)
    for left, right in combinations(gamma.values(), 2):
        assert multiply(left, right) == phase(multiply(right, left), 2)
    for (u, v), edge in edges.items():
        assert edge == phase(multiply(gamma[u], gamma[v]), 1)
        for i, word in gamma.items():
            if i == u:
                assert multiply(edge, word) == phase(gamma[v], -1)
            elif i == v:
                assert multiply(edge, word) == phase(gamma[u], 1)
            else:
                assert multiply(edge, word) == multiply(word, edge)
    for terminal in range(2**depth, count):
        bits = [terminal] + [
            count + (group_size - 1) * (terminal - 2**depth) + e for e in range(group_size - 1)
        ]
        for b in bits:
            assert [i for i, (_, x, z) in gamma.items() if (x | z) & (1 << b)] == [terminal]
    return gamma, edges


def combine(terms):
    result = {}
    for coeff, word in terms:
        if word[0] >= 2:
            coeff, word = -coeff, phase(word, 2)
        result[word] = result.get(word, 0) + coeff
    return {w: c for w, c in result.items() if c}


def times(left, right):
    return combine((c * d, multiply(u, v)) for u, c in left.items() for v, d in right.items())


def exact_reflection():
    gamma, edges = exact_tree(3, 2)
    # v=(3/5,4/5) and w=(2,1)/sqrt(5) in the terminal plane {8,13}.
    a, b = 8, 13
    v = {a: F(3, 5), b: F(4, 5)}
    w = combine([(2, gamma[a]), (1, gamma[b])])
    flip = {axis("X", a): F(1, 5)}
    reflection = times(times(w, flip), w)
    assert times(reflection, reflection) == {(0, 0, 0): 1}
    for i, word in gamma.items():
        transformed = times(times(reflection, {word: 1}), reflection)
        expected = [(1, word)] + [(-2 * v.get(i, 0) * c, gamma[j]) for j, c in v.items()]
        assert transformed == combine(expected)
    # All nonterminal links have arbitrary strengths. Terminal links have unit strength.
    hamiltonian = combine((1 if j >= 8 else j + 3, e) for (_, j), e in edges.items())
    conjugate = times(times(reflection, hamiltonian), reflection)
    change = combine([(c, w) for w, c in conjugate.items()] + [(-c, w) for w, c in hamiltonian.items()])
    direct = combine((-2 * x * y, phase(multiply(gamma[i // 2], gamma[j]), 1))
                     for i, x in v.items() for j, y in v.items())
    assert change == direct


def exact_swap_transport():
    # Three physical qubits, two replicas. V is a reversible permutation on the old qubits.
    def swap(z, i, j):
        return z ^ (((z >> i) ^ (z >> j)) & 1) * ((1 << i) | (1 << j))

    perm = (4, 2, 1, 7, 0, 5, 3, 6)

    def transport(z, inverse=False):
        return z & ~7 | (perm.index(z & 7) if inverse else perm[z & 7])

    def evolved_swap(z, i, replica):
        return transport(swap(transport(z, True), i, replica))

    def all_swaps(z):
        return evolved_swap(evolved_swap(z, 0, 3), 2, 4)

    # Every matrix unit on sites 0 and 2, every computational basis state.
    for i, j, z in product(range(4), range(4), range(32)):
        intermediary = all_swaps(z)
        physical = transport(z, True)
        assert intermediary >> 3 == ((physical & 1) | ((physical >> 1) & 2))
        if intermediary >> 3 == j:
            lhs = all_swaps((intermediary & 7) | (i << 3))
            rhs = transport((physical & ~5) | (i & 1) | ((i & 2) << 1))
            assert lhs == rhs


def exact_relative_rotation():
    # Heap labels -1,0 stand for gamma_1,gamma_2. Auxiliary index -2 stands for d_0.
    gamma, edges = exact_tree(1, 1)
    unit = (0, 0, 0)
    direction = {-2:F(0), -1:F(0), 0:F(0), 1:F(0), 2:F(3,5), 3:F(4,5)}
    w = combine([(2, gamma[2]), (1, gamma[3])])
    reflection = times(times(w, {axis("X", 2): F(1,5)}), w)

    def adjoint(matrix):
        return combine((c, phase(u, -2*u[0]+2*bin(u[1]&u[2]).count("1"))) for u,c in matrix.items())

    path = [(-2,-1), *edges]
    rotations = [(F(3,5), F(4,5)), (F(5,13), -F(12,13)), (F(7,25), F(24,25))]

    def product_evolution(setting, sector):
        result = {unit:F(1)}
        for rep in range(2):
            for j, (a,b) in enumerate(path):
                c, d = rotations[(j+rep+setting) % len(rotations)]
                term = gamma[-1] if a == -2 else edges[a,b]
                signed = d*sector if a == -2 else d
                gate = combine([(c,unit), (signed,phase(term,-1))])
                result = times(result,gate)
        assert times(adjoint(result),result) == {unit:1}
        return result

    def transported(setting):
        z = direction.copy()
        for rep in range(2):
            for j,(a,b) in enumerate(path):
                c,d = rotations[(j+rep+setting) % len(rotations)]
                t,u = c*c-d*d, 2*c*d
                z[a], z[b] = t*z[a]-u*z[b], u*z[a]+t*z[b]
        return z

    for i,j in product(range(3), repeat=2):
        plus = times(product_evolution(i,1), adjoint(product_evolution(j,1)))
        minus = times(product_evolution(i,-1), adjoint(product_evolution(j,-1)))
        reflected = times(times(reflection,plus),reflection)
        v = combine((c,gamma[k]) for k,c in direction.items() if c)
        assert reflected == times(times(v,minus),v)
        total = combine([(c,w) for w,c in plus.items()] + [(c,w) for w,c in reflected.items()])
        a,b = transported(i),transported(j)
        predicted = 4 - sum((a[k]-b[k])**2 for k in direction)
        assert times(adjoint(total),total) == {unit:predicted}


def eigenpair(length, s, m, largest):
    # Direct recurrence for (B - lambda I)x=0, without a two-mode approximation.
    kappa = 0.001/largest**2
    theta = length ** (-0.25)
    edge = [theta * kappa * m / sqrt(length), theta*s] + [1.0] * (length - 2) + [kappa / sqrt(length)]

    def residual(lam):
        x = [1, lam / edge[0]]
        for j in range(1, len(edge)):
            x.append((lam * x[-1] - edge[j - 1] * x[-2]) / edge[j])
        return lam * x[-1] - edge[-1] * x[-2], x

    scale = m * kappa**2 / (s*length)
    lo, hi = 0.99 * scale, 1.01 * scale
    sign = residual(lo)[0]
    assert sign * residual(hi)[0] < 0
    for _ in range(56):
        mid = (lo + hi) / 2
        if sign * residual(mid)[0] > 0:
            lo = mid
        else:
            hi = mid
    lam = (lo + hi) / 2
    error, x = residual(lam)
    assert abs(error) < 1e-13
    norm = sum(a**2 for a in x)
    assert min(x[0]**2, x[-1]**2) / norm >= 0.49
    h0 = (largest*kappa)**2
    assert abs(lam/scale-1) <= 10*h0
    assert abs(2/norm-1) <= 32*h0
    assert abs(2*x[-1]/norm - (-1)**(length//2)) <= 32*h0
    return lam, 2*theta*x[1]*x[2]/norm


def spectral_test():
    count = 0
    for length in (4, 6, 8, 10, 16, 32, 64, 128, 256, 512):
        for largest, m in ((1,1), (3,1), (3,3), (7,5)):
            frequency_unit = (0.001/largest**2)**2 / length
            for s in (1, 1.05, 1.25, 1.5, 1.95, 2):
                _, derivative = eigenpair(length,s,m,largest)
                h = 1e-5
                direct = (eigenpair(length,s+h,m,largest)[0] - eigenpair(length,s-h,m,largest)[0]) / (2*h)
                assert abs(derivative - direct) <= 1e-8 * frequency_unit
                assert abs(derivative*s**2 / (m*frequency_unit)+1) <= 64*(0.001/largest)**2
                count += 1
    length, largest = 6,3
    scale = length/(0.001/largest**2)**2
    pairs = [tuple(eigenpair(length,1+j/2048,m,largest)[0]*scale for m in (1,3)) for j in range(2048)]
    for tau in (1000,1011,1152.5):
        for sign in (-1,1):
            avg = sum((sin(tau*x)-sign*sin(tau*y))**2 for x,y in pairs)/len(pairs)
            assert avg > 0.9
    return count


def star_characteristics():
    fields, weights = [1, -1, 1, -1, 0], [1.1, 1.1, 1.65, 1.65, 1.93]
    beta = 2.3
    count = 0
    for mask in range(1 << len(fields)):
        omitted = [j for j in range(len(fields)) if mask & (1 << j)]
        for y in (0.03, 0.8, 3.11, 16.74):
            direct = 0j
            for signs in product([-1, 1], repeat=len(omitted)):
                term = 1
                for i, j in zip(signs, omitted):
                    term *= (1-i*tanh(beta*fields[j]))/2 * exp(1j*y*i*weights[j])
                direct += term
            square = 1
            for j in omitted:
                square *= 1-(sin(y*weights[j])/cosh(beta*fields[j]))**2
            assert abs(abs(direct)**2-square) < 1e-13
            count += 1
    return count


if __name__ == "__main__":
    for depth in (2, 3, 4):
        for size in (1, 2, 4):
            exact_tree(depth, size)
    exact_reflection()
    exact_relative_rotation()
    exact_swap_transport()
    print("Exact checks passed for 9 Pauli trees, terminal reflection, relative rotations, and swap transport.")
    print(f"Numerical checks passed for {spectral_test()} path eigenpairs and {star_characteristics()} characteristic functions.")
