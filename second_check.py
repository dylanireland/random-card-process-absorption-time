"""Second check for the paper "The absorption time of a card shuffling process of Lewis and Rai" (Dylan Ireland, 2026).

This program shares no code with verify.py and does not solve linear equations.

Part 1: for up to 8 cards of each color, and for up to 13 cards with more black than red cards, the expected number of
        moves from every deck is found by iteration in floating point arithmetic. A deck is a whole number here, and its
        binary digits are the cards. Compared with Theorems 1.2 and 5.1.
Part 2: the process is carried out with larger decks. In every run the inequalities (3.2), (3.4) and (5.1) of the proofs
        are tested in every tier, and the means are compared with Theorem 1.2.
Part 3: the limit law of Theorem 4.1, and the numbers for the second term in Section 7.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import math
import random
from collections import deque

random.seed(20261224)


def harmonic(K, power=1):
    return sum(1 / k ** power for k in range(1, K + 1))


def main_term(m, n, K):
    N = m + n
    return N * (N + 1) / 4 * sum(1 / (k * (k + n - m)) for k in range(1, K + 1))


# Part 1

def iterate(m, n):
    """Expected number of moves to a deck without red neighbors, by iteration from below, tier by tier."""
    N = m + n
    full = (1 << N) - 1

    def red_doubles(w):
        return bin(full & ~(w | (w >> 1) | ((w & 1) << (N - 1)))).count('1')

    by_tier = {}
    w = (1 << n) - 1
    while w <= full:  # all numbers below 2^N with n binary digits 1
        by_tier.setdefault(red_doubles(w), []).append(w)
        low = w & -w
        ripple = w + low
        w = ripple | (((w ^ ripple) >> 2) // low)
    value = {w: 0.0 for w in by_tier.get(0, [])}
    for k in range(1, m):
        target, steps, ends = {}, {}, []
        for w in by_tier[k]:
            z, d = w, 0
            while (z ^ (z >> (N - 1))) & 1:  # the lowest digit is the top card
                z, d = (z >> 1) | ((z & 1) << (N - 1)), d + 1
            target[w], steps[w] = z, d
            if d == 0:
                ends.append(w)
        number = {w: i for i, w in enumerate(ends)}
        equations = []
        for w in ends:
            top, rest, constant, others = w & 1, w >> 1, float(N), []
            for j in range(1, N + 1):  # the top card becomes the j-th card
                z = (rest & ((1 << (j - 1)) - 1)) | (top << (j - 1)) | ((rest >> (j - 1)) << j)
                if z in value:
                    constant += value[z]
                else:
                    constant += steps[z]
                    others.append(number[target[z]])
            stay = others.count(number[w])
            equations.append((constant, [i for i in others if i != number[w]], N - stay))
        x = [0.0] * len(ends)
        change = 1.0
        while change > 1e-10:
            change = 0.0
            for i, (constant, others, weight) in enumerate(equations):
                new = (constant + sum([x[o] for o in others])) / weight
                change = max(change, abs(new - x[i]))
                x[i] = new
        found = [x[number[target[w]]] + steps[w] for w in by_tier[k]]
        middle, H = main_term(m, n, k), harmonic(k)
        assert middle - (N if m == n else 2 * N) * H <= min(found), (m, n, k)
        assert max(found) <= middle + 2 * N * H, (m, n, k)
        value.update(zip(by_tier[k], found))
    return value


print('Part 1: largest expected number of moves, by iteration, and the decks (top card first) that have it')
for n in range(2, 9):
    value = iterate(n, n)
    worst = max(value.values())
    names = [bin(w + (1 << 2 * n))[:2:-1] for w in value if value[w] > worst - 1e-7 and w & 1 == 0]
    assert set(names) <= {'0' * i + '1' * n + '0' * (n - i) for i in range(1, n + 1)}
    print('  n = %d: %.6f  %s' % (n, worst, ' and '.join(names)))
for N in range(5, 14):
    print('  ' + ', '.join('m = %d, n = %d: %.4f' % (m, N - m, max(iterate(m, N - m).values()))
                           for m in range(2, (N + 1) // 2)))


# Parts 2 and 3

def survey(cards):
    """Number of doubles and sum of their gap numbers for the two colors, red first."""
    size, total = [0, 0], [0, 0]
    before = cards[-1]
    for i, card in enumerate(cards):
        if card == before:
            size[card] += 1
            total[card] += i
        before = card
    return size, total


def play(deck, second_term=False):
    """One run of the process until no two red cards are neighbors. Tests the inequalities of the proofs. Returns the
    number of moves, the sum of r_k/k divided by the number of cards, and A + B of Section 7."""
    cards = deque(deck)
    N = len(cards)
    size, total = survey(cards)
    K, moves, insertions, weighted, places, A, B = size[0], 0, 0, 0.0, 0.0, 0.0, 0.0
    while size[0] > 0:
        k, d, r, W = size[0], 0, 0, [0, 0]
        while True:
            while cards[0] != cards[-1]:
                cards.rotate(-1)
                d += 1
            if second_term:
                _, now = survey(cards)
                B += (now[cards[0]] - now[1 - cards[0]]) / (2 * k * N)
            card = cards.popleft()
            j = random.randrange(N) + 1
            cards.insert(j - 1, card)
            r += 1
            W[card] += j
            if cards[j - 2] != card and cards[j % N] != card:
                break
        size2, total2 = survey(cards)
        assert size2 == [size[0] - 1, size[1] - 1], 'the tier goes down by one'
        for c in (0, 1):
            up = total[c] - total2[c] + W[c]
            assert up - size[c] * r - N <= size[c] * d <= up, '(5.1)'
        if size[0] == size[1]:
            up = sum(total) - sum(total2) + sum(W)
            assert up - 2 * k * r - 2 * N <= 2 * k * d <= up, '(3.2)'
            A += (sum(total) - sum(total2)) / (2 * k)
        moves += r + d
        insertions += r
        weighted += r / k
        places += W[0] / (2 * size[0]) + W[1] / (2 * size[1])
        size, total = size2, total2
    if 2 * sum(cards) == N:
        H = harmonic(K)
        assert places - N * H - 1e-6 <= moves <= places + N * H + insertions + 1e-6, '(3.4)'
    return moves, weighted / N, A + B


def report(name, n, K, runs, deck):
    """Mean and standard deviation for decks with n cards of each color in tier K."""
    data = [play(deck) for _ in range(runs)]
    mean = sum(t for t, _, _ in data) / runs
    spread = math.sqrt(sum((t - mean) ** 2 for t, _, _ in data) / runs)
    fourth = sum((t - mean) ** 4 for t, _, _ in data) / runs
    error = spread / math.sqrt(runs)  # sampling error of the mean, and then of the standard deviation
    error2 = error / 2 * math.sqrt(fourth / spread ** 4 - 1)
    low = main_term(n, n, K) - 2 * n * harmonic(K)
    high = main_term(n, n, K) + 4 * n * harmonic(K)
    assert low - 5 * error <= mean <= high + 5 * error, 'Theorem 1.2'
    expected = math.sqrt(sum((1 - k / (2 * n)) / k ** 4 for k in range(1, K + 1)))
    assert abs(spread / n ** 2 - expected) < 0.1 + 5 * error2 / n ** 2, 'variance in Theorem 4.1'
    print('  %s, %d runs: mean %.1f +- %.1f, Theorem 1.2: %.1f %.1f' % (name, runs, mean, error, low, high))
    print('    divided by n^2: mean %.3f, standard deviation %.3f +- %.3f, main part of it %.3f' % (
        mean / n ** 2, spread / n ** 2, error2 / n ** 2, expected))
    return data


def shuffled(m, n):
    deck = [0] * m + [1] * n
    random.shuffle(deck)
    return deck


def limit(x):
    """Distribution function of the sum of X_k/k^2 over all k."""
    return 1 + 2 * sum((-1) ** m * math.exp(-m * m * x) for m in range(1, 60))


print('Part 2: the process with larger decks. The inequalities hold in every tier of every run.')
report('0^26 1^26', 26, 25, 3000, [0] * 26 + [1] * 26)
report('0^13 1^26 0^13', 26, 25, 2000, [0] * 13 + [1] * 26 + [0] * 13)
report('(01)^22 0^4 1^4', 26, 3, 2000, [0, 1] * 22 + [0] * 4 + [1] * 4)
sample = report('0^60 1^60', 60, 59, 3000, [0] * 60 + [1] * 60)
mean = sum(play(shuffled(60, 60))[0] for _ in range(1000)) / 1000
print('  1000 random decks with n = 60: mean %.1f = %.3f n^2' % (mean, mean / 3600))
for m, n in ((20, 21), (20, 24), (15, 30)):
    mean = sum(play(shuffled(m, n))[0] for _ in range(500)) / 500
    print('  500 random decks with m = %d, n = %d: mean %.1f, main term of Theorem 5.1 with K = m-1: %.1f' % (
        m, n, mean, main_term(m, n, m - 1)))

print('Part 3: 0^60 1^60, distribution function of the number of moves divided by n^2, of its main part, and the limit')
for x in (0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0):
    first = sum(t <= x * 3600 for t, _, _ in sample) / len(sample)
    second = sum(y <= x for _, y, _ in sample) / len(sample)
    print('  at %.1f: %.3f %.3f %.3f' % (x, first, second, limit(x)))
    assert abs(second - limit(x)) < 0.05 and abs(first - limit(x)) < 0.12, 'limit law'
gap = math.sqrt(sum((t / 3600 - y) ** 2 for t, y, _ in sample) / len(sample))
print('  root of the mean square difference between the first two: %.3f' % gap)
assert gap < 0.2
print('  second term: (expected number of moves - n^2 H2 - 2/3 n H)/n for 0^n 1^n')
for n, runs in ((5, 4000), (25, 1000), (50, 400), (100, 120)):
    K = n - 1
    data = [n * n * harmonic(K, 2) + n * harmonic(K, 2) + play([0] * n + [1] * n, True)[2] for _ in range(runs)]
    data = [(v - n * n * harmonic(K, 2) - 2 / 3 * n * harmonic(K)) / n for v in data]
    mean = sum(data) / runs
    error = math.sqrt(sum((v - mean) ** 2 for v in data) / runs / runs)
    print('    n = %d: %.3f +- %.3f' % (n, mean, error))
    if n == 5:  # the exact value is known from Table 1 of Lewis and Rai
        exact = (13468875793222692619542475 / 279053772486194961004464 - 25 * harmonic(4, 2) - 10 / 3 * harmonic(4)) / 5
        assert abs(mean - exact) < 5 * error, 'second term for n = 5'
    assert abs(mean) < 3, 'second term'
print('CONFIRMED')
