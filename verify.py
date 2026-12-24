"""Checks for the paper "The absorption time of a card shuffling process of Lewis and Rai" (Dylan Ireland, 2026).

The program knows only the rule of the process. A deck is a string of 0 (red) and 1 (black), the top card first. If
the top and the bottom card have different colors, the top card goes to the bottom. If they have the same color, the
top card is taken out and becomes the j-th card of the new deck, where all places j are equally likely. All numbers
are whole numbers or fractions, nothing is rounded except in the printed tables.

Part 1: Lemmas 2.1 and 2.2 for every deck with at most 12 cards and every place j, for each color separately.
Part 2: the expected number of moves from every deck with n = 2, ..., 6 cards of each color, found by solving the
        linear equations of the process. Theorem 1.2, the table and the formula for tier 1 of Lewis and Rai.
Part 3: the same for m red and n > m black cards, at most 11 cards in all. Theorem 5.1.
Part 4: the average over all decks in Corollary 1.3.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
from fractions import Fraction
from itertools import combinations
from math import comb, gcd


def decks(m, n):
    """All decks with m red and n black cards."""
    for places in combinations(range(m + n), m):
        yield ''.join('0' if i in places else '1' for i in range(m + n))


def moves(w):
    """The decks after one move, a list with one deck, or with one deck for each place j = 1, ..., N."""
    if w[0] != w[-1]:
        return [w[1:] + w[0]]
    rest = w[1:]
    return [rest[:j - 1] + w[0] + rest[j - 1:] for j in range(1, len(w) + 1)]


def doubles(w, color):
    """The numbers of the gaps between two cards of this color. Gap 0 is between the bottom and the top card."""
    return [i for i in range(len(w)) if w[i - 1] == w[i] == color]


def check_lemmas(w):
    """Lemmas 2.1 and 2.2 for the deck w, in the form with two colors that Section 5 uses."""
    N, old = len(w), {c: doubles(w, c) for c in '01'}
    if w[0] != w[-1]:
        new = moves(w)[0]
        for c in '01':
            assert doubles(new, c) == [i - 1 for i in old[c]], w
        return 1
    top = w[0]
    other = '1' if top == '0' else '0'
    assert 0 in old[top], w
    successes = 0
    for j, new in enumerate(moves(w), 1):
        now = {c: doubles(new, c) for c in '01'}
        e = {c: sum(1 <= i <= j - 1 for i in old[c]) for c in '01'}
        assert e[top] <= len(old[top]) - 1, (w, j)
        if j in old[other]:
            successes += 1
            assert e[other] <= len(old[other]) - 1, (w, j)
            assert len(now[top]) == len(old[top]) - 1 and len(now[other]) == len(old[other]) - 1, (w, j)
            assert sum(now[top]) == sum(old[top]) - e[top], (w, j)
            assert sum(now[other]) == sum(old[other]) - e[other] - j, (w, j)
        else:
            assert len(now[top]) == len(old[top]) and len(now[other]) == len(old[other]), (w, j)
            assert sum(now[top]) - sum(old[top]) + e[top] in (j - 1, j), (w, j)
            assert sum(now[other]) == sum(old[other]) - e[other], (w, j)
    assert successes == len(old[other]), w
    return N


def solve(A, b):
    """The solution of A x = b for whole numbers, by elimination without fractions (Bareiss)."""
    size = len(A)
    M = [row + [v] for row, v in zip(A, b)]
    before = 1
    for i in range(size):
        p = next(r for r in range(i, size) if M[r][i] != 0)
        M[i], M[p] = M[p], M[i]
        pivot, first = M[i][i], M[i]
        for r in range(i + 1, size):
            f, row = M[r][i], M[r]
            M[r] = [0] * (i + 1) + [(pivot * row[c] - f * first[c]) // before for c in range(i + 1, size + 1)]
        before = pivot
    x = [Fraction(0)] * size
    for i in range(size - 1, -1, -1):
        x[i] = (M[i][size] - sum(M[i][c] * x[c] for c in range(i + 1, size) if M[i][c])) / Fraction(M[i][i])
    return x


def expected_moves(m, n):
    """The expected number of moves from every deck with m red and n black cards to a deck of tier 0."""
    swap = str.maketrans('01', '10')

    def name(w):  # for m = n the two colors play the same role
        return w.translate(swap) if m == n and w[0] == '1' else w

    tiers = {}
    for w in decks(m, n):
        if name(w) == w:
            tiers.setdefault(len(doubles(w, '0')), []).append(w)
    value = {w: Fraction(0) for w in tiers.get(0, [])}
    for k in sorted(tiers):
        if k == 0:
            continue
        def follow(w):  # d-moves until the two ends are equal
            steps = 0
            while w[0] != w[-1]:
                w, steps = moves(w)[0], steps + 1
            return name(w), steps
        unknown = [w for w in tiers[k] if w[0] == w[-1]]
        index = {w: i for i, w in enumerate(unknown)}
        A, b = [], []
        for w in unknown:  # N * value(w) = N + sum of the values of the N decks after the move
            row, constant = [0] * len(unknown), Fraction(m + n)
            row[index[w]] += m + n
            for z in map(name, moves(w)):
                if z in value:
                    constant += value[z]
                else:
                    end, steps = follow(z)
                    row[index[end]] -= 1
                    constant += steps
            A.append(row)
            b.append(constant)
        scale = 1
        for v in b:
            scale = scale * v.denominator // gcd(scale, v.denominator)
        x = solve(A, [int(v * scale) for v in b])
        found = {w: x[i] / scale for w, i in index.items()}
        for w in tiers[k]:
            end, steps = follow(w)
            found[w] = found[end] + steps
        value.update(found)
    return value


def bounds(m, n, K):
    """The bounds for the expected number of moves in Theorem 1.2, for m = n, and in Theorem 5.1, for m < n."""
    N, a = m + n, n - m
    H = sum(Fraction(1, k) for k in range(1, K + 1))
    main = Fraction(N * (N + 1), 4) * sum(Fraction(1, k * (k + a)) for k in range(1, K + 1))
    return main - (N if a == 0 else 2 * N) * H, main + 2 * N * H


# Table 1 of Lewis and Rai as it is printed: for n and the tier k the smallest value, the largest value for decks with
# equal ends and the largest value, each with a deck. Three entries cannot stay as they are, see below.
TABLE = {
    (2, 1): (('6', '0110'), ('6', '0110'), ('7', '0011')),
    (3, 1): (('82/7', '011010'), ('88/7', '010110'), ('103/7', '010011')),
    (3, 2): (('95/7', '001110'), ('120/7', '011100'), ('120/7', '000111')),
    (4, 1): (('1222/63', '01101010'), ('1334/63', '01010110'), ('1537/63', '01010011')),
    (4, 2): (('4600037/176148', '00111010'), ('561691/19572', '01011100'), ('5128481/176148', '01000111')),
    (4, 3): (('163571425/5460588', '00011110'), ('84904643/2730294', '01111000'), ('169032013/5460588', '00001111')),
    (5, 1): (('2878/99', '0110101010'), ('3148/99', '0101010110'), ('3571/99', '0101010011')),
    (5, 2): (('710077708867121/18420324934572', '0011101010'), ('786215418814907/18420324934572', '0101011100'),
             ('802179333539981/18420324934572', '0101000111')),
    (5, 3): (('554816010312075512538895/12684262385736134591112', '0001111010'),
             ('295681831813463606167247/6342131192868067295556', '0101111000'),
             ('592868797469283916312231/12684262385736134591112', '0100001111')),
    (5, 4): (('13189822020736497658538011/279053772486194961004464', '0000111110'),
             ('27093124726027530844991687/558107544972389922008928', '0011111000'),
             ('13468875793222692619542475/279053772486194961004464', '0000011111')),
}

# Part 1
count = 0
for N in range(2, 13):
    for m in range(1, N):
        for w in decks(m, N - m):
            count += check_lemmas(w)
print('Part 1: Lemmas 2.1 and 2.2 hold for all decks with at most 12 cards of both colors, %d moves' % count)

# Part 2
print('Part 2: expected number of moves, smallest and largest value in each tier')
for n in range(2, 7):
    value = expected_moves(n, n)
    for k in range(1, n):
        tier = {w: v for w, v in value.items() if len(doubles(w, '0')) == k}
        assert len(tier) == comb(n - 1, k) * comb(n, k), 'number of decks in the tier'
        low, high = bounds(n, n, k)
        ends = {w: v for w, v in tier.items() if w[0] == w[-1]}
        three = (min(tier.values()), max(ends.values()), max(tier.values()))
        assert low <= three[0] and three[2] <= high, ('Theorem 1.2', n, k)
        for i, (printed, deck) in enumerate(TABLE.get((n, k), ())):
            printed = Fraction(printed)
            if (n, k, i) == (3, 2, 0):  # printed 95/7, but the deck 000111 with the value 120/7 goes to this deck
                assert value[deck] == value['000111'] - 1 == three[0] == Fraction(113, 7) != printed, 'n = 3'
            elif (n, k, i) in ((4, 3, 2), (5, 4, 2)):  # right for the deck, but smaller than the entry before
                assert value[deck] == printed < three[1] == three[2], ('largest value', n, k)
            else:
                assert value[deck] == printed == three[i], ('table', n, k, i)
        print('  n = %d, tier %d: %9.4f %9.4f   Theorem 1.2: %9.4f %9.4f' % (n, k, three[0], three[2], low, high))
    for i in range(1, n):  # the formula of Lewis and Rai for tier 1
        assert value['01' * i + '10' * (n - i)] == n * n + Fraction(2 * n, 3) + i - Fraction(
            n * n + 2 * i * i - i, 4 * n * n - 1), 'formula for tier 1'
    average = sum(value.values()) / len(value)
    H = sum(Fraction(1, k) for k in range(1, n))
    pi2 = (Fraction(98696, 60000), Fraction(98697, 60000))  # these numbers enclose pi^2/6
    assert (n * n + Fraction(n, 2)) * (pi2[0] - Fraction(4, n + 1)) - 2 * n * H <= average, 'average'
    assert average <= (n * n + Fraction(n, 2)) * pi2[1] + 4 * n * H, 'average'
    largest = max(value.values())
    print('  n = %d: average over all decks %.4f, largest value %.4f for %s' % (
        n, average, largest, ' and '.join(sorted(w for w in value if value[w] == largest))))
print('  the values agree with Table 1 of Lewis and Rai for n <= 5, up to three entries: for n = 3, k = 2 the smallest')
print('  value is 113/7, not 95/7, and for n = 4, k = 3 and n = 5, k = 4 the largest value is the one for equal ends')

# Part 3
print('Part 3: m red and n black cards, m < n: largest value and bounds of Theorem 5.1')
for N in range(5, 12):
    for m in range(2, (N + 1) // 2):
        n = N - m
        value = expected_moves(m, n)
        for w, v in value.items():
            low, high = bounds(m, n, len(doubles(w, '0')))
            assert low <= v <= high, ('Theorem 5.1', w)
        low, high = bounds(m, n, m - 1)
        print('  m = %d, n = %d: %9.4f   %9.4f %9.4f' % (m, n, max(value.values()), low, high))

# Part 4
for n in range(1, 301):
    total = comb(2 * n - 1, n)
    assert sum(comb(n - 1, k) * comb(n, k) for k in range(n)) == total
    assert sum(Fraction(comb(n - 1, k) * comb(n, k), k + 1) for k in range(n)) == Fraction(2 * total, n + 1)
print('Part 4: the average of 1/(K+1) over all decks is 2/(n+1) for n <= 300')
print('CONFIRMED')
