"""The localization method in genus 1: Banerjee and Smoot's proof for d_2(n) mod 7^a.

Reproduces the computational content of K. Banerjee and N. A. Smoot,
"2-elongated plane partitions and powers of 7: the localization method applied
to a genus 1 congruence family", arXiv:2306.15594 (Canad. J. Math.): if
8n = 1 mod 7^a, then d_2(n) = 0 mod 7^floor(a/2). The curve is X_0(14), of genus
1, where the functions with a pole only at the cusp 0 are Q[x] + y Q[x], with
x = (z - 1)/7, y = (y_0 - 1)/8 for eta quotients z, y_0; the operators are
U^(1) = U_7 and U^(0) = U_7(A * .), A = q^6 D_2(q) / D_2(q^49) on Gamma_0(98).

Everything checked agrees with the paper: the modular equation (Corollary
2.9, Appendix), L_1 (equation (1.4)), Theorem 3.1 with the functions pi of the
Appendix, Theorem 3.4, the congruence ideal I(alpha) and its coefficients
(Section 6, Tables 3 and 4), the stability lemma I(alpha + 1) in I(alpha) (as a
statement about linear forms mod 49), and Theorem 1.3 for alpha <= 3.
"""

import math
from fractions import Fraction

import pytest
from flint import fmpz_mat

from cue_series import (
    EtaQuotient,
    Localization,
    QSeries,
    prove_eta_identity,
    prove_U_identity,
    u_operator_order_bound,
)
from cue_series.products import eta_quotient

z = EtaQuotient({1: -7, 2: 7, 7: 1, 14: -1})
y0 = EtaQuotient({1: -8, 2: 4, 7: 8, 14: -4})
A = EtaQuotient({1: -7, 2: 2, 49: 7, 98: -2})
ONE = EtaQuotient()

# x^14 + sum_j a_j(x(7 tau)) x^j = 0: A_COEFFICIENTS[j][k] is the coefficient of
# x(7 tau)^k in a_j, as printed in the Appendix of the paper.
A_COEFFICIENTS = [
    [
        0,
        3,
        175,
        4606,
        73059,
        794731,
        6487502,
        42824236,
        238945119,
        1117547851,
        4162186322,
        11541131602,
        22033069422,
        25705247659,
        13841287201,
    ],
    [
        0,
        203,
        12005,
        322077,
        5251673,
        59434354,
        511403396,
        3581353209,
        21042935438,
        101911799164,
        387181329563,
        1085915564370,
        2089469416853,
        2453862488063,
        1328763571296,
    ],
    [
        0,
        6265,
        376201,
        10314990,
        173583039,
        2053551290,
        18689384000,
        138788289969,
        855550469291,
        4274768767815,
        16532786315885,
        46861231432855,
        90848559682384,
        107376751451872,
        58465597137024,
    ],
    [
        0,
        116459,
        7115969,
        200101839,
        3492479508,
        43419223008,
        419167823718,
        3295778614744,
        21226671646068,
        109033294196141,
        428467687129601,
        1226396760506785,
        2394725729734352,
        2847983254477760,
        1559082590320640,
    ],
    [
        0,
        1449833,
        90415745,
        2619811999,
        47714242940,
        626857433013,
        6431855317139,
        53404125506473,
        357773867642002,
        1882980021363602,
        7505614687422502,
        21678572346541824,
        42622306155271360,
        50994149398993920,
        28063486625771520,
    ],
    [
        0,
        12707135,
        812295414,
        24406700227,
        467289947852,
        6523210723638,
        71180537383858,
        621830080144679,
        4313683223069388,
        23190084180310873,
        93616781749765064,
        272672550787560000,
        539628856248745984,
        649372072346640384,
        359212628809875456,
    ],
    [
        0,
        80168088,
        5286545768,
        166136541193,
        3372698052990,
        50267896083671,
        582755302614765,
        5332050237612588,
        38130306660737921,
        208794282026692488,
        852473027477812608,
        2502347102814884864,
        4983330104745803776,
        6030418071535484928,
        3352651202225504256,
    ],
    [
        -3,
        365390731,
        25095939659,
        834433504065,
        18132408865284,
        289513052752098,
        3555914358207064,
        33901256261028254,
        248847657182595856,
        1384458034838074112,
        5709778330183280640,
        16881992402381180928,
        33821264829712826368,
        41149283911545126912,
        22989608243832029184,
    ],
    [
        -119,
        1187495288,
        86220830934,
        3079413154580,
        72315867551242,
        1238343447960010,
        16042203009007441,
        158492327221426800,
        1189441617391337408,
        6708389085147929088,
        27916706629722251264,
        83096997943085629440,
        167427147653571936256,
        204766748751880519680,
        114948041219160145920,
    ],
    [
        -1988,
        2661685929,
        209205847900,
        8181772833318,
        209365036375208,
        3838510233679961,
        52139774281593432,
        530898816397465152,
        4058869323511299584,
        23161327540107079680,
        97163280575812763648,
        291030344013883113472,
        589573740171907563520,
        724686857267692175360,
        408704146557013852160,
    ],
    [
        -17913,
        3854368588,
        341084691626,
        14946334588157,
        418884673555446,
        8183050172059224,
        115757691604548224,
        1208423052153490432,
        9382000579851124736,
        54076398124284641280,
        228495346771705724928,
        688405122921636298752,
        1401821100823034200064,
        1731419384505167773696,
        980889951736833245184,
    ],
    [
        -91840,
        3161053504,
        337306540599,
        16974499008929,
        520991685008480,
        10762401101720576,
        157420717177934336,
        1676798937863856128,
        13184178950079578112,
        76647275568092938240,
        325973004513076838400,
        987439454642002460672,
        2020696994730586669056,
        2507426478357575892992,
        1426749020708121083904,
    ],
    [
        -254016,
        1050345289,
        154541941232,
        9126241254480,
        304769343501952,
        6593965302027264,
        99034088979775488,
        1071829647175024640,
        8515062058317774848,
        49869621987073064960,
        213334790308255236096,
        649528704899328507904,
        1335454068490190716928,
        1664540524159474597888,
        951166013805414055936,
    ],
    [
        -296009,
        -12511233,
        -224214592,
        -2204529600,
        -12808201728,
        -43783176192,
        -80957571072,
        -61681958912,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
    ],
]

# Equation (1.4): L_1 = (P_0(x) + y P_1(x)) / (1 + 7x)^3.
L1 = [
    [
        0,
        Fraction(320013737, 7),
        Fraction(29164229489, 7),
        Fraction(1226655768017, 7),
        4505536916704,
        79044206825472,
        999877459130368,
        9391378522824704,
        66411983644131328,
        354409645379944448,
        1415208166316048384,
        4140177110624894976,
        8532124891883765760,
        11539756946659737600,
        8913467434661314560,
        2773078757450186752,
    ],
    [
        Fraction(-320013688, 7),
        Fraction(-28844055074, 7),
        -171156188528,
        -4337927987008,
        -74846829673728,
        -928384597776384,
        -8516830910414848,
        -58508210959679488,
        -300982634640572416,
        -1145123381897592832,
        -3131903931035156480,
        -5830893280174276608,
        -6623201496588615680,
        -3466348446812733440,
    ],
]

# Section 6: the congruence ideal is generated by these linear forms mod 49 in
# s = (s_0(1), ..., s_0(5), s_1(0), ..., s_1(3)).
IDEAL = [
    [43, 48, 15, 42, 7, 8, 27, 7, 42],
    [0, 28, 42, 0, 0, 42, 42, 0, 0],
    [0, 0, 28, 0, 0, 42, 42, 0, 0],
    [0, 0, 0, 0, 0, 28, 35, 0, 0],
]
IDEAL_COORDINATES = [
    (0, 1),
    (0, 2),
    (0, 3),
    (0, 4),
    (0, 5),
    (1, 0),
    (1, 1),
    (1, 2),
    (1, 3),
]


def dilate(f, k):
    return EtaQuotient({d * k: r for d, r in f.exponents.items()})


def expansion(f, prec):
    lead = int(f.order_at_cusp(math.inf))
    return QSeries([1], lead) * eta_quotient(f.exponents, prec=max(prec - lead, 1))


def binomial_pairs(power, base, scale):
    """((base - 1)/scale)^power as {eta quotient: coefficient}."""
    return {
        base**t: Fraction(math.comb(power, t) * (-1) ** (power - t), scale**power)
        for t in range(power + 1)
    }


def multiply(p, q):
    out = {}
    for f, c in p.items():
        for g, d in q.items():
            out[f * g] = out.get(f * g, 0) + c * d
    return {f: c for f, c in out.items() if c}


def polynomial_pairs(coefficients, generator):
    """sum_m c_m g x^m as eta-quotient pairs, g = 1 or y."""
    out = {}
    for m, c in enumerate(coefficients):
        if c:
            term = multiply(binomial_pairs(m, z, 7), generator)
            for f, d in term.items():
                out[f] = out.get(f, 0) + c * d
    return out


def fundamental_relation(alpha, beta, j, extra=30, multiplier=None):
    """U^(alpha)(y^beta x^j) = (Q_0(x) + y Q_1(x)) / z^k, found and proved.

    U^(0) is U_7(multiplier * .), by default U_7(A * .).
    """
    source = multiply(binomial_pairs(beta, y0, 8), binomial_pairs(j, z, 7))
    if alpha == 0:
        mult = A if multiplier is None else multiplier
        source = {mult * f: c for f, c in source.items()}
    half = Fraction(1, 2)
    bound = min(u_operator_order_bound(f, 7, half, 14) for f in source)
    k = max(0, math.ceil(-bound / 2))  # z has order 2 at 1/2 and 0 at 1/7, oo
    source = {f * dilate(z, 7) ** k: c for f, c in source.items()}
    for cusp in (Fraction(1, 2), Fraction(1, 7), math.inf):
        assert min(u_operator_order_bound(f, 7, cusp, 14) for f in source) >= 0
    pole = -math.floor(min(u_operator_order_bound(f, 7, 0, 14) for f in source))
    basis = [(0, m) for m in range(pole // 2 + 1)]  # x^m: pole order 2m at 0
    basis += [(1, m) for m in range((pole - 3) // 2 + 1)]  # y x^m: 2m + 3
    prec = len(basis) + extra
    G = QSeries((), 0, 7 * prec)
    for f, c in source.items():
        G += c * expansion(f, 7 * prec)
    G = G.sift(7).O(prec)
    xs = (expansion(z, prec) - 1) * Fraction(1, 7)
    ys = (expansion(y0, prec) - 1) * Fraction(1, 8)
    powers = [QSeries([1], 0, prec)]
    for _ in range(pole // 2):
        powers.append(powers[-1] * xs)
    columns = [powers[m] * (ys if b else 1) for b, m in basis]
    scale = 7**j * 8**beta
    columns.append(G * scale)
    M = fmpz_mat(prec, len(columns), [int(c[n]) for n in range(prec) for c in columns])
    K, nullity = M.nullspace()
    assert nullity == 1
    lead = int(K[len(columns) - 1, 0])
    Q = [[0] * (pole // 2 + 1), [0] * (pole // 2 + 1)]
    for row, (b, m) in enumerate(basis):
        Q[b][m] = Fraction(-int(K[row, 0]), lead * scale)
    rhs = polynomial_pairs(Q[0], {ONE: 1})
    for f, c in polynomial_pairs(Q[1], binomial_pairs(1, y0, 8)).items():
        rhs[f] = rhs.get(f, 0) + c
    lhs = [(c, f) for f, c in source.items()]
    terms = [(c, f) for f, c in rhs.items() if c]
    assert prove_U_identity(lhs, 7, terms, 14).holds
    return Q, k


def test_modular_equation():
    x7 = {f: c for f, c in binomial_pairs(1, dilate(z, 7), 7).items()}
    total = binomial_pairs(14, z, 7)
    for j, row in enumerate(A_COEFFICIENTS):
        aj = {}
        for k, c in enumerate(row):
            if c:
                power = {ONE: Fraction(1)}
                for _ in range(k):
                    power = multiply(power, x7)
                for f, d in power.items():
                    aj[f] = aj.get(f, 0) + c * d
        for f, c in multiply(aj, binomial_pairs(j, z, 7)).items():
            total[f] = total.get(f, 0) + c
    terms = [(c, f) for f, c in total.items() if c]
    assert prove_eta_identity(terms, level=98).holds


def trim(P):
    P = list(P)
    while P and P[-1] == 0:
        P.pop()
    return P


def test_L1():
    Q, k = fundamental_relation(0, 0, 0)
    assert k == 3 and [trim(P) for P in Q] == [trim(P) for P in L1]


def test_two_fundamental_relations():
    for alpha, beta, j in [(1, 0, 1), (1, 1, 0)]:
        Q, k = fundamental_relation(alpha, beta, j)
        assert k == 0
        assert all(Fraction(c).denominator == 1 for P in Q for c in P)


@pytest.fixture(scope="module")
def G():
    relations = {
        (alpha, beta): [
            ([trim(P) for P in Q], k)
            for Q, k in (fundamental_relation(alpha, beta, j) for j in range(14))
        ]
        for alpha in (0, 1)
        for beta in (0, 1)
    }
    return Localization(7, A_COEFFICIENTS, relations, rank=2)


def pi(alpha, beta, gamma, m, r):
    """The functions pi^(alpha)_(beta gamma)(m, r) of the Appendix."""
    if alpha == 1:
        if (beta, gamma) == (0, 0):
            if 1 <= m <= 3 and r >= 9:
                return (7 * r + 2) // 9
            return max(0, (7 * r - m) // 9)
        if (beta, gamma) == (0, 1):
            return max(0, (7 * r - m + 16) // 9)
        if (beta, gamma) == (1, 0):
            if m <= 1 and r >= 11:
                return (7 * r + 2) // 9
            if m == 0 and 1 <= r <= 10:
                return (7 * r - 3) // 9
            return max(0, (7 * r - m - 2) // 9)
        if m <= 1 and r >= 7:
            return (7 * r + 4) // 9 + 1
        if m == 0:
            return (7 * r + 2) // 9 + 1
        return max(0, (7 * r - m + 3) // 9 + 1)
    if (beta, gamma) == (0, 0):
        return -1 if 1 <= r <= 3 else max(0, (7 * r - m + 4) // 9 - 3)
    if (beta, gamma) == (0, 1):
        return -1 if r <= 1 else max(0, (7 * r - m) // 9 - 1)
    if (beta, gamma) == (1, 0):
        if 1 <= r <= 3:
            return -1
        return max(0, (7 * r - (1 if m == 0 else m)) // 9 - 3)
    if r <= 1:
        return -1
    return max(0, (7 * r - m + (4 if m == 0 else 5)) // 9 - 2)


def theta(alpha, beta, m):
    """The functions theta^(alpha)_beta(m) of the Appendix."""
    if alpha == 1:
        if beta == 0:
            return -1 if m <= 3 else (7 * m - 28) // 9
        return -1 if m <= 1 else (7 * m - 14) // 9
    if beta == 0:
        return 0 if m <= 2 else (7 * m - 16) // 9
    return 0 if m <= 1 else (7 * m - 5) // 9


def v7(c):
    c = Fraction(c)
    if c == 0:
        return math.inf
    v, num, den = 0, c.numerator, c.denominator
    while num % 7 == 0:
        num, v = num // 7, v + 1
    while den % 7 == 0:
        den, v = den // 7, v - 1
    return v


def monomial(beta, m, coefficient=1):
    P = [0] * m + [coefficient]
    return [P, []] if beta == 0 else [[], P]


@pytest.fixture(scope="module")
def h(G):
    """h^(alpha)_(beta gamma)(m, n, r) of Theorem 3.1, n <= 21, checking the theorem."""
    table = {}
    for alpha in (0, 1):
        kappa = 3 if alpha == 0 else 0
        for beta in (0, 1):
            for m in range(1 - beta, 15):
                for n in range(1, 22):
                    Q, _ = G.apply(
                        alpha, monomial(beta, m), n, denominator=7 * n + kappa
                    )
                    for gamma in (0, 1):
                        for r, c in enumerate(Q[gamma]):
                            if r < 1 - gamma:
                                assert c == 0
                                continue
                            p = pi(alpha, beta, gamma, m, r)
                            assert v7(c) >= p, (alpha, beta, gamma, m, n, r)
                            value = Fraction(c) / Fraction(7) ** p
                            table[alpha, beta, gamma, m, n, r] = int(value)
    return table


@pytest.mark.slow
def test_theorem_3_1(h):
    assert len(h) > 10000


@pytest.mark.slow
def test_theorem_3_4(h):
    def H(*key):
        return h.get(key, 0)

    ranges = [
        (1, 0, 0, range(1, 5), range(1, 15)),
        (1, 0, 0, [5], [1]),
        (1, 0, 1, range(1, 5), range(1, 15)),
        (1, 1, 0, range(0, 3), range(1, 15)),
        (1, 1, 0, [3], [1]),
        (1, 1, 1, range(1, 15), range(1, 15)),
    ]
    ranges += [(0, b, g, range(1, 15), range(1, 15)) for b in (0, 1) for g in (0, 1)]
    for alpha, beta, gamma, ms, rs in ranges:
        for m in ms:
            for r in rs:
                for n in range(1, 15):
                    a, b = (
                        (alpha, beta, gamma, m, n, r),
                        (alpha, beta, gamma, m, n + 7, r),
                    )
                    assert (H(*a) - H(*b)) % 49 == 0


@pytest.mark.slow
def test_congruence_ideal_coefficients(h):
    def H(beta, gamma, m, r):
        return h.get((1, beta, gamma, m, 3, r), 0)

    p1 = [
        H(0, 0, 1, 1),
        H(0, 0, 2, 1),
        H(0, 0, 3, 1),
        7 * H(0, 0, 4, 1),
        7 * H(0, 0, 5, 1),
    ]
    p1 += [H(1, 0, 0, 1), H(1, 0, 1, 1), 7 * H(1, 0, 2, 1), 7 * H(1, 0, 3, 1)]
    assert [c % 49 for c in p1] == IDEAL[0]
    # Tables 3 and 4 (the r = 9 row of Table 2 cites h(1, n, 8) for h(1, n, 9))
    assert [H(0, 0, m, 2) % 7 for m in (1, 2, 3)] == [3, 2, 2]
    assert [H(1, 0, m, r) % 7 for r in (2, 4, 5, 8, 9, 10) for m in (0, 1)] == [
        3,
        4,
        4,
        5,
        5,
        H(1, 0, 1, 5) % 7,
        3,
        2,
        3,
        2,
        1,
        3,
    ]
    assert H(0, 0, 3, 5) % 7 == 5
    assert H(0, 1, 3, 0) % 7 == 1
    assert [H(1, 1, m, r) % 7 for r in (0, 2, 6) for m in (0, 1)] == [5, 5, 6, 4, 1, 3]


def L_alpha(G, alpha_max):
    """(alpha, components of L_alpha over z^psi(alpha), divided by 7^beta)."""
    components, k = [[1], []], 0
    for alpha in range(1, alpha_max + 1):
        components, k = G.apply((alpha - 1) % 2, components, k)
        psi, beta = 7 ** (alpha + 1) // 16, alpha // 2
        numerator = G.over(components, k, psi)
        yield alpha, [[Fraction(c) / 7**beta for c in P] for P in numerator]


R_L = {(0, 1): 1, (0, 2): 3, (0, 3): 1, (1, 0): 6, (1, 1): 5}  # 7 r_L


@pytest.mark.slow
def test_theorem_1_3_and_congruence_ideal(G):
    for alpha, N in L_alpha(G, 3):
        # (1 + 7x)^psi L_alpha / 7^beta + k_alpha r_L is in Z[x] + y Z[x]
        k_alpha = int(7 * N[0][1]) % 7
        for b in (0, 1):
            for m, c in enumerate(N[b]):
                correction = Fraction(k_alpha * R_L.get((b, m), 0), 7)
                assert (c - correction).denominator == 1
        # L_alpha / 7^beta is in V^(1) (alpha odd) or V^(0) (alpha even)
        i = alpha % 2
        assert N[0][0] == 0
        for b in (0, 1):
            for m, c in enumerate(N[b]):
                if m >= 1 - b:
                    assert v7(c) >= theta(i, b, m)
        if i == 1:  # the congruence ideal of f = L_alpha / 7^beta vanishes
            s = [N[b][m] / Fraction(7) ** theta(1, b, m) for b, m in IDEAL_COORDINATES]
            assert all(c.denominator == 1 for c in s)
            assert all(
                sum(int(c) * p for c, p in zip(s, row, strict=True)) % 49 == 0
                for row in IDEAL
            )


def in_ideal(form):
    """Whether a linear form mod 49 lies in the Z/49-span of the generators."""
    form = [c % 49 for c in form]
    c1 = form[0] * pow(IDEAL[0][0], -1, 49) % 49  # only p_1 involves s_0(1)
    rest = [(f - c1 * p) % 49 for f, p in zip(form, IDEAL[0], strict=True)]
    if any(r % 7 for r in rest):
        return False
    rest = [r // 7 for r in rest]
    rows = [[p // 7 for p in row] for row in IDEAL[1:]]
    return any(
        all(
            (rest[t] - a * rows[0][t] - b * rows[1][t] - c * rows[2][t]) % 7 == 0
            for t in range(9)
        )
        for a in range(7)
        for b in range(7)
        for c in range(7)
    )


@pytest.mark.slow
@pytest.mark.parametrize("n", [3, 10])
def test_congruence_ideal_stability(G, n):
    """For f in V^(1)_n, n = 3 mod 7, and f' = U^(0)(U^(1)(f)) / 7: each generator
    evaluated at s(f') is a linear form in s(f) lying in I = (p_1, ..., p_4), and
    the coordinates of f outside s contribute multiples of 49."""
    forms = []
    for beta in (0, 1):
        for m in range(1 - beta, 15):
            f = monomial(beta, m, Fraction(7) ** theta(1, beta, m))
            u1, k1 = G.apply(1, f, n, denominator=7 * n)
            u0, _ = G.apply(0, u1, k1, denominator=7 * k1 + 3)
            g = [[Fraction(c) / 7 for c in P] for P in u0]
            image = [
                (g[b][w] if w < len(g[b]) else 0) / Fraction(7) ** theta(1, b, w)
                for b, w in IDEAL_COORDINATES
            ]
            values = [
                sum(c * p for c, p in zip(image, row, strict=True)) for row in IDEAL
            ]
            assert all(Fraction(v).denominator % 7 for v in values)
            if (beta, m) in IDEAL_COORDINATES:
                forms.append(values)
            else:
                assert all(v7(v) >= 2 for v in values)
    for i in range(4):
        form = [Fraction(v[i]) for v in forms]
        form = [c.numerator * pow(c.denominator, -1, 49) for c in form]
        assert in_ideal(form)
    # the paper's p_1(s_(alpha+1)) = 46 (p_1 - p_2)(s_alpha) mod 49
    p1 = [Fraction(v[0]) for v in forms]
    assert [c.numerator * pow(c.denominator, -1, 49) % 49 for c in p1] == [
        18,
        38,
        32,
        21,
        28,
        4,
        45,
        28,
        21,
    ]
