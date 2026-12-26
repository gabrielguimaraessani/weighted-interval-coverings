"""Enumeration and projection for the finite interval model.

The paper studies n=2 with explicit rules, classes (1, 3) and prefixo=False.
All interval decisions use exact arithmetic. Run counts.py for the public CLI.
"""
from math import ceil, floor, gcd
if __package__:
    from .quadratico import Quad as Q, unir
else:
    from quadratico import Quad as Q, unir


def padroes(m, n, regra, classes, prefixo):
    """Return the distinct joint step tables, indexed by 4*(p mod 4) + (q mod 4)."""
    a, b, c = map(int, regra)
    u, v, w, z = (2, 1, 3, 1) if prefixo else (m, 1, m*n+1, n)
    estados, mapas = set(), set()
    while (u % 4, v % 4, w % 4, z % 4) not in estados:
        u, v, w, z = u % 4, v % 4, w % 4, z % 4
        estados.add((u, v, w, z))
        for nu in classes:
            tabela = []
            for p in range(4):
                for q in range(4):
                    k = (p*u + q*w) * (p*v + q*z) * nu % 4
                    tabela.append(a if k % 2 == 0 else b if k == 1 else c)
            mapas.add(tuple(tabela))
        u, v = u + m*w, v + m*z
        w, z = w + n*u, z + n*v
    return sorted(mapas)


class Linha:
    def __init__(self, m, n, p, q, h, mapas):
        self.p, self.q, self.h = p, q, h
        # h d = (m p² + mn pq - n q²)/√D.
        numerador = m*p*p + m*n*p*q - n*q*q
        assert numerador > 0
        self.C = 4 * Q.D * h**3 / (numerador**2)
        self.inversa = 1 / self.C
        self.d2 = 4 * h / self.C
        self.pos = 4 * (p % 4) + q % 4
        self.passo = max(tab[self.pos] for tab in mapas)


def recortar(lo, hi, coef, constante):
    """Intersect with coef*tau < constante and keep only positive length."""
    if coef > 0:
        hi = min(hi, constante / coef)
    elif coef < 0:
        lo = max(lo, constante / coef)
    elif constante <= 0:
        return None
    return (lo, hi) if lo < hi else None


def tripla(ativos, lo, hi):
    # Use the relation determined by the three pairwise determinants.
    vetores = [(linha.p, linha.q) for linha, *_ in ativos]
    a = b = Q()
    c = d = mod = 0
    for i, (_, passo, inf, sup) in enumerate(ativos):
        p, q = vetores[(i + 1) % 3]
        r, s = vetores[(i + 2) % 3]
        det = p*s - q*r
        mod = gcd(mod, det * passo)
        if det < 0:
            inf, sup = sup, inf
        a, c = a + det*inf[0], c + det*inf[1]
        b, d = b + det*sup[0], d + det*sup[1]
    # a*tau+c < k*mod < b*tau+d
    ini = floor((a * (lo if a >= 0 else hi) + c) / mod) + 1
    fim = ceil((b * (hi if b >= 0 else lo) + d) / mod)
    for k in range(ini, fim):
        faixa = recortar(lo, hi, a, k * mod - c)
        if faixa:
            faixa = recortar(*faixa, -b, d - k * mod)
            if faixa:
                yield faixa


def projetar(ineq, lo, hi):
    # Each row means aX + bY < c + d*tau. Eliminate Y and then X.
    for _ in range(2):
        mais = [r for r in ineq if r[1] > 0]
        menos = [r for r in ineq if r[1] < 0]
        novas = [(0, a, c, d) for a, b, c, d in ineq if b == 0]
        for a, b, c, d in mais:
            for e, f, g, h in menos:
                novas.append((0, b*e-f*a, b*g-f*c, b*h-f*d))
        ineq = novas
    for _, _, c, d in ineq:
        faixa = recortar(lo, hi, -d, c)
        if not faixa:
            return None
        lo, hi = faixa
    return lo, hi


def muitas(ativos, lo, hi):
    # An integer shear reduces the number of translates to enumerate.
    meio = sorted(l.q // l.p for l, *_ in ativos)[len(ativos)//2]
    zero = Q()
    caixa = [(1, 0, 8, zero), (-1, 0, 0, zero), (0, 1, 8, zero), (0, -1, 0, zero)]
    linhas = []
    for linha, passo, inf, sup in ativos:
        p, q = linha.p, linha.q - linha.p*meio
        voltas = range(8 * min(0, q), 8 * (p + max(0, q)), passo)
        linhas.append((p, q, voltas, inf, sup))
    linhas.sort(key=lambda item: len(item[2]))

    def visitar(i, restricoes, a, b):
        p, q, voltas, inf, sup = linhas[i]
        for deslocamento in voltas:
            novas = restricoes + [(p, q, deslocamento + sup[1], sup[0]),
                                  (-p, -q, -deslocamento - inf[1], -inf[0])]
            faixa = projetar(novas, a, b)
            if faixa:
                if i + 1 == len(linhas):
                    yield faixa
                else:
                    yield from visitar(i + 1, novas, *faixa)
    yield from visitar(0, caixa, lo, hi)


def fases(alvo, j, exigencias, mapas, lo, hi):
    """Use one joint table per trial. Skip any interval already covered."""
    padrao = {tuple(tab[l.pos] for l, _ in exigencias) for tab in mapas}
    obtido = []
    for passos in sorted(padrao, reverse=True):
        maximo = min(hi, alvo.C * (j + 1 + passos[0]))
        if maximo <= lo:
            continue
        cortes = [lo, maximo]
        for (linha, k), passo in zip(exigencias, passos):
            borda = linha.C * (k + passo)
            if lo < borda < maximo:
                cortes.append(borda)
        cortes.sort()
        for a, b in zip(cortes, cortes[1:]):
            if a == b or any(l <= a and b <= r for l, r in obtido):
                continue
            ativos = []
            for (linha, k), passo in zip(exigencias, passos):
                saturou = a >= linha.C * (k + passo)
                if saturou and linha is not alvo:
                    continue
                inf = (linha.inversa, -j-1) if linha is alvo else (Q(), 0)
                sup = (Q(), passo) if saturou else (linha.inversa, -k)
                ativos.append((linha, passo, inf, sup))
            if len(ativos) <= 2:
                obtido.append((a, b))
            elif len(ativos) == 3:
                obtido.extend(tripla(ativos, a, b))
            else:
                obtido.extend(muitas(ativos, a, b))
    return unir(obtido)


def etapas(m, n, mapas, lam):
    """Yield (stage, lower time, upper time, available rows) for each slice."""
    for i in range(m):
        H, Z = 1 + i*lam, 1 + (i+1)*lam
        ultima = Linha(m, n, 1, i, H, mapas)
        lo, hi = max(H**3, ultima.C), Z**3
        if hi <= lo:
            continue
        linhas = [ultima]
        # The model imposes p <= 6, q > -p and two additional cutoffs.
        for p in range(1, 7):
            if p > 1 and (p*p - 1) * H**2 * ultima.d2 >= 36:
                break
            for q in range(i if p > 1 else i-1, -p, -1):
                h = p + q*lam
                if h <= 0:
                    break
                if h >= Z or gcd(p, q) != 1:
                    continue
                linha = Linha(m, n, p, q, h, mapas)
                if lo * (linha.d2 - ultima.d2) >= 36*h:
                    break  # d increases and h decreases as q falls
                linhas.append(linha)
        cortes = [lo, hi] + [l.h**3 for l in linhas if lo < l.h**3 < hi]
        cortes.sort()
        for a, b in zip(cortes, cortes[1:]):
            yield i, a, b, [l for l in linhas if l.h**3 <= a]


def bandas(m, n, regra="248", classes=(1, 3), prefixo=False):
    """Return the closed components for one model instance."""
    Q.corpo(m*n*(m*n+4))
    lam = Q(m*n, 1, 2*m)
    mapas = padroes(m, n, regra, classes, prefixo)
    internas, pendentes = [], []
    for i, a, b, lista in etapas(m, n, mapas, lam):
        ultima = lista[0]
        max_j = ceil(b * ultima.inversa) - 1
        max_peso = ultima.h * max_j
        for alvo in lista:
            minimo = max(1, floor(a * alvo.inversa) - alvo.passo)
            maximo = min(ceil(b * alvo.inversa) - 1, floor(max_peso / alvo.h))
            js = range(minimo, maximo + 1)
            if alvo.q == 0 and i > 0:
                # For q = 0, i > 0 retain k H_i - 9 < j <= k H_i for eligible k.
                js = (j for k in range(1, max_j + 1)
                      for j in range(max(minimo, floor(k * ultima.h - 9) + 1),
                                     min(maximo, floor(k * ultima.h)) + 1))
            for j in js:
                peso = j * alvo.h
                cubo = peso**3
                lo = max(a, j * alvo.C)
                hi = min(b, (j + 1 + alvo.passo) * alvo.C, 64*cubo)
                if lo >= hi:
                    continue
                exigencias = [(alvo, j)]
                for rival in lista:
                    if rival is alvo:
                        continue
                    k = ceil(peso / rival.h)
                    lo = max(lo, k * rival.C)
                    if lo >= hi:
                        break
                    if lo < (k + rival.passo) * rival.C:
                        exigencias.append((rival, k))
                if lo >= hi:
                    continue
                # Through j+1, a small positive X and Y=0 satisfy all phase constraints.
                corte = min(hi, (j + 1) * alvo.C)
                if len(exigencias) <= 2:
                    corte = hi
                if lo < corte:
                    internas.append((cubo / corte, cubo / lo))
                    lo = corte
                if lo < hi:
                    pendentes.append((cubo / hi, cubo / lo, cubo, alvo, j, exigencias, lo, hi))
    # Only project windows whose outer bounds can enlarge the current union.
    uniao = unir(internas)
    for esq, dire, cubo, alvo, j, exigencias, lo, hi in sorted(
            pendentes, key=lambda f: (len(f[5]), f[0])):
        if any(a <= esq and dire <= b for a, b in uniao):
            continue
        novos = [(cubo / b, cubo / a)
                 for a, b in fases(alvo, j, exigencias, mapas, lo, hi)]
        if novos:
            uniao = unir(uniao + novos)
    return uniao


def get_stage_cells(stages_map, mapas, i: int, target_q: int):
    """Return all (j, left, right, max_step) pieces for a target (1, q).

    This diagnostic view is for q >= 1. The separate q=0 cutoff of bandas
    is not applied here. Unlike bandas, do not prune already covered intervals.
    """
    if target_q < 1:
        raise ValueError("get_stage_cells requires target_q >= 1")
    cells = []
    for a, b, lista in stages_map[i]:
        ultima = lista[0]
        max_j = ceil(b * ultima.inversa) - 1
        max_peso = ultima.h * max_j
        for alvo in lista:
            if alvo.p == 1 and alvo.q == target_q:
                minimo = max(1, floor(a * alvo.inversa) - alvo.passo)
                maximo = min(ceil(b * alvo.inversa) - 1, floor(max_peso / alvo.h))
                for j in range(minimo, maximo + 1):
                    peso = j * alvo.h
                    cubo = peso**3
                    lo = max(a, j * alvo.C)
                    hi = min(b, (j + 1 + alvo.passo) * alvo.C, 64 * cubo)
                    if lo >= hi:
                        continue
                    exigencias = [(alvo, j)]
                    for rival in lista:
                        if rival is alvo:
                            continue
                        k = ceil(peso / rival.h)
                        lo = max(lo, k * rival.C)
                        if lo >= hi:
                            break
                        if lo < (k + rival.passo) * rival.C:
                            exigencias.append((rival, k))
                    if lo >= hi:
                        continue
                    corte = hi if len(exigencias) <= 2 else min(hi, (j + 1) * alvo.C)
                    if lo < corte:
                        cells.append((j, cubo / corte, cubo / lo, alvo.passo))
                        lo = corte
                    # Preserve j labels even when another cell covers this window.
                    if lo < hi:
                        for left, right in fases(alvo, j, exigencias, mapas, lo, hi):
                            cells.append((j, cubo / right, cubo / left, alvo.passo))
    return cells
