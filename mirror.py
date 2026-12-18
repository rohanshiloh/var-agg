"""var.q in NumPy, line for line: the figures quoted in the paper. Needs no q."""
import numpy as np, json, math

# ======================= the measure: a quantile, taken last =======================
def m_(a, n): return math.ceil(n*(1-a) - 1e-9)          # tail count: 5 of 500 at 99%
def var(a, x): return -np.sort(x)[m_(a, len(x)) - 1]
def es(a, x): return -np.mean(np.sort(x)[:m_(a, len(x))])
def at(a, x): return int(np.argsort(x, kind='stable')[m_(a, len(x)) - 1])

# ======================= lab data: a fixed generator =======================
def u(s, n):
    o = []
    for _ in range(n): s = 16807*s % 2147483647; o.append(s)
    return np.array(o)/2147483647
def z(s, n): v = u(s, 2*n); return np.sqrt(-2*np.log(v[:n]))*np.cos(2*np.pi*v[n:])

S = 500; SEED = 7
def hist(n): return histS(n, range(40))
def histS(n, w):
    Z = z(SEED, 6*n).reshape(6, n); m = Z[0]
    v = 1 + 1.5*np.isin(np.arange(n), list(w))
    return dict(eq=v*.012*(.8*m + .6*Z[1]), fx=v*.006*(.3*m + .954*Z[2]),
                ir=v*6*(.4*m + .917*Z[3]), cs=v*3*(.714*Z[4] - .7*m),
                vo=v*.01*(.714*Z[5] - .7*m), v=v)
ISS = ['AXL', 'BRN', 'CVO']; BETA = np.array([.8, 1.2, 1.5]); IDIO = np.array([2., 4., 6.])
def isp(H):
    n = len(H['cs']); e = z(11, 3*n).reshape(3, n)
    return dict(zip(ISS, BETA[:, None]*H['cs'] + H['v']*(IDIO[:, None]*e)))
def axid(d, n): return f'hist.1d.{d}-{d+n-1}'                # the scenario set: history, 1-day horizon, which days
def win(H, d): o = {k: v[d:d+S] for k, v in H.items() if k != 'ax'}; o['ax'] = axid(d, S); return o

P = [  # pos entity desk typ iss qty k t vol y s
 ('EQL1','LDN','eqd','eq','',2e6,0,0,0,0,0),
 ('OPC1','LDN','eqd','call','',3e4,105,.25,.2,0,0),
 ('OPP1','NYC','eqd','put','',-5e4,97,.08,.25,0,0),
 ('OPP2','TOR','eqd','put','',1.5e4,95,1,.22,0,0),
 ('EQL2','TOR','eqd','eq','',-1e6,0,0,0,0,0),
 ('FXF1','LDN','fx','fxf','',5e6,0,0,0,0,0),
 ('FXF2','NYC','fx','fxf','',-3e6,0,0,0,0,0),
 ('SWP1','NYC','rates','zero','',1e7,0,10,0,.04,0),
 ('SWP2','TOR','rates','zero','',-6e6,0,5,0,.038,0),
 ('BND1','LDN','credit','bnd','AXL',4e6,0,5,0,.04,.012),
 ('BND2','NYC','credit','bnd','BRN',3e6,0,7,0,.041,.018),
 ('BND3','TOR','credit','bnd','CVO',2.5e6,0,3,0,.039,.03)]
COLS = 'pos entity desk typ iss qty k t vol y s'.split()
P = [dict(zip(COLS, r)) for r in P]
S0 = 100.

def horner(a, c):
    b = c[0]
    for k in c[1:]: b = k + b*a
    return b
def ncdf(x):                                            # West (2005), Hart's double-precision algorithm
    x = np.asarray(x, float); a = np.abs(x); e = np.exp(-.5*a*a)
    n = e*(horner(a, [.0352624965998911, 0.700383064443688, 6.37396220353165, 33.912866078383, 112.079291497871, 221.213596169931, 220.206867912376])
           / horner(a, [.0883883476483184, 1.75566716318264, 16.064177579207, 86.7807322029461, 296.564248779674, 637.333633378831, 793.826512519948, 440.413735824752]))
    t = e/(2.506628274631*(a+1/(a+2/(a+3/(a+4/(a+.65))))))
    n = np.where(a < 7.07106781186547, n, np.where(a > 37, 0., t))
    return np.where(x > 0, 1-n, n)
def bs(cp, Sp, K, T, v):
    d1 = (np.log(Sp/K)+.5*T*v*v)/(v*np.sqrt(T)); d2 = d1-v*np.sqrt(T)
    return Sp*ncdf(d1)-K*ncdf(d2) if cp == 'call' else K*ncdf(-d2)-Sp*ncdf(-d1)
def dg(p, r, dv):                                       # delta-gamma-vega, from the sensitivities
    K, T, v = p['k'], p['t'], p['vol']
    d1 = (np.log(S0/K)+.5*T*v*v)/(v*np.sqrt(T)); dl = ncdf(d1) - (p['typ'] == 'put')
    n1 = np.exp(-.5*d1*d1)/np.sqrt(2*np.pi); g = n1/(S0*v*np.sqrt(T)); vg = S0*n1*np.sqrt(T); dS = S0*r
    return p['qty']*(dl*dS + .5*g*dS*dS + vg*dv)
def fr(p, r, dv): return p['qty']*(bs(p['typ'], S0*(1+r), p['k'], p['t'], p['vol']+dv) - bs(p['typ'], S0, p['k'], p['t'], p['vol']))
def zb(m, N, T, y, s, dy, ds):
    p0 = np.exp(-T*(y+s))
    return -N*T*p0*(dy+ds) if m == 'sb' else N*(np.exp(-T*(y+s+dy+ds)) - p0)
def strip(m, p, H, I):
    q, t = p['qty'], p['typ']
    if t == 'eq': return q*H['eq']
    if t == 'fxf': return q*H['fx']
    if t in ('call', 'put'): return dg(p, H['eq'], H['vo']) if m == 'sb' else fr(p, H['eq'], H['vo'])
    if t == 'zero': return zb(m, q, p['t'], p['y'], 0., H['ir']/1e4, 0.)
    if t == 'bnd': return zb(m, q, p['t'], p['y'], p['s'], H['ir']/1e4, (I[p['iss']] if m == 'cc' else H['cs'])/1e4)
MODELS = ['fr', 'sb', 'cc']
def buildP(PP, H, I):
    return [dict(pos=p['pos'], entity=p['entity'], desk=p['desk'], model=m, axis=H.get('ax', axid(0, len(H['eq']))), strip=strip(m, p, H, I)) for m in MODELS for p in PP]
def build(H, I): return buildP(P, H, I)

LEGACY = dict(eqd='sb', fx='sb', rates='sb', credit='sb')
TARGET = dict(eqd='fr', fx='fr', rates='fr', credit='cc')
def pick(T, c): return [r for r in T if r['model'] == c[r['desk']]]
def roll(T, g):
    if len({r['axis'] for r in T}) > 1: raise ValueError('axis')
    out = {}
    for r in T:
        k = tuple(r[x] for x in g); out[k] = out.get(k, 0) + r['strip']
    return dict(sorted(out.items()))
def rep(a, T, g): return {k: (var(a, s), es(.975, s)) for k, s in roll(T, g).items()}

E = [('ana', 'LDN', ''), ('ben', 'NYC', 'rates'), ('ben', 'TOR', 'rates'), ('cho', '', 'credit'), ('risk', '', '')]
def sees(u_, T):
    e = [x for x in E if x[0] == u_]
    return [r for r in T if any((not en or r['entity'] == en) and (not de or r['desk'] == de) for _, en, de in e)]

def euler(a, T, g):
    f = sum(r['strip'] for r in T); s = at(a, f)
    return {k: -v[s] for k, v in roll(T, g).items()}, s
def eulerK(a, T, g, w):
    f = sum(r['strip'] for r in T); i = np.argsort(f, kind='stable')[m_(a, len(f))-1+np.arange(-w, w+1)]
    return {k: -np.mean(v[i]) for k, v in roll(T, g).items()}
def incr(a, T, g):
    f = sum(r['strip'] for r in T); v = var(a, f)
    return {k: v - var(a, f - s) for k, s in roll(T, g).items()}
def scale(T, d): return [dict(r, strip=r['strip']*d.get(r['pos'], 1.)) for r in T]
def firm(a, T): return var(a, sum(r['strip'] for r in T))
def explain(a, c, T0, T1, d):
    v0 = firm(a, pick(T0, c)); v1 = firm(a, pick(T1, c)); v2 = firm(a, pick(scale(T1, d), c))
    return dict(yesterday=v0, window=v1-v0, positions=v2-v1, today=v2)

# ======================= backtesting: slide the window along one strip =======================
BS = 500
LIM = dict(credit=65e3, eqd=90e3, fx=35e3, rates=75e3, firm=150e3)
def bt_one(a, rt, hp, nz, l, t):
    v = np.array([var(a, rt[x-BS:x]) for x in t]); r = dict(day=np.array(t), VaR=v, rtpl=rt[t], hpl=hp[t], apl=hp[t]+nz)
    r.update(lim=v > l, exH=r['hpl'] < -v, exA=r['apl'] < -v, gap=(r['rtpl'] < -v) != (r['hpl'] < -v))
    r['ev'] = [[n for n, f in zip(('limit', 'exception', 'gap'), (a_, b_ | c_, d_)) if f] for a_, b_, c_, d_ in zip(r['lim'], r['exH'], r['exA'], r['gap'])]
    return r
def bt_run(a, Tf, t):
    Rr = roll(pick(Tf, LEGACY), ['desk']); Ff = roll(pick(Tf, TARGET), ['desk'])
    N = len(next(iter(Rr.values()))); Zn = 6000*z(13, 4*N).reshape(4, N)
    u = [k[0] for k in Rr] + ['firm']; rt = list(Rr.values()) + [sum(Rr.values())]; hp = list(Ff.values()) + [sum(Ff.values())]
    nz = list(Zn) + [Zn.sum(0)]
    return {uu: bt_one(a, r_, h_, n_[t], LIM[uu], t) for uu, r_, h_, n_ in zip(u, rt, hp, nz)}
def xlogy(x, y): return 0. if x == 0 else x*math.log(y)
def kupiec(p, x, n): q = x/n; return 2*((xlogy(n-x, 1-q) + xlogy(x, q)) - (xlogy(n-x, 1-p) + xlogy(x, p)))
def cind(e):                                            # Christoffersen: are exceptions clustered?
    e = np.asarray(e, int); a, b = e[:-1], e[1:]
    n = [int(((1-a)*(1-b)).sum()), int(((1-a)*b).sum()), int((a*(1-b)).sum()), int((a*b).sum())]
    p0 = n[1]/(n[0]+n[1]) if n[0]+n[1] else 0.; p1 = n[3]/(n[2]+n[3]) if n[2]+n[3] else 0.; p = (n[1]+n[3])/sum(n)
    return 2*((xlogy(n[0], 1-p0) + xlogy(n[1], p0) + xlogy(n[2], 1-p1) + xlogy(n[3], p1)) - (xlogy(n[0]+n[2], 1-p) + xlogy(n[1]+n[3], p)))
def zone(x): return 'green' if x < 5 else 'amber' if x < 10 else 'red'
def rank(x): return np.argsort(np.argsort(x, kind='stable'), kind='stable')
def spear(x, y): return float(np.corrcoef(rank(x), rank(y))[0, 1])
def ks(x, y):
    v = np.concatenate([x, y]); return float(np.max(np.abs(np.searchsorted(np.sort(x), v, 'right')/len(x) - np.searchsorted(np.sort(y), v, 'right')/len(y))))
def pla(r, k): return 'green' if r > .8 and k < .09 else 'red' if r < .7 or k > .12 else 'amber'
def summ(B):
    out = {}
    for u, r in B.items():
        h, a_ = int(r['exH'].sum()), int(r['exA'].sum()); x = max(h, a_); e = r['exA'] if a_ > h else r['exH']   # Basel: the larger count
        n = len(r['day']); rs, k = spear(r['rtpl'], r['hpl']), ks(r['rtpl'], r['hpl'])
        out[u] = dict(hyp=int(r['exH'].sum()), act=int(r['exA'].sum()), exc=x, limit=int(r['lim'].sum()), gaps=int(r['gap'].sum()),
                      zone=zone(x), LRuc=kupiec(.01, x, n), LRind=cind(e), rs=rs, ks=k, pla=pla(rs, k))
    return out

# ======================= filtered history: today's volatility on yesterday's moves =======================
LAM = .94                                                # RiskMetrics' EWMA; a fitted GARCH(1,1) is the general case
def fh_sig(x):                                           # sigma for days 0..n: day t's uses only the moves before t
    s = [np.mean(x[:20]**2)]
    for r in x: s.append(LAM*s[-1] + (1-LAM)*r*r)
    return np.sqrt(np.array(s))
def fh_win(H, t):                                        # the 500 days before t, each rescaled to day t's volatility
    d = np.arange(t-S, t); o = {}
    for k, v in H.items():
        if k in ('ax', 'v'): continue
        s = fh_sig(v); o[k] = v[d]*s[t]/s[d]
    o['ax'] = f'fhs.1d.{t-S}-{t-1}'; return o
def fh_cmp(a, H, I, t):                                  # the firm, target mix: plain history against filtered
    h = sum(r['strip'] for r in pick(build(H, I), TARGET))
    plain = np.array([var(a, h[x-S:x]) for x in t])
    fhs = np.array([firm(a, pick(buildP(P, fh_win(H, x), fh_win(I, x)), TARGET)) for x in t])
    return dict(day=np.array(t), hpl=h[t], plain=plain, fhs=fhs)
def gpd(a, k, x):                                        # peaks over threshold: a GPD on the k worst, by probability-weighted moments
    y = np.sort(-x)[::-1]; u_ = y[k]; e = np.sort(y[:k] - u_); p = (np.arange(1, k+1) - .35)/k
    a0 = e.mean(); a1 = np.mean(e*(1-p)); xi = 2 - a0/(a0 - 2*a1); b = 2*a0*a1/(a0 - 2*a1)
    return dict(u=u_, xi=xi, beta=b, VaR=u_ + (b/xi)*(((1-a)*len(x)/k)**(-xi) - 1))

# ======================= the other two methods: parametric and Monte Carlo =======================
from statistics import NormalDist
def zq(a): return NormalDist().inv_cdf(a)
def norm_var(a, x): return zq(a)*np.std(x, ddof=1) - np.mean(x)
def mc(H, I, n):
    F = np.array([H[f] for f in STF] + [I[k] for k in ISS]); L = np.linalg.cholesky(np.cov(F))
    with np.errstate(all='ignore'):                      # Accelerate's matmul on macOS raises spurious flags; q checks the numbers
        X = F.mean(1)[:, None] + L @ z(17, n*len(F)).reshape(len(F), n)
    return buildP(P, dict(zip(STF, X[:5]), ax=f'mc.1d.n{n}'), dict(zip(ISS, X[5:])))

# ======================= filtered correlation =======================
def histC(n, w):                                         # as histS, but a stress also tightens correlation
    Z = z(SEED, 6*n).reshape(6, n); s = np.isin(np.arange(n), list(w)); v = 1 + 1.5*s
    m = Z[0]*(1 + .6*s); Zi = Z*(1 - .6*s)
    return dict(eq=v*.012*(.8*m + .6*Zi[1]), fx=v*.006*(.3*m + .954*Zi[2]), ir=v*6*(.4*m + .917*Zi[3]),
                cs=v*3*(.714*Zi[4] - .7*m), vo=v*.01*(.714*Zi[5] - .7*m), v=v)
def fc_prep(H, I):
    F = np.array([H[f] for f in STF] + [I[k] for k in ISS]); n = F.shape[1]
    Sg = [F[:, :20] @ F[:, :20].T / 20]
    for i in range(n): x = F[:, i]; Sg.append(LAM*Sg[-1] + (1-LAM)*np.outer(x, x))
    L = [np.linalg.cholesky(s) for s in Sg]
    return dict(L=L, Z=np.array([np.linalg.solve(L[i], F[:, i]) for i in range(n)]).T, S=Sg)
def fc_win(Pp, t):
    with np.errstate(all='ignore'):
        X = Pp['L'][t] @ Pp['Z'][:, t-S:t]
    return dict(zip(STF, X[:5]), ax=f'fhc.1d.{t-S}-{t-1}'), dict(zip(ISS, X[5:]))
def fc_cmp(a, H, I, t):
    Pp = fc_prep(H, I); h = sum(r['strip'] for r in pick(build(H, I), TARGET))
    f = np.array([firm(a, pick(buildP(P, *fc_win(Pp, x)), TARGET)) for x in t])
    return dict(day=np.array(t), hpl=h[t], fhc=f, S=Pp['S'])

# ======================= persistence =======================
def hsum(x, h): c = np.cumsum(np.r_[0, x]); return c[h:] - c[:-h]
def vr(x, h): return np.var(hsum(x, h), ddof=1)/(h*np.var(x, ddof=1))
def ar1(p, x):
    y = np.zeros_like(x); q = 0.
    for i, e in enumerate(x): q = p*q + e*np.sqrt(1-p*p); y[i] = q
    return y

# ======================= dynamic filtering =======================
PA = {p['pos']: p for p in P}
def ask(u_, T, where={}, not_={}, by=(), a=.99):
    S_ = [r for r in sees(u_, T) if all(PA[r['pos']].get(c, r.get(c)) in v for c, v in where.items())
          and not any(PA[r['pos']].get(c, r.get(c)) in v for c, v in not_.items())]
    if not S_: return []
    G = {}
    for r in S_: G.setdefault(tuple(r[c] if c in r else PA[r['pos']][c] for c in by), []).append(r)
    return [dict(zip(by, k_), n=len(v), VaR=var(a, sum(r['strip'] for r in v)), ES=es(.975, sum(r['strip'] for r in v))) for k_, v in sorted(G.items())]

# ======================= stress testing: a scenario set of its own =======================
STF = ['eq', 'fx', 'ir', 'cs', 'vo']
STS = dict(name=['crash', 'ratesup', 'credit', 'usd', 'rally'],
           eq=np.array([-.2, -.05, -.08, -.03, .1]), fx=np.array([-.05, 0, -.02, -.1, .02]), ir=np.array([-75, 150, -40, 0, 50.]),
           cs=np.array([150, 40, 250, 20, -50.]), vo=np.array([.15, .03, .08, .02, -.05]))
def st_I(H): return dict(zip(ISS, BETA[:, None]*np.asarray(H['cs'])[None, :]))
def st_run(S): H = {f: np.asarray(S[f], float) for f in STF}; return [dict(r, axis='stress') for r in build(H, st_I(H))]
def st_grid(S, T, c):
    r = roll(pick(T, c), ['desk']); g = {k[0]: v for k, v in r.items()}; g['firm'] = sum(r.values()); return g
def st_replay(H, d, n): return {f: float(np.sum(H[f][d:d+n])) for f in STF}
def st_loss(c, f):
    H = {k: np.array([v]) for k, v in zip(STF, f)}; return -float(sum(r['strip'] for r in pick(build(H, st_I(H)), c))[0])
def st_reverse(H, c, L):
    F = np.array([H[f] for f in STF]); C = np.array([[np.cov(x, y)[0, 1] for y in F] for x in F]); h = 1e-3*np.array([np.std(x, ddof=1) for x in F])
    g = np.array([(st_loss(c, h*(np.arange(5) == i)) - st_loss(c, -h*(np.arange(5) == i)))/(2*h[i]) for i in range(5)])
    s_ = C @ g; u = s_/np.sqrt(g @ s_); b = [0., 50.]
    for _ in range(60):
        m = (b[0]+b[1])/2
        b = [b[0], m] if L < st_loss(c, m*u) else [m, b[1]]
    k = (b[0]+b[1])/2; return dict(k=k, scenario=dict(zip(STF, k*u)), loss=st_loss(c, k*u), g=g)

# ======================= sample portfolios and liquidity =======================
CL = [  # a hedge fund asking to move its book in: pos entity desk typ iss qty k t vol y s
 ('CEQ', 'CLT', 'eqd', 'eq', '', 8e6, 0, 0, 0, 0, 0),
 ('CPUT', 'CLT', 'eqd', 'put', '', -8e4, 95, .25, .22, 0, 0),
 ('CBRN', 'CLT', 'credit', 'bnd', 'BRN', 2e7, 0, 7, 0, .041, .018),
 ('CCVO', 'CLT', 'credit', 'bnd', 'CVO', 1.5e7, 0, 3, 0, .039, .03),
 ('CFX', 'CLT', 'fx', 'fxf', '', 1e7, 0, 0, 0, 0, 0),
 ('CSWP', 'CLT', 'rates', 'zero', '', -1e7, 0, 10, 0, .04, 0)]
CL = [dict(zip(COLS, r)) for r in CL]
ADV = dict(CEQ=2e9, CPUT=5e7, CBRN=2e7, CCVO=5e6, CFX=1e10, CSWP=1e9)      # notional traded per day
PART = .1                                                                    # sell no more than 10% of a day's volume
def notional(p): return abs(p['qty'])*(S0 if p['typ'] in ('call', 'put') else 1)
def days(PP): return {p['pos']: max(1., notional(p)/(PART*ADV[p['pos']])) for p in PP}
def lscale(T, h, floor): return [dict(r, strip=r['strip']*np.sqrt(max(floor, h.get(r['pos'], 1.)))) for r in T]
def sample(a, c, T, C, Ts, Cs):
    Xc = pick(C, c); h = days(CL); fc = sum(r['strip'] for r in Xc)
    out = dict(var1=var(a, fc), es1=es(.975, fc), m10=var(a, sum(r['strip'] for r in lscale(Xc, {}, 10))),
               mliq=var(a, sum(r['strip'] for r in lscale(Xc, h, 10))), days=h)
    X = pick(T, c); f = sum(r['strip'] for r in X)
    out['firm'] = var(a, f); out['firm_principal'] = var(a, f - fc)          # the desk faces the client: the opposite side
    out['stress'] = {nm: float(v) for nm, v in zip(STS['name'], sum(r['strip'] for r in pick(Cs, c)))}
    out['bydesk'] = {k[0]: var(a, v) for k, v in roll(Xc, ['desk']).items()}
    return out

# ======================= operations: checks for production support =======================
def shape(T): return [(r['pos'], r['model'], len(r['strip'])) for r in T if len(r['strip']) != S or np.isnan(r['strip']).any()]
def missing(T, c):
    have = {(r['pos'], r['model']) for r in T}; return [(p['pos'], c[p['desk']]) for p in P if (p['pos'], c[p['desk']]) not in have]
def stale(T0, T1):
    old = {(r['pos'], r['model']): r['strip'] for r in T0}
    return [(r['pos'], r['model']) for r in T1 if (r['pos'], r['model']) in old and np.array_equal(old[(r['pos'], r['model'])], r['strip'])]
def recon(A, T, g):
    r = roll(T, g); return [(k, np.abs(v - A[k]).max() if k in A else np.inf) for k, v in r.items() if k not in A or np.abs(v - A[k]).max() > 1e-6]
def movers(a, c, T0, T1):
    X0, X1 = pick(T0, c), pick(T1, c); s0 = at(a, sum(r['strip'] for r in X0)); s1 = at(a, sum(r['strip'] for r in X1))
    y = {r['pos']: -r['strip'][s0] for r in X0}
    out = [(r['pos'], -r['strip'][s1], y.get(r['pos'], np.nan)) for r in X1]
    out = [(p, t, yy, t - yy) for p, t, yy in out]; return sorted(out, key=lambda x: -abs(x[3]))

if __name__ == '__main__':
    A = .99; Hf = hist(S+1); If = isp(Hf)
    H1, I1 = win(Hf, 1), win(If, 1); H0, I0 = win(Hf, 0), win(If, 0)
    T = build(H1, I1); T0 = build(H0, I0)
    R = {}
    print('m', m_(.99, 500), m_(.975, 500), 500*(1-.99))
    for nm, c in (('legacy', LEGACY), ('target', TARGET)):
        X = pick(T, c); f = sum(r['strip'] for r in X)
        dsk = rep(A, X, ['desk']); ent = rep(A, X, ['entity'])
        print(nm, 'firm VaR', var(A, f), 'ES', es(.975, f), 'sum desk VaR', sum(v[0] for v in dsk.values()), 'sum ent', sum(v[0] for v in ent.values()))
        print('  desk', {k: round(v[0]) for k, v in dsk.items()}); print('  ent', {k: round(v[0]) for k, v in ent.items()})
        R[nm] = dict(var=var(A, f), es=es(.975, f), desk={k[0]: v for k, v in dsk.items()}, ent={k[0]: v for k, v in ent.items()})
    X = pick(T, TARGET)
    eu, s = euler(A, X, ['desk']); print('euler', eu, sum(eu.values()), 'scenario', s)
    print('eulerK', eulerK(A, X, ['desk'], 2)); print('incr', incr(A, X, ['desk']))
    R['euler'] = {k[0]: v for k, v in eu.items()}; R['eulerK'] = {k[0]: v for k, v in eulerK(A, X, ['desk'], 2).items()}
    R['incr'] = {k[0]: v for k, v in incr(A, X, ['desk']).items()}; R['scen'] = s
    for uu in ('ana', 'ben', 'cho'):
        V = sees(uu, X); print(uu, len(V), firm(A, V)); R['user_'+uu] = (len(V), firm(A, V))
    # full reval against sensitivities
    for nm in ('OPC1', 'OPP1', 'OPP2', 'SWP1', 'BND2'):
        a_ = [r for r in T if r['pos'] == nm]; fr_ = a_[0]['strip']; sb_ = a_[1]['strip']
        print(nm, 'VaR fr', var(A, fr_), 'sb', var(A, sb_), 'max |fr-sb|', np.abs(fr_-sb_).max())
    eqf = sum(r['strip'] for r in T if r['desk'] == 'eqd' and r['model'] == 'fr'); eqs = sum(r['strip'] for r in T if r['desk'] == 'eqd' and r['model'] == 'sb')
    print('eqd desk VaR fr', var(A, eqf), 'sb', var(A, eqs)); R['eqd'] = (var(A, eqf), var(A, eqs))
    cr = sum(r['strip'] for r in T if r['desk'] == 'credit' and r['model'] == 'cc'); cs = sum(r['strip'] for r in T if r['desk'] == 'credit' and r['model'] == 'fr')
    print('credit desk VaR cc', var(A, cr), 'index proxy', var(A, cs)); R['credit'] = (var(A, cr), var(A, cs))
    # linear positions: fr = sb exactly
    print('linear', max(np.abs([r for r in T if r['pos'] == p and r['model'] == 'fr'][0]['strip'] - [r for r in T if r['pos'] == p and r['model'] == 'sb'][0]['strip']).max() for p in ('EQL1', 'FXF1')))
    # default: two bonds, independent, PD 4%, LGD 60% of 1e6
    n = 10000; uu_ = u(3, 2*n); L1 = -6e5*(uu_[:n] < .04); L2 = -6e5*(uu_[n:] < .04)
    print('defaults', (L1 < 0).sum(), (L2 < 0).sum(), ((L1 < 0) | (L2 < 0)).sum(), ((L1 < 0) & (L2 < 0)).sum())
    print('VaR95', var(.95, L1), var(.95, L2), var(.95, L1+L2), 'ES97.5', es(.975, L1), es(.975, L2), es(.975, L1+L2))
    R['dflt'] = [int((L1 < 0).sum()), int((L2 < 0).sum()), int(((L1 < 0) | (L2 < 0)).sum()), var(.95, L1), var(.95, L1+L2), es(.975, L1), es(.975, L1+L2)]
    # explain: yesterday's window and book, today's window, then a trade: short puts doubled
    ex = explain(A, TARGET, T0, T, {'OPP1': 2.}); print('explain', ex); R['explain'] = ex
    f0 = sum(r['strip'] for r in pick(T0, TARGET)); print('dropped day pnl', f0[0], 'entered day pnl', sum(r['strip'] for r in pick(T, TARGET))[-1])
    # operations
    A = roll(X, ['entity', 'desk']); print('recon clean', recon(A, X, ['entity', 'desk']))
    rc = recon(A, scale(X, {'OPP1': 2.}), ['entity', 'desk']); print('recon late trade', rc)
    print('stale', len(stale(T0, T)), len(stale(T0, T0)))
    mv = movers(.99, TARGET, T0, scale(T, {'OPP1': 2.})); print('movers', [(p, round(t), round(yy), round(d)) for p, t, yy, d in mv], sum(x[3] for x in mv))
    R['movers'] = mv; R['recon'] = [(list(k), v) for k, v in rc]
    # backtest: 750 days, a second stress inside the test year
    Hb = histS(750, list(range(40)) + list(range(600, 620))); Ib = isp(Hb); Tb = build(Hb, Ib)
    B = bt_run(.99, Tb, np.arange(500, 750)); SM = summ(B)
    for un, x in SM.items(): print(un, x)
    rows = [[int(r['day'][i]), u, r['ev'][i], r['VaR'][i], r['hpl'][i], r['rtpl'][i], r['apl'][i]] for u, r in B.items() for i in range(len(r['day'])) if r['ev'][i]]
    rows.sort(key=lambda x: (x[0], x[1])); print('pack rows', len(rows)); [print(x) for x in rows if x[1] == 'firm']
    R['bt'] = SM; R['pack'] = rows
    # filtered history over the same year, and a GPD tail on today's window
    FC = fh_cmp(.99, Hb, Ib, np.arange(500, 750))
    xp, xf = FC['hpl'] < -FC['plain'], FC['hpl'] < -FC['fhs']
    R['fhs'] = dict(plain=int(xp.sum()), fhs=int(xf.sum()), LRuc=[kupiec(.01, int(xp.sum()), 250), kupiec(.01, int(xf.sum()), 250)],
                    LRind=[cind(xp), cind(xf)], days_p=[int(d) for d in FC['day'][xp]], days_f=[int(d) for d in FC['day'][xf]],
                    vp=list(FC['plain']), vf=list(FC['fhs']), hpl=list(FC['hpl']))
    print('fhs', {k: v for k, v in R['fhs'].items() if k not in ('vp', 'vf', 'hpl')})
    print('fhs VaR on day 600, 610, 630', [(round(FC['plain'][d-500]), round(FC['fhs'][d-500])) for d in (600, 610, 630)])
    Hc = histC(750, list(range(40)) + list(range(600, 620))); Ic = isp(Hc); tt = np.arange(500, 750)
    F0 = fh_cmp(.99, Hc, Ic, tt); F1 = fc_cmp(.99, Hc, Ic, tt)
    ex = dict(plain=F0['hpl'] < -F0['plain'], vol=F0['hpl'] < -F0['fhs'], full=F1['hpl'] < -F1['fhc'])
    cr = [s[0, 3]/np.sqrt(s[0, 0]*s[3, 3]) for s in F1['S']]
    R['fhc'] = {k: dict(n=int(e.sum()), days=[int(d) for d in tt[e]], stress=int(((tt >= 600) & (tt < 620) & e).sum()),
                        LRuc=kupiec(.01, int(e.sum()), 250), LRind=cind(e)) for k, e in ex.items()}
    R['fhc']['corr'] = dict(calm=float(cr[590]), stress=float(cr[615]), low=float(min(cr[500:750])))
    R['fhc']['d610'] = [float(F0['plain'][110]), float(F0['fhs'][110]), float(F1['fhc'][110])]
    print('fhc', R['fhc'])
    R['btf'] = dict(VaR=list(B['firm']['VaR']), hpl=list(B['firm']['hpl']), apl=list(B['firm']['apl']))
    # stress
    Sx = {k: (list(v) if k == 'name' else np.append(v, st_replay(Hf, 0, 10)[k])) for k, v in STS.items()}; Sx['name'] = STS['name'] + ['replay']
    Ts = st_run(Sx); GF = st_grid(Sx, Ts, TARGET); GS = st_grid(Sx, Ts, LEGACY)
    print('replay', st_replay(Hf, 0, 10))
    for i, nm in enumerate(Sx['name']): print(nm, {k: round(v[i]) for k, v in GF.items()}, 'legacy firm', round(GS['firm'][i]))
    W = win(Hf, 1); rv = st_reverse(W, TARGET, 1e6); print('reverse', rv, 'sb loss', st_loss(LEGACY, [rv['scenario'][f] for f in STF]))
    ft = sum(r['strip'] for r in X); ftf = firm(.99, pick(buildP(P, fh_win(Hf, 501), fh_win(If, 501)), TARGET))
    g1, g2 = gpd(.99, 25, ft), gpd(.999, 25, ft)
    R['gpd'] = dict(emp=var(.99, ft), g99=g1['VaR'], g999=g2['VaR'], u=g1['u'], xi=g1['xi'], beta=g1['beta'], fhs_today=ftf, worst=float(-ft.min()))
    print('gpd', R['gpd'])
    W1, J1 = win(Hf, 1), win(If, 1); Tm = mc(W1, J1, 10000)
    R['methods'] = dict(norm=norm_var(.99, ft), hs=var(.99, ft), mc=firm(.99, pick(Tm, TARGET)), fhs=ftf, gpd=g1['VaR'], mu=float(ft.mean()), sd=float(np.std(ft, ddof=1)),
                        skew=float(((ft-ft.mean())**3).mean()/ft.std()**3), kurt=float(((ft-ft.mean())**4).mean()/ft.std()**4-3), z=zq(.99))
    print('methods', R['methods'])
    pa = ar1(.3, ft)
    R['pers'] = {nm: dict(sd=float(np.std(x, ddof=1)), v1=var(.99, x), r10=var(.99, x)*np.sqrt(10), o10=var(.99, hsum(x, 10)), vr=vr(x, 10))
                 for nm, x in (('firm', ft), ('trend', pa))}
    print('pers', R['pers'])
    R['ask'] = dict(all=ask('risk', X), slice=ask('risk', X, where=dict(desk=('credit', 'rates')), not_=dict(iss=('CVO',)), by=('entity',)),
                    ana=ask('ana', X, where=dict(desk=('eqd',))), ana_nyc=ask('ana', X, where=dict(entity=('NYC',))),
                    whatif=ask('risk', X, not_=dict(pos=('OPP2',))))
    print('ask', R['ask'])
    R['stress'] = dict(names=Sx['name'], scen={f: list(Sx[f]) for f in STF}, fr={k: list(v) for k, v in GF.items()}, sb={k: list(v) for k, v in GS.items()},
                       rev=dict(k=rv['k'], scenario=rv['scenario'], loss=rv['loss'], sb=st_loss(LEGACY, [rv['scenario'][f] for f in STF]), g=list(rv['g'])))
    # sample portfolio
    C = buildP(CL, H1, I1); Cs = [dict(r, axis='stress') for r in buildP(CL, {f: np.asarray(STS[f], float) for f in STF}, st_I({f: np.asarray(STS[f], float) for f in STF}))]
    SP = sample(.99, TARGET, T, C, None, Cs); print('sample', {k: (round(v) if isinstance(v, float) else v) for k, v in SP.items()})
    R['sample'] = SP
    # data for the page: strips by entity x desk x model, rounded to dollars
    D = {}
    for r in T:
        k = f"{r['entity']}|{r['desk']}|{r['model']}"; D[k] = D.get(k, 0) + r['strip']
    json.dump(dict(R=R, D={k: [round(x) for x in v] for k, v in D.items()}), open('res.json', 'w'), default=float)
