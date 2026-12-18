"""var_check.py — var.q's numbers against Python, through PyKX: NumPy, SciPy, QuantLib and mirror.py.
Every line ends PASS or FAIL. Needs: pykx (licensed, so q runs embedded), numpy, scipy, QuantLib.
Run from the project folder, where var.q and mirror.py live."""
import numpy as np, pykx as kx, QuantLib as ql
from scipy.stats import norm, spearmanr, ks_2samp, chi2
import mirror as M

kx.q('system "l var.q"')
kx.q('H:.var.hist 501; I:.var.isp H; T:.var.build[.var.win[H;1];.var.win[I;1]]; T0:.var.build[.var.win[H;0];.var.win[I;0]]; X:.var.pick[T;.var.target]')
def q(e): return kx.q(e).py()
def report(name, a, b, tol):
    d = float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))
    print(f'{name:<46} {d:10.3g}  {"PASS" if d <= tol else "FAIL"}')
def strip(pos, model): return np.array(q(f'first exec strip from T where pos=`{pos},model=`{model}'))
ix = 1 + np.arange(500)                                   # today's window: days 1-500 of the history

# 1 · the scenarios: q's generator against the mirror's, digit for digit
Hp = M.hist(501); Ip = M.isp(Hp)
for k in ('eq', 'fx', 'ir', 'cs', 'vo'): report(f'factor {k}: q = mirror', q(f'H`{k}'), Hp[k], 1e-12)
for k in M.ISS: report(f'issuer {k}: q = mirror', q(f'I`{k}'), Ip[k], 1e-12)

# 2 · the measure: the 5th worst against numpy.quantile, the 13 worst against a sort
f = np.array(q('sum X`strip'))
report('VaR 99%: q = numpy inverted_cdf', [q('.var.firm[.99;X]')], [-np.quantile(f, .01, method='inverted_cdf')], 1e-9)
report('ES 97.5%: q = mean of the 13 worst', [q('.var.es[.975] sum X`strip')], [-np.sort(f)[:13].mean()], 1e-9)

# 3 · full revaluation: options against QuantLib's Black formula. q's normal CDF is West (2005), double precision
def qlbs(typ, S, K, T, v):
    pay = ql.PlainVanillaPayoff(ql.Option.Call if typ == 'call' else ql.Option.Put, K)
    return ql.BlackCalculator(pay, S, v*np.sqrt(T), 1.0).value()
r, dv = Hp['eq'][ix], Hp['vo'][ix]
for p in M.P:
    if p['typ'] in ('call', 'put'):
        base = qlbs(p['typ'], 100., p['k'], p['t'], p['vol'])
        ref = [p['qty']*(qlbs(p['typ'], 100*(1+a), p['k'], p['t'], p['vol']+b) - base) for a, b in zip(r, dv)]
        report(f"{p['pos']} full reval: q vs QuantLib, $", strip(p['pos'], 'fr'), ref, 1e-4)

# 4 · sensitivities: delta, gamma, vega from SciPy's normal
for p in M.P:
    if p['typ'] in ('call', 'put'):
        K, T_, v = p['k'], p['t'], p['vol']; d1 = (np.log(100/K) + .5*T_*v*v)/(v*np.sqrt(T_))
        dl = norm.cdf(d1) - (p['typ'] == 'put'); g = norm.pdf(d1)/(100*v*np.sqrt(T_)); vg = 100*norm.pdf(d1)*np.sqrt(T_)
        ref = p['qty']*(dl*100*r + .5*g*(100*r)**2 + vg*dv)
        report(f"{p['pos']} sensitivities: q vs SciPy, $", strip(p['pos'], 'sb'), ref, 1e-4)

# 5 · bonds: continuous-compounding discount factors from QuantLib
def df(rate, T_): return ql.InterestRate(rate, ql.Actual365Fixed(), ql.Continuous, ql.Annual).discountFactor(T_)
for p in M.P:
    if p['typ'] in ('zero', 'bnd'):
        ds = Ip[p['iss']][ix]/1e4 if p['typ'] == 'bnd' else np.zeros(500)
        m = 'cc' if p['typ'] == 'bnd' else 'fr'; y, s_ = p['y'], p['s']
        ref = [p['qty']*(df(y + s_ + a + b, p['t']) - df(y + s_, p['t'])) for a, b in zip(Hp['ir'][ix]/1e4, ds)]
        report(f"{p['pos']} full reval: q vs QuantLib, $", strip(p['pos'], m), ref, 1e-6)

# 6 · the aggregation: q against mirror.py, number for number
Tm = M.build(M.win(Hp, 1), M.win(Ip, 1)); T0m = M.build(M.win(Hp, 0), M.win(Ip, 0)); Xm = M.pick(Tm, M.TARGET)
report('firm VaR, target: q = mirror', [q('.var.firm[.99;X]')], [M.firm(.99, Xm)], 1e-6)
report('firm VaR, legacy: q = mirror', [q('.var.firm[.99;.var.pick[T;.var.legacy]]')], [M.firm(.99, M.pick(Tm, M.LEGACY))], 1e-6)
report('desk VaRs: q = mirror', q('exec VaR from .var.rep[.99;X;enlist`desk]'), [v[0] for v in M.rep(.99, Xm, ['desk']).values()], 1e-6)
report('Euler by desk: q = mirror', q('exec contrib from .var.euler[.99;X;enlist`desk]'), list(M.euler(.99, Xm, ['desk'])[0].values()), 1e-6)
report('Euler over five days: q = mirror', q('exec contrib from .var.eulerK[.99;X;enlist`desk;2]'), list(M.eulerK(.99, Xm, ['desk'], 2).values()), 1e-6)
report('incremental by desk: q = mirror', q('exec incr from .var.incr[.99;X;enlist`desk]'), list(M.incr(.99, Xm, ['desk']).values()), 1e-6)
e = q('.var.explain[.99;.var.target;T0;T;(enlist`OPP1)!enlist 2f]'); em = M.explain(.99, M.TARGET, T0m, Tm, {'OPP1': 2.})
report('explain: q = mirror', [e[k] for k in ('yesterday', 'window', 'positions', 'today')], [em[k] for k in ('yesterday', 'window', 'positions', 'today')], 1e-6)
for u in ('ana', 'ben', 'cho'): report(f'{u}: q = mirror', [q(f'.var.firm[.99;.var.sees[`{u};X]]')], [M.firm(.99, M.sees(u, Xm))], 1e-6)

# 7 · backtesting: SciPy's Spearman and two-sample KS against .bt, and the chi-square tails of the LR tests
kx.q('Hb:.var.histS[750;(til 40),600+til 20]; Bt:.bt.run[.99;.var.build[Hb;.var.isp Hb];500+til 250]; Sm:0!.bt.summ Bt')
for u in ('credit', 'eqd', 'fx', 'rates', 'firm'):
    rt, hp = np.array(q(f'exec rtpl from Bt where unit=`{u}')), np.array(q(f'exec hpl from Bt where unit=`{u}'))
    report(f'{u} PLA Spearman: q = scipy', [q(f'first exec rs from Sm where unit=`{u}')], [spearmanr(rt, hp)[0]], 1e-9)
    report(f'{u} PLA KS: q = scipy', [q(f'first exec ks from Sm where unit=`{u}')], [ks_2samp(rt, hp).statistic], 1e-9)
    x = q(f'first exec exc from Sm where unit=`{u}'); lr = q(f'first exec LRuc from Sm where unit=`{u}')
    print(f'{u:<8} exceptions {x:>2}  Kupiec LR {lr:6.3f}  p = {chi2.sf(lr, 1):.3f}')

# 8 · filtered history and the tail fit: q = mirror
kx.q('Fh:.fh.cmp[.99;Hb;.var.isp Hb;500+til 250]')
Hbm = M.histS(750, list(range(40)) + list(range(600, 620))); FC = M.fh_cmp(.99, Hbm, M.isp(Hbm), np.arange(500, 750))
report('filtered VaR, 250 days: q = mirror', q('exec fhs from Fh'), FC['fhs'], 1e-6)
report('plain VaR, 250 days: q = mirror', q('exec plain from Fh'), FC['plain'], 1e-6)
for a in (.99, .999): report(f'GPD VaR {a}: q = mirror', [q(f'.fh.gpd[{a};25;sum X`strip]`VaR')], [M.gpd(a, 25, np.array(q('sum X`strip')))['VaR']], 1e-6)

# 9 · the other two methods: the normal quantile against SciPy, Monte Carlo against the mirror
report('normal quantile 99%: q = scipy', [q('.var.zq .99')], [norm.ppf(.99)], 1e-9)
report('parametric VaR: q = mirror', [q('.var.norm[.99;sum X`strip]')], [M.norm_var(.99, np.array(q('sum X`strip')))], 1e-6)
Tmc = M.mc(M.win(Hp, 1), M.win(Ip, 1), 10000)
report('Monte Carlo VaR: q = mirror', [q('.var.firm[.99;.var.pick[.var.mc[.var.win[H;1];.var.win[I;1];10000];.var.target]]')], [M.firm(.99, M.pick(Tmc, M.TARGET))], 1e-4)

# 10 · filtered correlation and persistence: q = mirror
kx.q('Hc:.var.histC[750;(til 40),600+til 20]; Cc:.fc.cmp[.99;Hc;.var.isp Hc;500+til 250]')
Hcm = M.histC(750, list(range(40)) + list(range(600, 620)))
for k in ('eq', 'cs'): report(f'correlation-stress factor {k}: q = mirror', q(f'Hc`{k}'), Hcm[k], 1e-12)
report('covariance-filtered VaR, 250 days: q = mirror', q('exec fhc from Cc'), M.fc_cmp(.99, Hcm, M.isp(Hcm), np.arange(500, 750))['fhc'], 1e-6)
fq = np.array(q('sum X`strip'))
report('variance ratio, momentum 0.3: q = mirror', [q('.var.vr[.var.ar1[.3;sum X`strip];10]')], [M.vr(M.ar1(.3, fq), 10)], 1e-9)

# 11 · dynamic filtering: q = mirror
rq = "`where`not`by!((enlist`desk)!enlist`credit`rates;(enlist`iss)!enlist enlist`CVO;enlist`entity)"
report('ask, the slice by entity: q = mirror', q(f'exec VaR from .var.ask[`risk;X;{rq}]'),
       [g['VaR'] for g in M.ask('risk', Xm, where=dict(desk=('credit', 'rates')), not_=dict(iss=('CVO',)), by=('entity',))], 1e-6)
