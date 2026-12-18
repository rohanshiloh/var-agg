/ var.q - VaR aggregation in q. Strips add; VaR does not.
/ A strip is one position's P&L under every scenario of the window: a float vector, one number per day.
/ Keep the strips. Sum them along any hierarchy the user may see. Take the quantile last.

/ ======================= the measure: a quantile, taken last =======================
.var.m:{[a;n] ceiling -1e-9+n*1-a}                                     / tail count: 5 of 500 at 99%. 1-0.99 is not 0.01
.var.var:{[a;x] neg asc[x] -1+.var.m[a;count x]}                       / the 5th worst P&L, as a positive loss
.var.es:{[a;x] neg avg .var.m[a;count x]#asc x}                        / the mean of the 13 worst at 97.5%
.var.at:{[a;x] iasc[x] -1+.var.m[a;count x]}                           / which scenario is the VaR scenario

/ ======================= lab data: a fixed generator, so every machine gets the same digits =====
.var.u:{[s;n] (1_n{(16807*x)mod 2147483647}\s)%2147483647}
.var.z:{[s;n] u:.var.u[s;2*n]; sqrt[-2*log n#u]*cos 2*acos[-1]*n _ u}
.var.S:500
.var.hist:{[n] .var.histS[n;til 40]}                                  / a forty-day stress at the start
.var.histS:{[n;w] z:n cut .var.z[7;6*n]; m:z 0; v:1+1.5*(til n) in w;   / volatility times 2.5 on the days in w
  `eq`fx`ir`cs`vo`v!(v*.012*(.8*m)+.6*z 1; v*.006*(.3*m)+.954*z 2; v*6*(.4*m)+.917*z 3;
    v*3*(.714*z 4)-.7*m; v*.01*(.714*z 5)-.7*m; v)}                     / returns, bp, bp, vol points
.var.iss:`AXL`BRN`CVO; .var.beta:.8 1.2 1.5; .var.idio:2 4 6f            / issuer spread = beta x index + own move
.var.isp:{[H] n:count H`cs; e:n cut .var.z[11;3*n];
  .var.iss!(.var.beta*\:H`cs)+H[`v]*/:.var.idio*e}
.var.axid:{[d;n] `$"hist.1d.",string[d],"-",string d+n-1}           / the scenario set: history, 1-day horizon, which days
/ in production the id must also carry the data source, the scenario dates, the base currency and the as-of date
.var.win:{[H;d] ({x y}[;d+til .var.S] each H _`ax),enlist[`ax]!enlist .var.axid[d;.var.S]}   / the 500 days starting at d

/ ======================= the book =======================
.var.P:flip`pos`entity`desk`typ`iss`qty`k`t`vol`y`s!(
  `EQL1`OPC1`OPP1`OPP2`EQL2`FXF1`FXF2`SWP1`SWP2`BND1`BND2`BND3;
  `LDN`LDN`NYC`TOR`TOR`LDN`NYC`NYC`TOR`LDN`NYC`TOR;
  `eqd`eqd`eqd`eqd`eqd`fx`fx`rates`rates`credit`credit`credit;
  `eq`call`put`put`eq`fxf`fxf`zero`zero`bnd`bnd`bnd;
  ``````````AXL`BRN`CVO;
  2e6 3e4 -5e4 1.5e4 -1e6 5e6 -3e6 1e7 -6e6 4e6 3e6 2.5e6;
  0 105 97 95 0 0 0 0 0 0 0 0f; 0 .25 .08 1 0 0 0 10 5 5 7 3f; 0 .2 .25 .22 0 0 0 0 0 0 0 0f;
  0 0 0 0 0 0 0 .04 .038 .04 .041 .039; 0 0 0 0 0 0 0 0 0 .012 .018 .03)

/ ======================= three models: one strip per position each =======================
/ fr: full revaluation · sb: sensitivities (delta, gamma, vega, DV01) · cc: full reval on issuer spreads
.var.S0:100f
.var.ncdf:{[x] a:abs x; e:exp -.5*a*a; h:{[a;b;c] c+b*a}[a];          / West (2005): Hart's algorithm, double precision
  n:e*h/[.0352624965998911;0.700383064443688 6.37396220353165 33.912866078383 112.079291497871 221.213596169931 220.206867912376]%
    h/[.0883883476483184;1.75566716318264 16.064177579207 86.7807322029461 296.564248779674 637.333633378831 793.826512519948 440.413735824752];
  t:e%2.506628274631*a+1%a+2%a+3%a+4%a+.65;                              / beyond 7.07: a continued fraction
  n:?[a<7.07106781186547;n;?[a>37;0f;t]];
  ?[x>0;1-n;n]}
.var.bs:{[c;S;K;T;v] d1:((log S%K)+.5*T*v*v)%v*sqrt T; d2:d1-v*sqrt T;
  $[c=`call;(S*.var.ncdf d1)-K*.var.ncdf d2;(K*.var.ncdf neg d2)-S*.var.ncdf neg d1]}
.var.fr:{[p;r;dv] p[`qty]*.var.bs[p`typ;.var.S0*1+r;p`k;p`t;dv+p`vol]-.var.bs[p`typ;.var.S0;p`k;p`t;p`vol]}
.var.dg:{[p;r;dv] K:p`k; T:p`t; v:p`vol; d1:((log .var.S0%K)+.5*T*v*v)%v*sqrt T;
  dl:.var.ncdf[d1]-p[`typ]=`put; n1:exp[-.5*d1*d1]%sqrt 2*acos -1;
  g:n1%.var.S0*v*sqrt T; vg:.var.S0*n1*sqrt T; dS:.var.S0*r;
  p[`qty]*(dl*dS)+(.5*g*dS*dS)+vg*dv}
.var.zb:{[m;N;T;y;s;dy;ds] p0:exp neg T*y+s;                           / a zero-coupon bond, priced off yield + spread
  $[m=`sb;neg N*T*p0*dy+ds;N*(exp neg T*y+s+dy+ds)-p0]}
.var.strip:{[m;p;H;I] q:p`qty; t:p`typ;
  $[t=`eq;q*H`eq;
    t=`fxf;q*H`fx;
    t in`call`put;$[m=`sb;.var.dg[p;H`eq;H`vo];.var.fr[p;H`eq;H`vo]];
    t=`zero;.var.zb[m;q;p`t;p`y;0f;H[`ir]%1e4;0f];
    t=`bnd;.var.zb[m;q;p`t;p`y;p`s;H[`ir]%1e4;$[m=`cc;I p`iss;H`cs]%1e4];
    '"type"]}
.var.models:`fr`sb`cc
.var.buildP:{[P;H;I] raze{[P;H;I;m] ([] pos:P`pos; entity:P`entity; desk:P`desk; model:m; axis:$[`ax in key H;H`ax;.var.axid[0;count H`eq]];
  strip:.var.strip[m;;H;I] each P)}[P;H;I] each .var.models}
.var.build:{[H;I] .var.buildP[.var.P;H;I]}

/ ======================= mix and match: one model per desk =======================
.var.legacy:`eqd`fx`rates`credit!`sb`sb`sb`sb
.var.target:`eqd`fx`rates`credit!`fr`fr`fr`cc
.var.pick:{[T;c] select from T where model=c desk}
.var.roll:{[T;g] if[1<count distinct T`axis;'"axis"];                  / strips from two scenario sets never add
  $[count g;?[T;();g!g;enlist[`strip]!enlist(sum;`strip)];?[T;();0b;enlist[`strip]!enlist(sum;`strip)]]}
.var.rep:{[a;T;g] update VaR:.var.var[a] each strip, es:.var.es[.975] each strip from .var.roll[T;g]}
.var.firm:{[a;T] .var.var[a] sum T`strip}

/ ======================= entitlements: filter the strips, then sum =======================
/ one row per grant; a null entity or desk means all of them
.var.E:([] user:`ana`ben`ben`cho; entity:`LDN`NYC`TOR`; desk:``rates`rates`credit)
.var.sees:{[u;T] e:select entity,desk from .var.E where user=u; if[not count e; :0#T];
  T where any{[T;e] (null[e`entity]|T[`entity]=e`entity)&null[e`desk]|T[`desk]=e`desk}[T] each e}

/ ======================= allocation and explain =======================
.var.euler:{[a;T;g] s:.var.at[a;sum T`strip]; update contrib:neg strip[;s] from .var.roll[T;g]}
.var.eulerK:{[a;T;g;w] f:sum T`strip; ix:iasc[f] (.var.m[a;count f]-1)+til[1+2*w]-w;   / not i: in q-SQL, i is the row number
  update contrib:neg avg each strip[;ix] from .var.roll[T;g]}
.var.incr:{[a;T;g] f:sum T`strip; v:.var.var[a;f]; update incr:v-.var.var[a] each f-/:strip from .var.roll[T;g]}
.var.scale:{[T;d] update strip:strip*1f^d pos from T}
.var.explain:{[a;c;T0;T1;d] v0:.var.firm[a;.var.pick[T0;c]]; v1:.var.firm[a;.var.pick[T1;c]];
  v2:.var.firm[a;.var.pick[.var.scale[T1;d];c]];
  `yesterday`window`positions`today!(v0;v1-v0;v2-v1;v2)}

/ ======================= default: two bonds, on a scenario set of their own =====
/ an illustration of a default event, not the IRC or the DRC
.var.dflt:{[n] u:.var.u[3;2*n]; (-6e5*(n#u)<.04;-6e5*(n _ u)<.04)}      / PD 4%, loss 600k each

/ ======================= stress testing: a scenario set of its own =======================
/ A stress scenario is a day that never happened. A set of them is a short history on an axis of its own,
/ so the same models, the same strips and the same roll answer it.
.st.F:`eq`fx`ir`cs`vo
.st.S:([] name:`crash`ratesup`credit`usd`rally; eq:-.2 -.05 -.08 -.03 .1; fx:-.05 0 -.02 -.1 .02;
  ir:-75 150 -40 0 50f; cs:150 40 250 20 -50f; vo:.15 .03 .08 .02 -.05)          / returns, bp, bp, vol points
.st.I:{[H] .var.iss!.var.beta*\:H`cs}                                    / under stress, issuers move with the index
.st.axid:{[S] `$"stress.",8#raze string md5 "c"$-8!S}                   / a fingerprint of the scenarios themselves
.st.run:{[S] H:.st.F!S .st.F; update axis:.st.axid S from .var.build[H;.st.I H]}
.st.grid:{[S;T;c] r:.var.roll[.var.pick[T;c];enlist`desk]; d:exec desk from key r; v:exec strip from r;
  ([] scenario:S`name),'flip(d,`firm)!v,enlist sum v}
.st.replay:{[H;nm;d;n] (`name,.st.F)!nm,{sum x y}[;d+til n] each H .st.F}   / n days of history, added up
.st.loss:{[c;f] H:.st.F!enlist each f; neg first sum exec strip from .var.pick[.var.build[H;.st.I H];c]}
.st.reverse:{[H;c;L] F:H .st.F; C:F scov/:\:F; h:1e-3*sdev each F;       / reverse stress: a likely move that loses L
  g:{[c;h;i] e:h*i=til 5; (.st.loss[c;e]-.st.loss[c;neg e])%2*h i}[c;h] each til 5;
  s:C mmu g; u:s%sqrt g mmu s;                                           / one Mahalanobis unit in the direction of loss
  b:{[c;u;L;b] m:avg b; $[L<.st.loss[c;m*u];(b 0;m);(m;b 1)]}[c;u;L]/[60;0 50f];
  k:avg b; `k`scenario`loss`g!(k;.st.F!k*u;.st.loss[c;k*u];g)}

/ ======================= sample portfolios and liquidity =======================
/ A hedge fund asks to move its book in. Price it on the same window, then ask what it does to margin and to us.
.cl.P:flip`pos`entity`desk`typ`iss`qty`k`t`vol`y`s!(
  `CEQ`CPUT`CBRN`CCVO`CFX`CSWP; 6#`CLT; `eqd`eqd`credit`credit`fx`rates; `eq`put`bnd`bnd`fxf`zero; ```BRN`CVO``;
  8e6 -8e4 2e7 1.5e7 1e7 -1e7; 0 95 0 0 0 0f; 0 .25 7 3 0 10f; 0 .22 0 0 0 0f; 0 0 .041 .039 0 .04; 0 0 .018 .03 0 0f)
.cl.adv:`CEQ`CPUT`CBRN`CCVO`CFX`CSWP!2e9 5e7 2e7 5e6 1e10 1e9            / notional traded per day
.cl.part:.1                                                             / sell no more than 10% of a day's volume
.cl.notional:{[P] abs[P`qty]*?[P[`typ] in`call`put;.var.S0;1f]}
.cl.days:{[P] P[`pos]!1|.cl.notional[P]%.cl.part*.cl.adv P`pos}         / days to liquidate
.cl.lscale:{[T;h;fl] update strip:strip*sqrt fl|1f^h pos from T}        / each strip to its own close-out horizon
.cl.none:(`$())!`float$()
.cl.sample:{[a;c;T;C] Xc:.var.pick[C;c]; fc:sum Xc`strip; f:sum .var.pick[T;c]`strip; h:.cl.days .cl.P;
  `var1`es1`m10`mliq`firm`principal!(.var.var[a;fc];.var.es[.975;fc];
    .var.var[a] sum .cl.lscale[Xc;.cl.none;10f]`strip;                   / 10-day margin period of risk
    .var.var[a] sum .cl.lscale[Xc;h;10f]`strip;                          / ... or longer, where the book is illiquid
    .var.var[a;f];.var.var[a;f-fc])}                                     / the desk as principal holds the other side
.cl.stress:{[c] H:.st.F!.st.S .st.F; Cs:update axis:.st.axid .st.S from .var.buildP[.cl.P;H;.st.I H];
  (.st.S`name)!sum exec strip from .var.pick[Cs;c]}

/ ======================= backtesting: slide the window along one strip =======================
/ Strips over the whole history make a backtest a slide: day t's VaR is the quantile of days t-500 to t-1.
/ Three P&Ls per day. RTPL: the risk model's own (legacy sb). HPL: the front office's (target fr/cc), positions held.
/ APL: HPL plus what the desk did during the day, here a fixed noise.
.bt.S:500
.bt.lim:`credit`eqd`fx`rates`firm!65000 90000 35000 75000 150000f
.bt.one:{[a;rt;hp;nz;l;t] v:{[a;x;t] .var.var[a] x (t-.bt.S)+til .bt.S}[a;rt] each t;
  r:([] day:t; VaR:v; rtpl:rt t; hpl:hp t; apl:(hp t)+nz);
  r:update lim:VaR>l, exH:hpl<neg VaR, exA:apl<neg VaR, gap:(rtpl<neg VaR)<>hpl<neg VaR from r;
  update ev:{`limit`exception`gap where x} each flip(lim;exH|exA;gap) from r}
.bt.run:{[a;Tf;t] R:.var.roll[.var.pick[Tf;.var.legacy];enlist`desk]; F:.var.roll[.var.pick[Tf;.var.target];enlist`desk];
  N:count first exec strip from R; Z:6000*N cut .var.z[13;4*N]; u:(exec desk from key R),`firm;
  rt:(exec strip from R),enlist sum exec strip from R; hp:(exec strip from F),enlist sum exec strip from F; nz:Z,enlist sum Z;
  raze{[a;t;u;rt;hp;nz] update unit:u from .bt.one[a;rt;hp;nz t;.bt.lim u;t]}[a;t]'[u;rt;hp;nz]}

/ the tests: Basel's traffic light, Kupiec's count, Christoffersen's clustering, FRTB's P&L attribution
.bt.xlogy:{[x;y] $[x=0;0f;x*log y]}
.bt.kupiec:{[p;x;n] q:x%n; 2*(.bt.xlogy[n-x;1-q]+.bt.xlogy[x;q])-.bt.xlogy[n-x;1-p]+.bt.xlogy[x;p]}
.bt.cind:{[e] e:`long$e; a:-1_e; b:1_e; n:(sum(1-a)*1-b;sum(1-a)*b;sum a*1-b;sum a*b);   / n00 n01 n10 n11
  p0:$[0<n[0]+n 1;n[1]%n[0]+n 1;0f]; p1:$[0<n[2]+n 3;n[3]%n[2]+n 3;0f]; p:(n[1]+n 3)%sum n;
  2*(.bt.xlogy[n 0;1-p0]+.bt.xlogy[n 1;p0]+.bt.xlogy[n 2;1-p1]+.bt.xlogy[n 3;p1])-.bt.xlogy[n[0]+n 2;1-p]+.bt.xlogy[n[1]+n 3;p]}
.bt.zone:{$[x<5;`green;x<10;`amber;`red]}                              / 250 days at 99%
.bt.spear:{[x;y] (rank x) cor rank y}
.bt.ks:{[x;y] v:x,y; max abs((1+asc[x] bin v)%count x)-(1+asc[y] bin v)%count y}
.bt.pla:{[r;k] $[(r>.8)&k<.09;`green;(r<.7)|k>.12;`red;`amber]}
.bt.big:{[h;a] $[(sum a)>sum h;a;h]}                                   / Basel counts HPL and APL apart, and takes the larger
.bt.summ:{[B] r:select hyp:sum exH, act:sum exA, limit:sum lim, gaps:sum gap,
    LRind:.bt.cind .bt.big[exH;exA], rs:.bt.spear[rtpl;hpl], ks:.bt.ks[rtpl;hpl], n:count day by unit from B;
  r:update exc:hyp|act from r; update zone:.bt.zone each exc, LRuc:.bt.kupiec[.01]'[exc;n], pla:.bt.pla'[rs;ks] from r}

/ ======================= filtered history: today's volatility on yesterday's moves =======================
/ Rescale each factor's moves before revaluation, so every position sees the same scenarios and strips still add.
.fh.l:.94                                                                / RiskMetrics' EWMA; a fitted GARCH(1,1) is the general case
.fh.sig:{[x] s0:avg x[til 20]*x til 20; sqrt s0,{[l;s;r](l*s)+(1-l)*r*r}[.fh.l]\[s0;x]}   / sigma for days 0..n, from moves before each
.fh.win:{[H;t] d:(t-.var.S)+til .var.S;                                   / the 500 days before t, at day t's volatility
  ({[d;t;x] s:.fh.sig x; x[d]*s[t]%s d}[d;t] each `ax`v _ H),enlist[`ax]!enlist`$"fhs.1d.",string[t-.var.S],"-",string t-1}
.fh.cmp:{[a;H;I;t] h:sum exec strip from .var.pick[.var.build[H;I];.var.target];   / the firm, target mix: plain against filtered
  p:{[a;h;t] .var.var[a] h (t-.var.S)+til .var.S}[a;h] each t;
  f:{[a;H;I;t] .var.firm[a;.var.pick[.var.buildP[.var.P;.fh.win[H;t];.fh.win[I;t]];.var.target]]}[a;H;I] each t;
  update xp:hpl<neg plain, xf:hpl<neg fhs from ([] day:t; hpl:h t; plain:p; fhs:f)}
.fh.gpd:{[a;k;x] y:desc neg x; u:y k; e:asc k#y-u; p:((1+til k)-.35)%k;    / a GPD on the k worst losses, by probability-weighted moments
  a0:avg e; a1:avg e*1-p; xi:2-a0%a0-2*a1; b:2*a0*a1%a0-2*a1;
  `u`xi`beta`VaR!(u;xi;b;u+(b%xi)*-1+xexp[(1-a)*count[x]%k;neg xi])}

/ ======================= the other two methods: parametric and Monte Carlo =======================
.var.zq:{[a] b:0 10f; do[80; m:avg b; b:$[.var.ncdf[m]<a;(m;b 1);(b 0;m)]]; avg b}   / the normal quantile, by bisection on West's CDF
.var.norm:{[a;x] (.var.zq[a]*sdev x)-avg x}                               / parametric: z sigma minus the mean, normal returns assumed
.var.chol:{[A] n:count A; L:(n;n)#0f; i:0;                                / Cholesky, lower triangle
  while[i<n; j:0; while[j<=i; s:A[i;j]-sum L[i;til j]*L[j;til j]; L[i;j]:$[i=j;sqrt s;s%L[j;j]]; j+:1]; i+:1]; L}
.var.mc:{[H;I;n] I:I _`ax; F:(H .st.F),value I; L:.var.chol F scov/:\:F;            / Monte Carlo: n normal draws with the window's means and covariance
  X:(avg each F)+L mmu n cut .var.z[17;n*count F];
  .var.buildP[.var.P;(.st.F!5#X),enlist[`ax]!enlist`$"mc.1d.n",string n;key[I]!5_X]}

/ ======================= filtered correlation: the whole covariance at today's level =======================
.var.histC:{[n;w] z:n cut .var.z[7;6*n]; s:(til n) in w; v:1+1.5*s; m:z[0]*1+.6*s; z:z*\:1-.6*s;   / as histS, but a stress also tightens correlation
  `eq`fx`ir`cs`vo`v!(v*.012*(.8*m)+.6*z 1; v*.006*(.3*m)+.954*z 2; v*6*(.4*m)+.917*z 3; v*3*(.714*z 4)-.7*m; v*.01*(.714*z 5)-.7*m; v)}
.fc.sig:{[F] s0:(F[;til 20] mmu flip F[;til 20])%20;                         / EWMA covariance for days 0..n, from moves before each
  enlist[s0],{[l;s;x](l*s)+(1-l)*x*\:x}[.fh.l]\[s0;flip F]}
.fc.fwd:{[L;x] z:`float$(); i:0; while[i<count x; z,:(x[i]-sum L[i;til i]*z)%L[i;i]; i+:1]; z}   / solve L z = x, L lower triangular
.fc.prep:{[H;I] I:I _`ax; F:(H .st.F),value I; L:.var.chol each .fc.sig F;    / each day's moves, whitened by that day's covariance
  `L`Z`iss!(L;flip .fc.fwd'[-1_L;flip F];key I)}
.fc.win:{[P;t] d:(t-.var.S)+til .var.S; X:P[`L][t] mmu P[`Z][;d];            / recoloured with day t's covariance
  ((.st.F!5#X),enlist[`ax]!enlist`$"fhc.1d.",string[t-.var.S],"-",string t-1; P[`iss]!5_X)}
.fc.cmp:{[a;H;I;t] P:.fc.prep[H;I]; h:sum exec strip from .var.pick[.var.build[H;I];.var.target];
  f:{[a;P;t] w:.fc.win[P;t]; .var.firm[a;.var.pick[.var.buildP[.var.P;w 0;w 1];.var.target]]}[a;P] each t;
  update xc:hpl<neg fhc from ([] day:t; hpl:h t; fhc:f)}

/ ======================= persistence: trends that a 1-day number does not see =======================
.var.hsum:{[x;h] (h-1)_h msum x}                                          / overlapping h-day P&Ls
.var.vr:{[x;h] (svar .var.hsum[x;h])%h*svar x}                             / variance ratio: 1 for independent days, above 1 for trends
.var.ar1:{[p;x] {[p;q;e](p*q)+e*sqrt 1-p*p}[p]\[0f;x]}                       / give a P&L series momentum p, keeping its daily variance

/ ======================= operations: checks for production support =======================
/ Each returns the rows that are wrong, so an empty table is a clean batch.
.ops.shape:{[T] select pos,model,n:count each strip from T where (.var.S<>count each strip)|any each null each strip}
.ops.missing:{[T;c] ([] pos:.var.P`pos; model:c .var.P`desk) except select pos,model from T}
/ a heuristic: a flat position repeats its strip legitimately; run ids and as-of stamps are the primary check
.ops.stale:{[T0;T1] select pos,model from (T1 lj`pos`model xkey select pos,model,old:strip from T0) where strip~'old}
.ops.recon:{[A;T;g] r:0!.var.roll[T;g]; a:g xkey delete strip from update stored:strip from 0!A;
  j:update diff:{$[0<type y;max abs x-y;0w]}'[strip;stored] from r lj a;
  delete strip,stored from select from j where not diff<=1e-6}           / a stored rollup against a fresh one
.ops.movers:{[a;c;T0;T1] X0:.var.pick[T0;c]; X1:.var.pick[T1;c];         / the explain, position by position
  s0:.var.at[a;sum X0`strip]; s1:.var.at[a;sum X1`strip];
  r:(select pos,today:neg strip[;s1] from X1) lj`pos xkey select pos,yesterday:neg strip[;s0] from X0;
  r:update move:today-yesterday from r; r idesc abs r`move}
.ops.dups:{[T] select from (select n:count i by pos,model,axis from T) where n>1}   / a position priced twice on one axis
.ops.breach:{[B] `day`unit xasc select day,unit,ev,VaR,hpl,rtpl,apl from B where 0<count each ev}   / one evidence pack
