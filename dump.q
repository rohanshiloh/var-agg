/ dump.q - the tests. Run: q dump.q
system"l var.q";
.t.F:0;
.t.run:{[name;f;tol] r:@[{(1b;x[])};f;{(0b;x)}]; e:$[r 0;"f"$r 1;0w]; p:(e<=tol)&not null e;
  .t.F+:not p; -1 (46$name),$[p;"PASS  ";"FAIL  "],$[r 0;string e;"'",r 1];}
H:.var.hist 501; I:.var.isp H;
T:.var.build[.var.win[H;1];.var.win[I;1]];                              / today: days 1-500
T0:.var.build[.var.win[H;0];.var.win[I;0]];                             / yesterday: days 0-499
X:.var.pick[T;.var.target]; f:sum X`strip;
d:.var.dflt 10000; trade:(enlist`OPP1)!enlist 2f;
.t.run["tail count: 5 of 500 at 99%";{abs 5-.var.m[.99;500]};0];
.t.run["VaR is the 5th worst P&L";{abs .var.var[.99;f]+asc[f] 4};0];
.t.run["firm VaR, target mix";{abs 223337.17451253656-.var.firm[.99;X]};1e-6];
.t.run["firm VaR, legacy mix";{abs 234344.71323836388-.var.firm[.99;.var.pick[T;.var.legacy]]};1e-6];
.t.run["strips add: desks sum to the firm";{max abs f-sum exec strip from .var.roll[X;enlist`desk]};1e-6];
.t.run["VaRs do not: desk VaRs sum to 337,418";{abs 337418.38054189825-sum exec VaR from .var.rep[.99;X;enlist`desk]};1e-6];
.t.run["linear positions: fr = sb";{a:first exec strip from T where pos=`FXF1,model=`fr;
  b:first exec strip from T where pos=`FXF1,model=`sb; max abs a-b};0];
.t.run["full reval: eqd desk VaR 120,200";{abs 120199.98524457049-.var.firm[.99;select from T where desk=`eqd,model=`fr]};1e-6];
.t.run["issuer spreads: credit desk VaR 87,809";{abs 87809.2434976432-.var.firm[.99;select from T where desk=`credit,model=`cc]};1e-6];
.t.run["two scenario sets refuse to add";{r:@[.var.roll[;enlist`desk];X,update axis:`mc from 1#X;{x}]; $[r~"axis";0f;1f]};0];
.t.run["ana sees London only";{$[all`LDN=exec entity from .var.sees[`ana;X];0f;1f]};0];
.t.run["ben's VaR = the rates desk's";{abs .var.firm[.99;.var.sees[`ben;X]]-.var.firm[.99;select from X where desk=`rates]};1e-9];
.t.run["an unknown user sees nothing";{"f"$count .var.sees[`zed;X]};0];
.t.run["Euler contributions sum to VaR";{abs .var.firm[.99;X]-sum exec contrib from .var.euler[.99;X;enlist`desk]};1e-6];
.t.run["default: each bond's 95% VaR is 0";{max abs .var.var[.95] each d};0];
.t.run["default: the pair's 95% VaR is 600,000";{abs 6e5-.var.var[.95;sum d]};0];
.t.run["default: ES 97.5% of the pair, 662,400";{abs 662400-.var.es[.975;sum d]};1e-6];
.t.run["explain adds up";{e:.var.explain[.99;.var.target;T0;T;trade]; abs e[`today]-e[`yesterday]+e[`window]+e`positions};1e-9];
.t.run["explain: the trade adds 33,773";{abs 33772.75276569583-.var.explain[.99;.var.target;T0;T;trade]`positions};1e-6];
A:.var.roll[X;`entity`desk];
.t.run["ops: a clean batch reconciles";{"f"$count .ops.recon[A;X;`entity`desk]};0];
.t.run["ops: a late trade breaks NYC eqd only";{r:.ops.recon[A;.var.scale[X;trade];`entity`desk];
  $[(1=count r)&`NYC`eqd~(first r`entity;first r`desk);0f;1f]};0];
.t.run["ops: a cut strip is caught";{"f"$1-count .ops.shape update strip:-1_'strip from X where pos=`FXF2};0];
.t.run["ops: a missing strip is caught";{r:.ops.missing[delete from X where pos=`BND3;.var.target];
  $[r~([] pos:enlist`BND3; model:enlist`cc);0f;1f]};0];
.t.run["ops: yesterday's strips, republished";{"f"$36-count .ops.stale[T0;T0]};0];
.t.run["ops: today's batch is fresh";{"f"$count .ops.stale[T0;T]};0];
.t.run["ops: movers add up to the VaR change";{abs 31288.276900990008-sum .ops.movers[.99;.var.target;T0;.var.scale[T;trade]]`move};1e-6];
Hb:.var.histS[750;(til 40),600+til 20]; Bt:.bt.run[.99;.var.build[Hb;.var.isp Hb];500+til 250]; Sm:.bt.summ Bt;
.t.run["backtest: firm exceptions 6, amber";{$[(6=Sm[`firm]`exc)&`amber=Sm[`firm]`zone;0f;1f]};0];
.t.run["backtest: fx amber on actual P&L only";{$[(3 6~"j"$Sm[`fx]`hyp`act)&`amber=Sm[`fx]`zone;0f;1f]};0];
.t.run["backtest: Kupiec at 6 of 250, 3.555";{abs 3.5553547710617437-Sm[`firm]`LRuc};1e-9];
.t.run["backtest: Christoffersen, firm 2.423";{abs 2.423191167241903-Sm[`firm]`LRind};1e-9];
.t.run["backtest: eqd over its limit on 27 days";{"f"$abs 27-Sm[`eqd]`limit};0];
.t.run["PLA: credit Spearman 0.9356";{abs 0.9356497863965823-Sm[`credit]`rs};1e-9];
.t.run["PLA: credit KS 0.080, still green";{$[(1e-9>abs .08-Sm[`credit]`ks)&`green=Sm[`credit]`pla;0f;1f]};0];
.t.run["evidence pack: 99 rows";{"f"$abs 99-count .ops.breach Bt};0];
S6:.st.S upsert .st.replay[H;`replay;0;10]; Ts:.st.run S6; Gf:.st.grid[S6;Ts;.var.target]; Gs:.st.grid[S6;Ts;.var.legacy];
.t.run["stress: the crash costs the firm 866,988";{abs -866987.5856820788-first exec firm from Gf where scenario=`crash};1e-6];
.t.run["stress: fx is linear, the crash costs 100,000";{abs -100000-first exec fx from Gf where scenario=`crash};1e-6];
.t.run["stress: sensitivities miss 44,387 on eqd";{abs -44386.95975512557-(first exec eqd from Gf where scenario=`crash)-first exec eqd from Gs where scenario=`crash};1e-6];
.t.run["stress strips refuse to join the window";{r:@[.var.roll[;enlist`desk];X,Ts;{x}]; $[r~"axis";0f;1f]};0];
.t.run["reverse stress: the move that loses 1,000,000";{abs 1e6-.st.reverse[.var.win[H;1];.var.target;1e6]`loss};1e-3];
.t.run["reverse stress: 14.36 standard deviations";{abs 14.359875277885116-.st.reverse[.var.win[H;1];.var.target;1e6]`k};1e-6];
-1 $[.t.F;string[.t.F]," FAILED";"all passed"];
exit .t.F
