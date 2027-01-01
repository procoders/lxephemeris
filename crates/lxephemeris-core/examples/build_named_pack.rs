//! Offline builder of the full named-asteroid pack: integrates JPL orbital elements, takes
//! near-Earth bodies from Horizons SPK files, and checks the result against JPL.
#![allow(clippy::all, clippy::pedantic, clippy::restriction)]
use lxephemeris_core::asteroid_pack::{build_asteroid_pack, encode_body, AsteroidPack, PackSpec};
use lxephemeris_core::daf::*;
use lxephemeris_core::*;
use std::collections::BTreeMap;
use std::sync::atomic::*;
use std::sync::Mutex;
type V=[f64;3];
const DAY:f64=86400.0; const AU:f64=149597870.7; const C:f64=299792.458;
const GMS:f64=1.3271244004127942e11;
const PL:[(i32,f64);11]=[(10,GMS),(199,2.2031868551400003e4),(299,3.2485859200000000e5),(399,3.9860043550702266e5),(301,4.9028001184575496e3),(4,4.2828375815756102e4),(5,1.2671276409999998e8),(6,3.7940584841799997e7),(7,5.7945563999999985e6),(8,6.8365271005803989e6),(9,9.755e2)];
const AS:[(u32,f64);16]=[(1,62.628888644409933),(2,13.665878145967422),(3,1.9205707002025889),(4,17.288232879171513),(7,1.1398723232184107),(10,5.6251476453852289),(15,2.0230209871098284),(16,1.5896582441709424),(31,1.0793714577033560),(52,2.6830359242821795),(65,0.93810575639151328),(87,2.1682320736996910),(88,1.1898077088121908),(107,1.4437384031866001),(511,3.8944831481705644),(704,2.8304096393299849)];
struct Tab{t0:f64,span:f64,n:usize,c:Vec<f64>} // per span 3*n
impl Tab{
 fn fit(t0:f64,t1:f64,span:f64,n:usize,f:impl Fn(f64)->V)->Tab{ let m=((t1-t0)/span).ceil() as usize; let mut c=vec![0.0;m*3*n];
  for i in 0..m{ let mid=t0+(i as f64+0.5)*span; for k in 0..n{ let a=std::f64::consts::PI*(k as f64+0.5)/n as f64; let p=f((mid+0.5*span*a.cos()).clamp(t0,t1));
    for x in 0..3{ for j in 0..n{ c[(i*3+x)*n+j]+=p[x]*(j as f64*a).cos()*(if j==0{1.0}else{2.0})/n as f64; } } } }
  Tab{t0,span,n,c}}
 fn at(&self,t:f64)->V{ let m=self.c.len()/(3*self.n); let u=(t-self.t0)/self.span; let i=(u.max(0.0) as usize).min(m-1); let x=2.0*(u-i as f64)-1.0; let x2=2.0*x;
  std::array::from_fn(|a|{let c=&self.c[(i*3+a)*self.n..(i*3+a+1)*self.n]; let (mut b1,mut b2)=(0.0,0.0); for j in (1..self.n).rev(){let b=c[j]+x2*b1-b2;b2=b1;b1=b;} c[0]+x*b1-b2})}
}
fn el2state(e:f64,q:f64,i:f64,om:f64,w:f64,tp:f64,t:f64)->(V,V){ // helio ICRF km, km/s ; t, tp JD
 let a=q*AU/(1.0-e); let n=(GMS/a.powi(3)).sqrt(); let m=(n*(t-tp)*DAY).rem_euclid(std::f64::consts::TAU); let mut ea=if e>0.8{std::f64::consts::PI}else{m};
 for _ in 0..60{ let d=(ea-e*ea.sin()-m)/(1.0-e*ea.cos()); ea-=d; if d.abs()<1e-16{break} }
 let (se,ce)=ea.sin_cos(); let b=(1.0-e*e).sqrt(); let r=a*(1.0-e*ce); let (x,y)=(a*(ce-e),a*b*se); let (vx,vy)=(-a*a*n*se/r,a*a*n*b*ce/r);
 let (so,co)=om.to_radians().sin_cos(); let (sw,cw)=w.to_radians().sin_cos(); let (si,ci)=i.to_radians().sin_cos();
 let p=[co*cw-so*sw*ci,so*cw+co*sw*ci,sw*si]; let qv=[-co*sw-so*cw*ci,-so*sw+co*cw*ci,cw*si];
 let eps=(84381.448_f64/3600.0).to_radians(); let (s,c)=eps.sin_cos(); let rot=|v:V|[v[0],c*v[1]-s*v[2],s*v[1]+c*v[2]];
 (rot(std::array::from_fn(|k|x*p[k]+y*qv[k])),rot(std::array::from_fn(|k|vx*p[k]+vy*qv[k])))}
struct Env<'a>{pl:&'a [Tab],ast:&'a [(u32,f64,Tab)]}
fn norm(a:&V)->f64{(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]).sqrt()}
// acceleration for a set of bodies; mutual gravity if gm given
fn acc(env:&Env,t:f64,p:&[V],v:&[V],gm:Option<&[f64]>,ids:&[u32],ng:&[[f64;3]],out:&mut[V]){
 let pls:Vec<V>=env.pl.iter().map(|x|x.at(t)).collect(); let h=30.0; let vs={let a=env.pl[0].at(t-h);let b=env.pl[0].at(t+h);std::array::from_fn::<f64,3,_>(|k|(b[k]-a[k])/(2.0*h))};
 let asts:Vec<V>=env.ast.iter().map(|x|x.2.at(t)).collect();
 for i in 0..p.len(){ let mut a=[0.0;3];
  let mut add=|q:&V,g:f64|{let d=[q[0]-p[i][0],q[1]-p[i][1],q[2]-p[i][2]]; let r2=d[0]*d[0]+d[1]*d[1]+d[2]*d[2]; let k=g/(r2*r2.sqrt()); for x in 0..3{a[x]+=k*d[x]}};
  for (q,(_,g)) in pls.iter().zip(PL){add(q,g)}
  for (q,(id,g,_)) in asts.iter().zip(env.ast){ if *id!=ids[i]{add(q,*g)} }
  if let Some(gm)=gm{ for j in 0..p.len(){ if j!=i{add(&p[j],gm[j])} } }
  let r:V=std::array::from_fn(|k|p[i][k]-pls[0][k]); let u:V=std::array::from_fn(|k|v[i][k]-vs[k]); let d=norm(&r); let v2:f64=u.iter().map(|x|x*x).sum(); let rv:f64=(0..3).map(|k|r[k]*u[k]).sum();
  let f=GMS/(C*C*d*d*d); for k in 0..3{a[k]+=f*((4.0*GMS/d-v2)*r[k]+4.0*rv*u[k])}
  if ng[i]!=[0.0;3]{ let g=(AU/d).powi(2)*AU/(DAY*DAY); let hv=[r[1]*u[2]-r[2]*u[1],r[2]*u[0]-r[0]*u[2],r[0]*u[1]-r[1]*u[0]]; let hn=norm(&hv); let rh=r.map(|x|x/d); let nh=hv.map(|x|x/hn); let th=[nh[1]*rh[2]-nh[2]*rh[1],nh[2]*rh[0]-nh[0]*rh[2],nh[0]*rh[1]-nh[1]*rh[0]]; for k in 0..3{a[k]+=g*(ng[i][0]*rh[k]+ng[i][1]*th[k]+ng[i][2]*nh[k])} }
  out[i]=a; } }
#[derive(Clone)] struct St{p:Vec<V>,v:Vec<V>}
// Gragg-Bulirsch-Stoer from t to t1; hs persists the step
fn advance(env:&Env,s:&mut St,mut t:f64,t1:f64,hs:&mut f64,gm:Option<&[f64]>,ids:&[u32],ng:&[[f64;3]]){
 let n=s.p.len(); let dir=(t1-t).signum(); const K:usize=9; let mut a=vec![[0.0;3];n];
 while (t1-t)*dir>1e-6{
  let full=hs.abs(); let mut h=full.min((t1-t).abs())*dir; 
  loop{ let mut tab:Vec<Vec<f64>>=vec![]; let mut ok=None; let mut a0=vec![[0.0;3];n]; acc(env,t,&s.p,&s.v,gm,ids,ng,&mut a0);
   for k in 0..K{ let m=2*(k+1); let d=h/m as f64; let (mut p0,mut v0)=(s.p.clone(),s.v.clone()); let mut p1:Vec<V>=(0..n).map(|i|std::array::from_fn(|x|p0[i][x]+d*v0[i][x])).collect(); let mut v1:Vec<V>=(0..n).map(|i|std::array::from_fn(|x|v0[i][x]+d*a0[i][x])).collect();
    for j in 1..m{ acc(env,t+d*j as f64,&p1,&v1,gm,ids,ng,&mut a); for i in 0..n{for x in 0..3{ let np=p0[i][x]+2.0*d*v1[i][x]; let nv=v0[i][x]+2.0*d*a[i][x]; p0[i][x]=p1[i][x]; v0[i][x]=v1[i][x]; p1[i][x]=np; v1[i][x]=nv; }} }
    acc(env,t+h,&p1,&v1,gm,ids,ng,&mut a);
    let mut row:Vec<f64>=Vec::with_capacity(6*n); for i in 0..n{for x in 0..3{row.push(0.5*(p1[i][x]+p0[i][x]+d*v1[i][x])-s.p[i][x])}} for i in 0..n{for x in 0..3{row.push(0.5*(v1[i][x]+v0[i][x]+d*a[i][x])-s.v[i][x])}}
    let mut cur=row; let mut err=0.0_f64; for j in 0..k{ let f=((k+1) as f64/(k-j) as f64).powi(2)-1.0; let nx:Vec<f64>=cur.iter().zip(&tab[j]).map(|(c,p)|c+(c-p)/f).collect(); if j==k-1{ for z in 0..3*n{err=err.max((nx[z]-cur[z]).abs()); } } let old=std::mem::replace(&mut cur,nx); tab[j]=old; }
    tab.push(cur.clone()); if k>=3&&err<1e-5{ ok=Some((k,cur)); break } }
   if let Some((k,c))=ok{ for i in 0..n{for x in 0..3{s.p[i][x]+=c[3*i+x];s.v[i][x]+=c[3*(n+i)+x]}} t+=h; if h.abs()>=full*0.999||k>6{ *hs=h.abs()*if k<=6{1.3}else if k==7{1.0}else{0.8}; } break } 
   h*=0.5; *hs=h.abs(); if h.abs()<1.0{panic!("step underflow")} } } }

const H: f64 = 8.0 * DAY;
const KF: usize = 6;
const NB: usize = 27;
/// Perturber positions and the Sun's velocity at one instant.
#[derive(Clone, Copy)]
struct Snap { x: [[f64; NB]; 3], sv: V }
struct Model { t0: f64, t1: f64, e0: f64, lo: i64, pl: Vec<Tab>, ast: Vec<(u32, f64, Tab)>, fr: Vec<f64>, idx: Vec<Vec<usize>>, snaps: Vec<Snap>, gm: [f64; NB] }
type Row = (u32, f64, V, V);
fn et(j: f64) -> f64 { (j - JD_J2000) * DAY }

impl Model {
    fn snap(pl: &[Tab], ast: &[(u32, f64, Tab)], t: f64) -> Snap {
        let mut x = [[0.0; NB]; 3];
        for (i, p) in pl.iter().map(|p| p.at(t)).chain(ast.iter().map(|a| a.2.at(t))).enumerate() { for k in 0..3 { x[k][i] = p[k]; } }
        let (a, b) = (pl[0].at(t - 30.0), pl[0].at(t + 30.0));
        Snap { x, sv: std::array::from_fn(|k| (b[k] - a[k]) / 60.0) }
    }
    fn new(el: &BTreeMap<u32, [f64; 7]>, t0: f64, t1: f64, threads: usize) -> Self {
        let b = AniseSpkBackend::from_bsp_paths(&["data/de440s.bsp"]).unwrap();
        let pad = t1 + 64.0 * DAY;
        let pl: Vec<Tab> = std::thread::scope(|s| PL.iter().map(|(id, _)| { let b = &b; s.spawn(move || {
            let f = |t: f64| b.state_icrf_km_split(*id, 0, JD_J2000, t / DAY).unwrap().pos_km;
            let (sp, n) = match *id { 301 | 399 | 10 => (4.0, 14), 199 => (8.0, 16), _ => (16.0, 14) };
            Tab::fit(t0, pad, sp * DAY, n, f) }) }).collect::<Vec<_>>().into_iter().map(|h| h.join().unwrap()).collect());
        let rows: Vec<Row> = AS.iter().map(|(m, _)| start(&b, *m, &el[m])).collect();
        let e0 = rows[0].1;
        assert!(rows.iter().all(|r| r.1 == e0));
        let (ids, gms): (Vec<u32>, Vec<f64>) = AS.iter().cloned().unzip();
        let (span, n, z) = (64.0 * DAY, 18_usize, vec![[0.0; 3]; 16]);
        let m = ((t1 - t0) / span).ceil() as usize;
        let cheb = |k: usize| std::f64::consts::PI * (k as f64 + 0.5) / n as f64;
        let mut nodes: Vec<(f64, usize)> = (0..m * n).map(|q| (t0 + ((q / n) as f64 + 0.5) * span + 0.5 * span * cheb(q % n).cos(), q)).collect();
        nodes.sort_by(|a, b| a.0.total_cmp(&b.0));
        let split = nodes.partition_point(|x| x.0 < e0);
        let mut smp = vec![[[0.0; 3]; 16]; m * n];
        let env0 = Env { pl: &pl, ast: &[] };
        for list in [nodes[split..].to_vec(), nodes[..split].iter().rev().cloned().collect()] {
            let mut s = St { p: rows.iter().map(|x| x.2).collect(), v: rows.iter().map(|x| x.3).collect() };
            let (mut t, mut h) = (e0, 10.0 * DAY);
            for (tt, q) in list { advance(&env0, &mut s, t, tt, &mut h, Some(&gms), &ids, &z); t = tt; smp[q].copy_from_slice(&s.p); }
        }
        let ast: Vec<(u32, f64, Tab)> = (0..16).map(|q| { let mut c = vec![0.0; m * 3 * n];
            for i in 0..m { for k in 0..n { for x in 0..3 { for j in 0..n { c[(i * 3 + x) * n + j] += smp[i * n + k][q][x] * (j as f64 * cheb(k)).cos() * (if j == 0 { 1.0 } else { 2.0 }) / n as f64; } } } }
            (ids[q], gms[q], Tab { t0, span, n, c }) }).collect();
        let mut fr: Vec<f64> = (1..=KF).flat_map(|k| (0..=2 * k).map(move |j| j as f64 / (2 * k) as f64)).collect();
        fr.sort_by(f64::total_cmp); fr.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let idx = (1..=KF).map(|k| (0..=2 * k).map(|j| fr.iter().position(|f| (f - j as f64 / (2 * k) as f64).abs() < 1e-12).unwrap()).collect()).collect();
        let (lo, hi) = (((t0 - e0) / H).ceil() as i64, ((t1 - e0) / H).floor() as i64);
        let total = (hi - lo) as usize * fr.len();
        let mut snaps = vec![Snap { x: [[0.0; NB]; 3], sv: [0.0; 3] }; total];
        let chunk = total / threads + 1;
        std::thread::scope(|s| for (c, out) in snaps.chunks_mut(chunk).enumerate() { let (pl, ast, fr) = (&pl, &ast, &fr);
            s.spawn(move || for (k, o) in out.iter_mut().enumerate() { let q = c * chunk + k; *o = Self::snap(pl, ast, e0 + H * ((lo + (q / fr.len()) as i64) as f64 + fr[q % fr.len()])); }); });
        let gm = std::array::from_fn(|i| if i < 11 { PL[i].1 } else { AS[i - 11].1 });
        Model { t0, t1, e0, lo, pl, ast, fr, idx, snaps, gm }
    }
    fn acc(&self, s: &Snap, p: &V, v: &V, gm: &[f64; NB]) -> V {
        let mut w = [[0.0; NB]; 3];
        for i in 0..NB { let d = [s.x[0][i] - p[0], s.x[1][i] - p[1], s.x[2][i] - p[2]]; let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]; let k = gm[i] / (r2 * r2.sqrt()); w[0][i] = k * d[0]; w[1][i] = k * d[1]; w[2][i] = k * d[2]; }
        let mut a: V = std::array::from_fn(|k| w[k].iter().rev().sum());
        let r: V = std::array::from_fn(|k| p[k] - s.x[k][0]); let u: V = std::array::from_fn(|k| v[k] - s.sv[k]);
        let d = norm(&r); let v2: f64 = u.iter().map(|x| x * x).sum(); let rv: f64 = (0..3).map(|k| r[k] * u[k]).sum();
        let f = GMS / (C * C * d * d * d);
        for k in 0..3 { a[k] += f * ((4.0 * GMS / d - v2) * r[k] + 4.0 * rv * u[k]); }
        a
    }
    /// One fixed extrapolation step; `None` when the error estimate says it needs a finer one.
    fn fixed(&self, i: i64, back: bool, p: &V, v: &V, gm: &[f64; NB]) -> Option<(V, V, V)> {
        let base = (i - self.lo) as usize * self.fr.len(); let n = self.fr.len();
        let at = |k: usize, j: usize| &self.snaps[base + if back { n - 1 - self.idx[k][j] } else { self.idx[k][j] }];
        let h = if back { -H } else { H }; let a0 = self.acc(at(0, 0), p, v, gm);
        let mut tab = [[0.0; 6]; KF]; let mut err = f64::INFINITY;
        for k in 0..KF { let m = 2 * (k + 1); let d = h / m as f64;
            let (mut p0, mut v0) = (*p, *v); let mut p1: V = std::array::from_fn(|x| p[x] + d * v[x]); let mut v1: V = std::array::from_fn(|x| v[x] + d * a0[x]);
            for j in 1..m { let a = self.acc(at(k, j), &p1, &v1, gm); for x in 0..3 { let np = p0[x] + 2.0 * d * v1[x]; let nv = v0[x] + 2.0 * d * a[x]; p0[x] = p1[x]; v0[x] = v1[x]; p1[x] = np; v1[x] = nv; } }
            let a = self.acc(at(k, m), &p1, &v1, gm);
            let mut cur: [f64; 6] = std::array::from_fn(|x| if x < 3 { 0.5 * (p1[x] + p0[x] + d * v1[x]) - p[x] } else { 0.5 * (v1[x - 3] + v0[x - 3] + d * a[x - 3]) - v[x - 3] });
            for j in 0..k { let f = ((k + 1) as f64 / (k - j) as f64).powi(2) - 1.0; let nx: [f64; 6] = std::array::from_fn(|x| cur[x] + (cur[x] - tab[j][x]) / f); if j + 1 == k { err = (0..3).map(|x| (nx[x] - cur[x]).abs().max((nx[x + 3] - cur[x + 3]).abs() * H)).fold(0.0, f64::max); } tab[j] = cur; cur = nx; }
            tab[k] = cur; }
        if err > 1e-5 { return None; }
        let c = tab[KF - 1]; Some((std::array::from_fn(|x| p[x] + c[x]), std::array::from_fn(|x| v[x] + c[x + 3]), a0))
    }
    fn orbit(&self, (mpc, e, p, v): Row) -> Orbit {
        let mut gm = self.gm; for (i, (id, _)) in AS.iter().enumerate() { if *id == mpc { gm[11 + i] = 0.0; } }
        let env = Env { pl: &self.pl, ast: &self.ast }; let full = |t: f64, p: &V, v: &V| self.acc(&Self::snap(&self.pl, &self.ast, t), p, v, &gm);
        let mut nodes: Vec<(f64, V, V, V)> = vec![]; let mut slow = 0;
        let hi = self.lo + (self.snaps.len() / self.fr.len()) as i64;
        for back in [false, true] { let end = if back { self.t0 } else { self.t1 }; let sg = if back { -1.0 } else { 1.0 };
            let mut s = St { p: vec![p], v: vec![v] }; let mut t = e;
            let fine = |s: &mut St, t: &mut f64, to: f64, nodes: &mut Vec<(f64, V, V, V)>| { let n = ((to - *t).abs() / DAY).ceil().max(1.0) as i32; let t00 = *t; let mut h = 0.5 * DAY;
                for q in 1..=n { nodes.push((*t, s.p[0], s.v[0], full(*t, &s.p[0], &s.v[0]))); let tt = if q == n { to } else { t00 + (to - t00) * f64::from(q) / f64::from(n) }; advance(&env, s, *t, tt, &mut h, None, &[mpc], &[[0.0; 3]]); *t = tt; } };
            let g = (e - self.e0) / H; let mut i = if back { g.floor() } else { g.ceil() } as i64; let t_grid = self.e0 + i as f64 * H;
            if (t_grid - t).abs() > 1.0 { fine(&mut s, &mut t, t_grid, &mut nodes); }
            while if back { i > self.lo } else { i < hi } { let c = if back { i - 1 } else { i }; let to = self.e0 + (i as f64 + sg) * H;
                match self.fixed(c, back, &s.p[0], &s.v[0], &gm) { Some((np, nv, a)) => { nodes.push((t, s.p[0], s.v[0], a)); s.p[0] = np; s.v[0] = nv; t = to; } None => { slow += 1; fine(&mut s, &mut t, to, &mut nodes); } }
                i += sg as i64; }
            if (end - t).abs() > 1e-6 { fine(&mut s, &mut t, end, &mut nodes); }
            nodes.push((t, s.p[0], s.v[0], full(t, &s.p[0], &s.v[0]))); }
        nodes.sort_by(|a, b| a.0.total_cmp(&b.0)); nodes.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-6);
        Orbit { nodes, slow }
    }
    fn helio(&self, o: &Orbit, t: f64) -> (V, V) { let (p, v) = o.at(t); let (s, a, b) = (self.pl[0].at(t), self.pl[0].at(t - 30.0), self.pl[0].at(t + 30.0)); (std::array::from_fn(|k| p[k] - s[k]), std::array::from_fn(|k| v[k] - (b[k] - a[k]) / 60.0)) }
    fn earth(&self, t: f64) -> (V, V) { let f = |t: f64| { let (e, s) = (self.pl[3].at(t), self.pl[0].at(t)); std::array::from_fn::<f64, 3, _>(|k| e[k] - s[k]) }; let (a, b) = (f(t - 30.0), f(t + 30.0)); (f(t), std::array::from_fn(|k| (b[k] - a[k]) / 60.0)) }
}
/// Barycentric states joined by quintic Hermite arcs.
struct Orbit { nodes: Vec<(f64, V, V, V)>, slow: usize }
impl Orbit { fn at(&self, t: f64) -> (V, V) {
    let i = self.nodes.partition_point(|n| n.0 <= t).clamp(1, self.nodes.len() - 1); let (a, b) = (&self.nodes[i - 1], &self.nodes[i]); let h = b.0 - a.0; let u = (t - a.0) / h;
    let mut out = ([0.0; 3], [0.0; 3]);
    for k in 0..3 { let (c1, c2) = (a.2[k] * h, a.3[k] * h * h / 2.0); let (x, y, z) = (b.1[k] - a.1[k] - c1 - c2, b.2[k] * h - c1 - 2.0 * c2, b.3[k] * h * h - 2.0 * c2);
        let (c3, c4, c5) = (10.0 * x - 4.0 * y + 0.5 * z, -15.0 * x + 7.0 * y - z, 6.0 * x - 3.0 * y + 0.5 * z);
        out.0[k] = a.1[k] + u * (c1 + u * (c2 + u * (c3 + u * (c4 + u * c5)))); out.1[k] = (c1 + u * (2.0 * c2 + u * (3.0 * c3 + u * (4.0 * c4 + u * 5.0 * c5)))) / h; }
    out } }
struct Spk(Vec<(f64, f64, Vec<f64>)>, i32);
impl Spk { fn load(p: &str) -> Self { let by = std::fs::read(p).unwrap(); let d = parse_daf_spk(&by, p).unwrap(); let id = d.segments[0].target_id; assert!(d.segments.iter().all(|s| (s.target_id, s.center_id, s.frame_id, s.spk_type) == (id, 10, 1, 21)), "{p}"); let mut s: Vec<_> = d.segments.iter().map(|s| (s.start_et_s, s.end_et_s, extract_segment_words(&by, s, d.little_endian, p).unwrap())).collect(); s.sort_by(|a, b| a.0.total_cmp(&b.0)); Spk(s, id) }
    fn at(&self, t: f64) -> (V, V) { eval_spk_type21(&self.0[self.0.partition_point(|s| s.1 < t).min(self.0.len() - 1)].2, t, self.1).unwrap() } }
fn start(b: &AniseSpkBackend, mpc: u32, x: &[f64; 7]) -> Row { let (p, v) = el2state(x[1], x[2], x[3], x[4], x[5], x[6], x[0]); let s = b.state_icrf_km_split(10, 0, x[0], 0.0).unwrap(); (mpc, et(x[0]), std::array::from_fn(|k| p[k] + s.pos_km[k]), std::array::from_fn(|k| v[k] + s.vel_km_s[k])) }
fn spks(dir: &str) -> Vec<(u32, String)> { let mut v: Vec<_> = std::fs::read_dir(dir).unwrap().filter_map(|e| { let p = e.ok()?.path(); if p.extension()? != "bsp" { return None; } Some((p.file_stem()?.to_str()?.parse().ok()?, p.to_str()?.to_owned())) }).collect(); v.sort(); v }
fn par<T: Sync, R: Send>(n: usize, items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> { let nx = AtomicUsize::new(0); let out = Mutex::new(vec![]); std::thread::scope(|s| for _ in 0..n { s.spawn(|| while let Some(x) = items.get(nx.fetch_add(1, Ordering::Relaxed)) { let r = f(x); out.lock().unwrap().push(r); }); }); out.into_inner().unwrap() }
fn sep(p: &V, q: &V, e: &V) -> f64 { (norm(&std::array::from_fn(|k| p[k] - q[k])) / norm(&std::array::from_fn(|k| p[k] - e[k]))).to_degrees() * 3600.0 }
fn write_part(path: &str, blocks: &[(u32, Vec<u8>)]) { let mut o = vec![]; for (m, b) in blocks { o.extend(m.to_le_bytes()); o.extend((b.len() as u32).to_le_bytes()); o.extend(b); } let t = format!("{path}.tmp"); std::fs::write(&t, o).unwrap(); std::fs::rename(t, path).unwrap(); }

fn main() {
    let a: Vec<String> = std::env::args().collect(); let clk = std::time::Instant::now();
    let threads = std::env::var("THREADS").ok().and_then(|x| x.parse().ok()).unwrap_or(6);
    let (t0, t1) = (et(2396752.5), et(2488073.5));
    let spec = PackSpec { center_id: 10, frame_id: 1, start_et_s: t0, end_et_s: t1, tolerance_arcsec: 0.02, root_spans: 90 };
    if a[1] == "merge" { // merge <out> <part>...   earlier parts win
        let mut all: BTreeMap<u32, Vec<u8>> = BTreeMap::new();
        for p in &a[3..] { let d = std::fs::read(p).unwrap(); let mut i = 0; while i < d.len() { let m = u32::from_le_bytes(d[i..i + 4].try_into().unwrap()); let n = u32::from_le_bytes(d[i + 4..i + 8].try_into().unwrap()) as usize; all.entry(m).or_insert_with(|| d[i + 8..i + 8 + n].to_vec()); i += 8 + n; } }
        let n = all.len(); let out = build_asteroid_pack(&spec, all.into_iter().collect()).unwrap(); std::fs::write(&a[2], &out).unwrap(); println!("{n} bodies, {:.1} MB", out.len() as f64 / 1e6); return; }
    let d: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&a[2]).unwrap()).unwrap();
    let g = |r: &serde_json::Value, i: usize| r[i].as_str().and_then(|x| x.parse::<f64>().ok()).unwrap_or(0.0);
    let el: BTreeMap<u32, [f64; 7]> = d["data"].as_array().unwrap().iter().map(|r| ((r[0].as_i64().unwrap_or_else(|| r[0].as_str().unwrap().parse().unwrap()) - 20_000_000) as u32, [g(r, 3), g(r, 4), g(r, 5), g(r, 6), g(r, 7), g(r, 8), g(r, 9)])).collect();
    let times: Vec<f64> = (0..3000).map(|i| t0 + (t1 - t0) * (f64::from(i) * 0.618_033_988_749_895).fract()).collect();
    let md = Model::new(&el, t0, t1, threads); eprintln!("model {:.1}s", clk.elapsed().as_secs_f64());
    let b = AniseSpkBackend::from_bsp_paths(&["data/de440s.bsp"]).unwrap(); let near = |r: &[f64; 7]| r[2] < 1.3;
    match a[1].as_str() {
        "check" => { // check <elements> <spk dir>: integration against JPL
            println!("mpc,arcsec,arcsec1900,slow"); for (m, w, w19, s) in par(threads, &spks(&a[3]), |(m, p)| { let k = Spk::load(p); let o = md.orbit(start(&b, *m, &el[m])); let (mut w, mut w19) = (0.0_f64, 0.0_f64); for &t in &times { let e = sep(&k.at(t).0, &md.helio(&o, t).0, &md.earth(t).0); w = w.max(e); if t > et(2415020.5) { w19 = w19.max(e); } } (*m, w, w19, o.slow) }) { println!("{m},{w:.5},{w19:.5},{s}"); } }
        "pack" => { // pack <elements> <spk dir> <pack>: finished file against JPL
            let pk = AsteroidPack::open(&a[4]).unwrap(); println!("mpc,arcsec,arcsec1900"); for (m, w, w19) in par(threads, &spks(&a[3]), |(m, p)| { let k = Spk::load(p); let (mut w, mut w19) = (0.0_f64, 0.0_f64); for &t in &times { let e = sep(&k.at(t).0, &pk.state_km(k.1, t).unwrap().0, &md.earth(t).0); w = w.max(e); if t > et(2415020.5) { w19 = w19.max(e); } } (*m, w, w19) }) { println!("{m},{w:.5},{w19:.5}"); } }
        "spk" => { // spk <elements> <spk dir> <part>
            let r = par(threads, &spks(&a[3]), |(m, p)| { let k = Spk::load(p); assert!((k.0[0].0 - t0).abs() < 1.0 && (k.0.last().unwrap().1 - t1).abs() < 1.0 && k.1 == (20_000_000 + m) as i32, "{p}"); (*m, encode_body(&spec, |t| Ok(k.at(t)), |t| Ok(md.earth(t))).unwrap_or_else(|e| panic!("{m}: {e}"))) }); write_part(&a[4], &r); }
        "bsp" => { // bsp <elements> <kernel.bsp> <part>: the 68 bodies of the existing kernel
            let k = AniseSpkBackend::from_bsp_paths(&["data/de440s.bsp", a[3].as_str()]).unwrap(); let ids: Vec<u32> = MINOR_BODIES_68.iter().map(|m| m.mpc.0).collect();
            let st = |m: u32, t: f64| { let s = k.state_icrf_km_split(20_000_000 + m as i32, 10, JD_J2000, t / DAY)?; Ok((s.pos_km, s.vel_km_s)) };
            let r = par(threads, &ids, |m| (*m, encode_body(&spec, |t| st(*m, t), |t| Ok(md.earth(t))).unwrap_or_else(|e| panic!("{m}: {e}")))); write_part(&a[4], &r); }
        "bennu" => { // bennu <elements> <JPL special kernel> <part>: JPL from 1900, integrated before
            let by = std::fs::read(&a[3]).unwrap(); let df = parse_daf_spk(&by, &a[3]).unwrap();
            let mut sg: Vec<(f64, f64, Vec<f64>)> = df.segments.iter().filter(|s| s.start_et_s < t1 + DAY).map(|s| { assert!((s.target_id, s.center_id, s.frame_id, s.spk_type) == (2_101_955, 10, 1, 2)); (s.start_et_s, s.end_et_s, extract_segment_words(&by, s, df.little_endian, &a[3]).unwrap()) }).collect();
            sg.sort_by(|x, y| x.0.total_cmp(&y.0)); assert!(sg.windows(2).all(|w| (w[1].0 - w[0].1).abs() < 1e-3), "gap");
            let jpl = |t: f64| -> (V, V) { let w = &sg[sg.partition_point(|s| s.1 < t).min(sg.len() - 1)].2; let n = w.len(); let (init, len, rs, cnt) = (w[n - 4], w[n - 3], w[n - 2] as usize, w[n - 1] as usize); let r = (((t - init) / len) as usize).min(cnt - 1) * rs; let (mid, rad, m) = (w[r], w[r + 1], (rs - 2) / 3); let x = (t - mid) / rad;
                let mut o = ([0.0; 3], [0.0; 3]); for k in 0..3 { let c = &w[r + 2 + k * m..r + 2 + (k + 1) * m]; let (mut p0, mut p1, mut d0, mut d1) = (1.0, x, 0.0, 1.0); o.0[k] = c[0] + c[1] * x; o.1[k] = c[1]; for q in c.iter().skip(2) { let (p2, d2) = (2.0 * x * p1 - p0, 2.0 * p1 + 2.0 * x * d1 - d0); o.0[k] += q * p2; o.1[k] += q * d2; (p0, p1, d0, d1) = (p1, p2, d1, d2); } o.1[k] /= rad; } o };
            let e = sg[0].0 + DAY; let yr = 365.25 * DAY; let env = Env { pl: &md.pl, ast: &md.ast };
            let run = |e: f64, to: f64, ng: V| { let (p, v) = jpl(e); let s0 = md.pl[0].at(e); let (sa, sb) = (md.pl[0].at(e - 30.0), md.pl[0].at(e + 30.0));
                let (mut s, mut t, mut h, mut out) = (St { p: vec![std::array::from_fn(|k| p[k] + s0[k])], v: vec![std::array::from_fn(|k| v[k] + (sb[k] - sa[k]) / 60.0)] }, e, DAY, vec![]); let sg = (to - e).signum();
                loop { let a = md.acc(&Model::snap(&md.pl, &md.ast, t), &s.p[0], &s.v[0], &md.gm); out.push((t, s.p[0], s.v[0], a)); if (to - t).abs() < 1e-6 { break; } let nt = if (to - t) * sg < 2.0 * DAY { to } else { t + sg * 2.0 * DAY }; advance(&env, &mut s, t, nt, &mut h, None, &[101_955], &[ng]); t = nt; }
                out.sort_by(|x, y| x.0.total_cmp(&y.0)); Orbit { nodes: out, slow: 0 } };
            let worst = |o: &Orbit, a: f64, b: f64| (0..8000).map(|i| a + (b - a) * f64::from(i) / 8000.0).map(|t| sep(&jpl(t).0, &md.helio(o, t).0, &md.earth(t).0)).fold(0.0, f64::max);
            // The published elements omit Bennu's radiation forces, so fit A1 and A2 to JPL over 1900-1950.
            let grid: Vec<f64> = (1..=1500).map(|i| e + 50.0 * yr * f64::from(i) / 1500.0).collect(); let pos = |ng: V| -> Vec<f64> { let o = run(e, e + 50.0 * yr, ng); grid.iter().flat_map(|&t| md.helio(&o, t).0).collect() };
            let want: Vec<f64> = grid.iter().flat_map(|&t| jpl(t).0).collect(); let mut ng = [0.0, -4.5e-14, 0.0]; let st = [1e-13, 1e-15];
            for _ in 0..4 { let sols = par(threads, &[0usize, 1, 2], |&q| { let mut x = ng; if q > 0 { x[q - 1] += st[q - 1]; } (q, pos(x)) }); let get = |q| &sols.iter().find(|s| s.0 == q).unwrap().1; let b = get(0); let r: Vec<f64> = want.iter().zip(b).map(|(w, x)| w - x).collect(); let d: Vec<Vec<f64>> = (1..3).map(|q| get(q).iter().zip(b).map(|(x, y)| x - y).collect()).collect();
                let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>(); let (a, b2, c, f, h) = (dot(&d[0], &d[0]), dot(&d[0], &d[1]), dot(&d[1], &d[1]), dot(&d[0], &r), dot(&d[1], &r)); let det = a * c - b2 * b2; ng[0] += st[0] * (f * c - h * b2) / det; ng[1] += st[1] * (a * h - b2 * f) / det; println!("rms {:.2} km -> A1 {:.4e} A2 {:.4e}", (dot(&r, &r) / grid.len() as f64).sqrt(), ng[0], ng[1]); }
            println!("fitted arc 1900-1950: {:.3} arcsec", worst(&run(e, e + 50.0 * yr, ng), e, e + 50.0 * yr));
            println!("independent 1950-2000: {:.3} arcsec", worst(&run(e + 50.0 * yr, e + 100.0 * yr, ng), e + 50.0 * yr, e + 100.0 * yr));
            println!("backwards 1950-1900: {:.3} arcsec", worst(&run(e + 50.0 * yr, e, ng), e, e + 50.0 * yr));
            let bk = run(e, t0, ng); let near = (0..18000).map(|i| t0 + (e - t0) * f64::from(i) / 18000.0).map(|t| { let (p, q) = (md.helio(&bk, t).0, md.earth(t).0); (norm(&std::array::from_fn(|k| p[k] - q[k])) / AU, t / DAY + JD_J2000) }).fold((9.0, 0.0), |a, b| if b.0 < a.0 { b } else { a }); println!("closest to Earth before 1900: {near:?}");
            let st = |t: f64| if t < e { md.helio(&bk, t) } else { jpl(t) }; write_part(&a[4], &[(101_955, encode_body(&spec, |t| Ok(st(t)), |t| Ok(md.earth(t))).unwrap())]); }
        "part" => { // part <elements> <part> <from> <to>
            let keys: Vec<u32> = el.iter().filter(|(m, r)| **m < 2_000_000 && **m != 134_340 && !near(r)).map(|x| *x.0).collect(); let (i, j): (usize, usize) = (a[4].parse().unwrap(), a[5].parse().unwrap()); let keys = &keys[i.min(keys.len())..j.min(keys.len())];
            let sl = AtomicUsize::new(0); let r = par(threads, keys, |m| { let o = md.orbit(start(&b, *m, &el[m])); sl.fetch_add(o.slow, Ordering::Relaxed); (*m, encode_body(&spec, |t| Ok(md.helio(&o, t)), |t| Ok(md.earth(t))).unwrap_or_else(|e| panic!("{m}: {e}"))) });
            println!("{} bodies, {} fine steps, {:.1} MB", r.len(), sl.load(Ordering::Relaxed), r.iter().map(|x| x.1.len()).sum::<usize>() as f64 / 1e6); write_part(&a[3], &r); }
        x => panic!("unknown mode {x}"),
    }
    eprintln!("total {:.1}s", clk.elapsed().as_secs_f64());
}
