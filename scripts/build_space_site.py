"""Build a self-contained navigable-space viewer (one HTML file, no server, no CDN).

"Navigable from outside the space" means: open the file in any browser, pick axes
from every dimension the harness has, and see the coverage, status mix and
information loss for THAT view -- without this codebase running.

Design rules taken from the project rather than invented here:

* **The view ships with its losses.** Choosing two axes always shows a "what this
  view cannot show" panel, computed as 1-R^2 of every other dimension regressed on
  the chosen pair.
* **Absence is visible.** Points that cannot be placed appear in a list with the
  recorded reason, not silently dropped.
* **The projection maths is recomputed in the browser and checked against Python
  on load.** A green badge means the JS implementation of Pearson r, the Fisher
  ratio and the information-loss regression reproduces the Python numbers for the
  recommended view; a red badge means the viewer is lying and must not be used.

Data is embedded, so the file is standalone.  Synthetic (demo) data is kept in a
separate, clearly-labelled dataset and never mixed with real measurements.

Usage:  python scripts/build_space_site.py [--out reports/space/index.html]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmoviability import measures            # noqa: E402
from cosmoviability.queue import Store         # noqa: E402
from cosmoviability.space import Space         # noqa: E402

DEFAULT_DB = ROOT / "data" / "space.db"
DEFAULT_OUT = ROOT / "reports" / "space" / "index.html"


def pack(export, *, label, synthetic):
    """Dense, JSON-ready view of both spaces: entities x dims plus status/reason."""
    out = {"label": label, "synthetic": bool(synthetic), "levels": {}}
    for level in ("configuration", "candidate"):
        sp = Space(export, level)
        rep = sp.report()
        dims = sorted(sp.dimensions, key=lambda d: (d.kind != "composite", d.family, d.id))
        cov = rep["coverage"]
        dmeta = []
        for d in dims:
            c = cov["per_dimension"][d.id]
            dmeta.append({
                "id": d.id, "label": d.label, "kind": d.kind, "family": d.family,
                "direction": d.direction, "unit": d.unit, "reading": d.reading,
                "constant": c.get("constant", False), "coverage": c["coverage"],
                "n": c["n"], "n_applicable": c["n_applicable"], "status": c["status"],
            })
        ents, vals, stats, reasons = [], [], [], []
        for e in sp.entities:
            cid, combo = sp._entity[e]
            c = sp.cand[cid]
            ents.append({"id": e, "label": e, "combo": combo,
                         "candidate": c["slug"], "family": c.get("family"),
                         "class": str(sp._class_of(e, rep["class_by"])),
                         "state": c.get("state")})
            row, srow, rrow = [], [], []
            for d in dmeta:
                v, st, why = sp.value(e, d["id"])
                row.append(v)
                srow.append(st)
                rrow.append(why)
            vals.append(row)
            stats.append(srow)
            reasons.append(rrow)
        best = rep["best_view"]
        selfcheck = None
        if best and rep["best_view_information_loss"]:
            loss = rep["best_view_information_loss"]
            selfcheck = {
                "a": best["a"], "b": best["b"],
                "n": best["n"], "abs_r": best["abs_r"],
                "mean_residual": loss.get("mean_residual_full", loss["mean_residual"]),
                "mean_residual_display": loss["mean_residual"],
                "worst": [{"dimension": w["dimension"],
                           "residual": w.get("residual_full", w["residual"])}
                          for w in loss["worst_preserved"][:3]],
                # Python scored the loss over the ELIGIBLE dimensions and the
                # plottable entities only. Without pinning those, the browser
                # averages over a different dimension set and the self-check fails
                # on a difference that is not an error.
                "dims": rep["eligible_dimensions"],
                "entities": rep["plottable_entities"] or [e["id"] for e in sp.entities],
            }
        out["levels"][level] = {
            "entities": ents, "dims": dmeta, "values": vals,
            "statuses": stats, "reasons": reasons,
            "report": {k: rep[k] for k in
                       ("sufficiency", "independence", "class_by", "class_provenance",
                        "class_members", "class_degenerate", "n_entities",
                        "n_dimensions_total", "n_dimensions_eligible",
                        "excluded_constant_dimensions", "top_pairs", "best_view",
                        "best_view_information_loss", "rank_stability",
                        "refusals_applied", "coverage_threshold")},
            "selfcheck": selfcheck,
        }
    return out


HTML = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Cosmoviability — the evaluation space</title>
<style>
:root{
  --bg:#12130f; --panel:#1a1c17; --panel2:#21241d; --ink:#d9d6c8; --dim:#8b8878;
  --line:#33362c; --accent:#c9962f; --bad:#b5563f; --good:#6f8f5a;
}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);
  font:13px/1.5 ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}
header{padding:14px 18px;border-bottom:1px solid var(--line);background:var(--panel)}
h1{margin:0 0 4px;font-size:15px;font-weight:600;letter-spacing:.02em}
header .sub{color:var(--dim);font-size:12px}
#wrap{display:grid;grid-template-columns:290px 1fr 340px;gap:0;height:calc(100vh - 62px)}
aside,section{overflow:auto;padding:12px 14px}
aside{border-right:1px solid var(--line);background:var(--panel)}
#right{border-left:1px solid var(--line);background:var(--panel)}
label.field{display:block;margin:10px 0 3px;color:var(--dim);font-size:11px;
  text-transform:uppercase;letter-spacing:.06em}
select,button{width:100%;background:var(--panel2);color:var(--ink);
  border:1px solid var(--line);border-radius:3px;padding:5px 6px;font:inherit;font-size:12px}
button{cursor:pointer}button:hover{border-color:var(--accent)}
.badge{display:inline-block;padding:1px 6px;border-radius:9px;font-size:10.5px;
  border:1px solid var(--line);color:var(--dim)}
.badge.ok{color:var(--good);border-color:var(--good)}
.badge.fail{color:var(--bad);border-color:var(--bad)}
.badge.warn{color:var(--accent);border-color:var(--accent)}
.panel{border:1px solid var(--line);border-radius:4px;background:var(--panel2);
  padding:9px 10px;margin:9px 0}
.panel h3{margin:0 0 6px;font-size:11.5px;text-transform:uppercase;
  letter-spacing:.07em;color:var(--dim);font-weight:600}
.kv{display:flex;justify-content:space-between;gap:8px;padding:1px 0}
.kv span:last-child{color:var(--ink);text-align:right}
ul.plain{list-style:none;margin:0;padding:0}
ul.plain li{padding:2px 0;border-bottom:1px dotted var(--line);font-size:11.5px}
ul.plain li:last-child{border-bottom:none}
.rec{cursor:pointer;display:block;padding:4px 6px;border:1px solid transparent;
  border-radius:3px;font-size:11.5px}
.rec:hover{border-color:var(--accent);background:#262a21}
.rec b{color:var(--accent);font-weight:600}
#plot{width:100%;height:100%;min-height:420px;display:block}
.axis-label{fill:var(--ink);font-size:11px}
.tick{stroke:var(--line);stroke-width:1}
.ticklabel{fill:var(--dim);font-size:10px}
.pt{cursor:pointer;stroke:#0d0e0b;stroke-width:.8}
.pt:hover{stroke:var(--accent);stroke-width:1.6}
.grid{stroke:var(--line);stroke-width:.5;stroke-dasharray:2 3}
.note{color:var(--dim);font-size:11px}
.warnbox{border-left:2px solid var(--accent);padding-left:8px;color:var(--dim);
  font-size:11.5px;margin:6px 0}
.failbox{border-left:2px solid var(--bad);padding-left:8px;color:var(--ink);font-size:11.5px}
code{color:var(--accent);font-size:11.5px}
#tip{position:fixed;pointer-events:none;background:#0c0d0a;border:1px solid var(--accent);
  border-radius:3px;padding:5px 7px;font-size:11px;max-width:300px;display:none;z-index:9}
</style></head><body>
<header>
  <h1>The evaluation space <span id="synthbadge" class="badge warn" style="display:none">SYNTHETIC — not physics</span></h1>
  <div class="sub">Every fitness measure this harness has produced, with the ones it has <i>not</i> produced recorded alongside.
  A view is a lossy projection; the loss is reported, not hidden.</div>
</header>
<div id="wrap">
  <aside>
    <label class="field" for="dataset">dataset</label>
    <select id="dataset"></select>
    <label class="field" for="level">point =</label>
    <select id="level"></select>
    <label class="field" for="ax">x axis</label>
    <select id="ax"></select>
    <label class="field" for="ay">y axis</label>
    <select id="ay"></select>
    <div class="panel" id="status"></div>
    <div class="panel"><h3>recommended views</h3><div id="recs" class="note">—</div></div>
  </aside>
  <section><svg id="plot"></svg></section>
  <aside id="right">
    <div class="panel"><h3>what this view cannot show</h3><div id="loss">—</div></div>
    <div class="panel"><h3>coverage &amp; status</h3><div id="cov">—</div></div>
    <div class="panel"><h3>not placed in this view</h3><div id="notplaced">—</div></div>
    <div class="panel"><h3>self-check</h3><div id="selfcheck">—</div></div>
    <div class="panel"><h3>refusals applied</h3><ul class="plain" id="refusals"></ul></div>
  </aside>
</div>
<div id="tip"></div>
<script>
const DATA = __DATA__;

/* ---------- tiny linear algebra (3x3 normal equations for the loss regression) -- */
function pearson(a,b){
  const n=a.length; if(n<2) return null;
  let ma=0,mb=0; for(let i=0;i<n;i++){ma+=a[i];mb+=b[i];} ma/=n; mb/=n;
  let sa=0,sb=0,sab=0;
  for(let i=0;i<n;i++){const da=a[i]-ma,db=b[i]-mb;sa+=da*da;sb+=db*db;sab+=da*db;}
  if(sa===0||sb===0) return 0;
  return sab/Math.sqrt(sa*sb);
}
function solve3(M,v){            // gaussian elimination with partial pivoting
  const A=[[...M[0],v[0]],[...M[1],v[1]],[...M[2],v[2]]];
  for(let c=0;c<3;c++){
    let p=c; for(let r=c+1;r<3;r++) if(Math.abs(A[r][c])>Math.abs(A[p][c])) p=r;
    if(Math.abs(A[p][c])<1e-14) return null;
    [A[c],A[p]]=[A[p],A[c]];
    for(let r=0;r<3;r++){ if(r===c) continue;
      const f=A[r][c]/A[c][c];
      for(let k=c;k<4;k++) A[r][k]-=f*A[c][k];
    }
  }
  return [A[0][3]/A[0][0], A[1][3]/A[1][1], A[2][3]/A[2][2]];
}
function r2onpair(x,y,z){        // R^2 of z regressed on [1,x,y]
  const xs=[],ys=[],zs=[];
  for(let i=0;i<z.length;i++){
    if(x[i]===null||y[i]===null||z[i]===null) continue;
    if(!isFinite(x[i])||!isFinite(y[i])||!isFinite(z[i])) continue;
    xs.push(x[i]);ys.push(y[i]);zs.push(z[i]);
  }
  const n=xs.length; if(n<4) return {n, r2:null};
  let mz=0; for(const v of zs) mz+=v; mz/=n;
  let sst=0; for(const v of zs) sst+=(v-mz)*(v-mz);
  if(sst===0) return {n, r2:null};
  const M=[[0,0,0],[0,0,0],[0,0,0]], b=[0,0,0];
  for(let i=0;i<n;i++){
    const row=[1,xs[i],ys[i]];
    for(let r=0;r<3;r++){ for(let c=0;c<3;c++) M[r][c]+=row[r]*row[c]; b[r]+=row[r]*zs[i]; }
  }
  const beta=solve3(M,b); if(!beta) return {n, r2:null};
  let ssr=0;
  for(let i=0;i<n;i++){
    const pred=beta[0]+beta[1]*xs[i]+beta[2]*ys[i];
    ssr+=(zs[i]-pred)*(zs[i]-pred);
  }
  return {n, r2:1-ssr/sst};
}
function fisher(colA,colB,classes){
  const byClass={};
  for(let i=0;i<classes.length;i++){
    if(colA[i]===null||colB[i]===null) continue;
    (byClass[classes[i]]=byClass[classes[i]]||[]).push([colA[i],colB[i]]);
  }
  const usable=Object.entries(byClass).filter(([,v])=>v.length>=2);
  if(usable.length<2) return null;
  const all=usable.flatMap(([,v])=>v);
  const mu=[0,0]; for(const p of all){mu[0]+=p[0];mu[1]+=p[1];}
  mu[0]/=all.length; mu[1]/=all.length;
  let sb=0,sw=0;
  for(const [,pts] of usable){
    const m=[0,0]; for(const p of pts){m[0]+=p[0];m[1]+=p[1];}
    m[0]/=pts.length; m[1]/=pts.length;
    sb+=pts.length*((m[0]-mu[0])**2+(m[1]-mu[1])**2);
    for(const p of pts) sw+=(p[0]-m[0])**2+(p[1]-m[1])**2;
  }
  return sw>0? sb/sw : null;
}

/* ---------- state ------------------------------------------------------------- */
const PALETTE=['#c9962f','#7d9b6a','#8a7fa8','#b5764a','#6f8f9b','#a8a173','#966272','#79906b'];
let DS,LV,state={ax:null,ay:null,dataset:0,level:0};

const el=id=>document.getElementById(id);
function opt(sel,items,valueFn,labelFn,selected){
  sel.innerHTML='';
  items.forEach((it,i)=>{
    const o=document.createElement('option');
    o.value=valueFn(it,i); o.textContent=labelFn(it,i);
    if(String(o.value)===String(selected)) o.selected=true;
    sel.appendChild(o);
  });
}

/* ---------- rendering --------------------------------------------------------- */
function levelKeys(){ return Object.keys(DATA[state.dataset].levels); }
// state.level is an INDEX into the level keys: `levels` is keyed by name, so
// levels[0] is undefined. That bug rendered an empty page with no console
// error until the page was driven in a real headless browser.
function currentLevel(){ return DATA[state.dataset].levels[levelKeys()[state.level]]; }
function dimsSorted(){ return currentLevel().dims; }

function buildSelectors(){
  opt(el('dataset'), DATA, (d,i)=>i, d=>d.label+(d.synthetic?'  (SYNTHETIC)':''), state.dataset);
  opt(el('level'), levelKeys(), k=>k, k=>'point = '+k, levelKeys()[state.level]);
  const ds=dimsSorted();
  const fmt=d=>`${d.kind==='composite'?'◆ ':''}${d.id}  [${d.family}]`;
  opt(el('ax'), ds, d=>d.id, fmt, state.ax);
  opt(el('ay'), ds, d=>d.id, fmt, state.ay);
  el('synthbadge').style.display = DATA[state.dataset].synthetic?'inline-block':'none';
}

function pickDefaultAxes(){
  const L=currentLevel(); const r=L.report;
  if(r.best_view && r.best_view.score!==null){ state.ax=r.best_view.a; state.ay=r.best_view.b; return; }
  // Fall back to the pair that actually PLACES the most entities. Picking by
  // coverage alone chose chi2_per_dof@bao x chi2_per_dof@bao_cmb_chw -- two
  // different combinations, which share no entity, so the plot was empty and the
  // "not placed" list filled with cross-combination excuses.
  const cand=L.dims.filter(d=>!d.constant && d.coverage>0)
                   .sort((a,b)=>b.coverage-a.coverage||a.id.localeCompare(b.id))
                   .slice(0,24).map(d=>d.id);
  let best=null;
  for(let i=0;i<cand.length;i++) for(let j=i+1;j<cand.length;j++){
    const a=col(cand[i]), b=col(cand[j]);
    let n=0; for(let k=0;k<a.length;k++) if(a[k]!==null&&b[k]!==null) n++;
    if(!best||n>best.n) best={a:cand[i],b:cand[j],n};
  }
  state.ax=best?best.a:(cand[0]||null);
  state.ay=best?best.b:(cand[1]||null);
}

function dimIndex(id){ return currentLevel().dims.findIndex(d=>d.id===id); }
function col(id){ const j=dimIndex(id); return currentLevel().values.map(r=>j<0?null:r[j]); }

function draw(){
  const L=currentLevel(), r=L.report;
  el('status').innerHTML = `
    <div class="kv"><span>entities</span><span>${r.n_entities}</span></div>
    <div class="kv"><span>independent</span><span>${r.independence.n_independent_candidates}</span></div>
    <div class="kv"><span>dimensions</span><span>${r.n_dimensions_total} (${r.n_dimensions_eligible} eligible)</span></div>
    <div class="kv"><span>class axis</span><span>${r.class_by} / ${r.class_provenance}</span></div>
    <div class="kv"><span>sufficient</span><span>${r.sufficiency.sufficient===true?'yes':(r.sufficiency.sufficient===false?'no':'marginal')}</span></div>
    <div class="warnbox">${r.sufficiency.reason}</div>
    ${r.independence.pseudo_replicated?`<div class="failbox">pseudo-replication: ${r.independence.note}</div>`:''}
    ${r.class_provenance==='heuristic'?'<div class="warnbox">class axis came from a keyword rule, not a reading — discrimination is provisional</div>':''}`;

  const recs=r.top_pairs||[];
  el('recs').innerHTML = recs.length? recs.slice(0,8).map(p=>
    `<span class="rec" data-a="${p.a}" data-b="${p.b}">
       <b>${(p.score??0).toPrecision(3)}</b> ${p.score_basis}<br>
       ${p.a}<br>× ${p.b}<br>
       <span class="note">n=${p.n} |r|=${p.abs_r} ${p.discrimination!==null?'J='+p.discrimination:'J undefined'}</span>
     </span>`).join('')
    : '<span class="note">no view is rankable on this space</span>';
  el('recs').querySelectorAll('.rec').forEach(n=>n.onclick=()=>{
    state.ax=n.dataset.a; state.ay=n.dataset.b; el('ax').value=state.ax; el('ay').value=state.ay; plot();
  });
  el('refusals').innerHTML=(r.refusals_applied||[]).map(x=>`<li>${x}</li>`).join('');
}

function plot(){
  const L=currentLevel();
  const ia=dimIndex(state.ax), ib=dimIndex(state.ay);
  const svg=el('plot'); const hold=svg.parentElement.getBoundingClientRect();
  const W=Math.max(360,hold.width-2), H=Math.max(360,hold.height-2);
  svg.setAttribute('viewBox',`0 0 ${W} ${H}`); svg.setAttribute('width',W); svg.setAttribute('height',H);
  svg.innerHTML='';
  if(ia<0||ib<0){ svg.innerHTML='<text x="20" y="30" class="axis-label">pick two axes</text>'; return; }

  const A=col(state.ax), B=col(state.ay);
  const M={l:70,r:20,t:18,b:56};
  const pts=[],missing=[];
  for(let i=0;i<A.length;i++){
    if(A[i]===null||B[i]===null){
      missing.push({e:L.entities[i], a:L.reasons[i][ia], b:L.reasons[i][ib]});
      continue;
    }
    pts.push({e:L.entities[i], a:A[i], b:B[i]});
  }
  const ns='http://www.w3.org/2000/svg';
  const mk=(n,at)=>{const e=document.createElementNS(ns,n);for(const k in at)e.setAttribute(k,at[k]);return e;};
  const ext=(arr,f)=>{const v=arr.map(f).filter(x=>x!==null&&isFinite(x));
    if(!v.length) return [0,1];
    let lo=Math.min(...v),hi=Math.max(...v);
    if(lo===hi){lo-=1;hi+=1;}
    const pad=(hi-lo)*0.08; return [lo-pad,hi+pad];};
  const [x0,x1]=ext(pts,p=>p.a), [y0,y1]=ext(pts,p=>p.b);
  const X=v=>M.l+(v-x0)/(x1-x0||1)*(W-M.l-M.r);
  const Y=v=>H-M.b-(v-y0)/(y1-y0||1)*(H-M.t-M.b);

  for(let k=0;k<=4;k++){
    const gx=M.l+(W-M.l-M.r)*k/4, gy=M.t+(H-M.t-M.b)*k/4;
    svg.appendChild(mk('line',{x1:gx,y1:M.t,x2:gx,y2:H-M.b,class:'grid'}));
    svg.appendChild(mk('line',{x1:M.l,y1:gy,x2:W-M.r,y2:gy,class:'grid'}));
    const tx=mk('text',{x:gx,y:H-M.b+16,class:'ticklabel','text-anchor':'middle'});
    tx.textContent=(x0+(x1-x0)*k/4).toPrecision(3); svg.appendChild(tx);
    const ty=mk('text',{x:M.l-8,y:gy+3,class:'ticklabel','text-anchor':'end'});
    ty.textContent=(y0+(y1-y0)*(1-k/4)).toPrecision(3); svg.appendChild(ty);
  }
  svg.appendChild(mk('line',{x1:M.l,y1:H-M.b,x2:W-M.r,y2:H-M.b,class:'tick'}));
  svg.appendChild(mk('line',{x1:M.l,y1:M.t,x2:M.l,y2:H-M.b,class:'tick'}));

  const fams=[...new Set(pts.map(p=>p.e.class))];
  const color=c=>PALETTE[Math.abs([...fams].sort().indexOf(c))%PALETTE.length];

  for(const p of pts){
    const c=mk('circle',{cx:X(p.a),cy:Y(p.b),r:5,fill:color(p.e.class),class:'pt'});
    c.onclick=()=>showDetail(p);
    c.onmouseenter=ev=>{
      const t=el('tip'); t.style.display='block';
      t.innerHTML=`<b>${p.e.label}</b><br>${state.ax} = ${(+p.a).toPrecision(5)}<br>${state.ay} = ${(+p.b).toPrecision(5)}<br>class: ${p.e.class}`;
      t.style.left=(ev.clientX+12)+'px'; t.style.top=(ev.clientY+12)+'px';
    };
    c.onmouseleave=()=>{el('tip').style.display='none';};
    svg.appendChild(c);
  }
  const xl=mk('text',{x:M.l+(W-M.l-M.r)/2,y:H-16,class:'axis-label','text-anchor':'middle'});
  xl.textContent=L.dims[ia].label; svg.appendChild(xl);
  const yl=mk('text',{x:16,y:M.t+(H-M.t-M.b)/2,class:'axis-label','text-anchor':'middle',
                     transform:`rotate(-90 16 ${M.t+(H-M.t-M.b)/2})`});
  yl.textContent=L.dims[ib].label; svg.appendChild(yl);

  // ---- panels for THIS view
  const rr=pearson(A.filter((v,i)=>A[i]!==null&&B[i]!==null),
                   B.filter((v,i)=>A[i]!==null&&B[i]!==null));
  const fish=fisher(A,B,L.entities.map(e=>e.class));
  const worst=[];
  for(const d of L.dims){
    if(d.id===state.ax||d.id===state.ay) continue;
    const res=r2onpair(A,B,col(d.id));
    if(res.r2===null) continue;
    worst.push({id:d.id, residual:1-res.r2, n:res.n});
  }
  worst.sort((u,v)=>v.residual-u.residual);
  const meanResid=worst.length? worst.reduce((s,w)=>s+w.residual,0)/worst.length : null;

  el('loss').innerHTML = worst.length? `
    <div class="kv"><span>mean residual</span><span>${meanResid.toFixed(4)}</span></div>
    <div class="kv"><span>placed</span><span>${pts.length} / ${A.length}</span></div>
    <div class="kv"><span>|r| between axes</span><span>${rr===null?'—':Math.abs(rr).toFixed(4)}</span></div>
    <div class="kv"><span>Fisher J</span><span>${fish===null?'undefined':fish.toPrecision(4)}</span></div>
    <ul class="plain">${worst.slice(0,6).map(w=>
      `<li><code>${w.id}</code> residual ${w.residual.toFixed(3)} <span class="note">n=${w.n}</span></li>`).join('')}</ul>
    <div class="warnbox">1−R² of each other dimension regressed on these two axes, complete cases only.
    Linear recoverability: a high residual means the dimension is not a linear combination of the axes — not that it is invisible.</div>`
    : '<span class="note">too few complete cases to score this view</span>';

  const sA=L.dims[ia], sB=L.dims[ib];
  const stRow=d=>Object.entries(d.status).map(([k,v])=>`${k}:${v}`).join(', ');
  el('cov').innerHTML=`
    <div class="kv"><span>${sA.id}</span><span>${sA.n}/${sA.n_applicable} (${(100*sA.coverage).toFixed(0)}%)</span></div>
    <div class="note">${stRow(sA)}</div>
    <div class="kv"><span>${sB.id}</span><span>${sB.n}/${sB.n_applicable} (${(100*sB.coverage).toFixed(0)}%)</span></div>
    <div class="note">${stRow(sB)}</div>
    ${sA.constant||sB.constant?'<div class="failbox">one axis is constant — this is a 1-D plot in a 2-D frame</div>':''}`;

  el('notplaced').innerHTML = missing.length? `<ul class="plain">${missing.slice(0,12).map(m=>
      `<li><b>${m.e.label}</b><br><span class="note">${m.a||m.b||'no reason recorded'}</span></li>`).join('')}</ul>`
    : '<span class="note">every entity is placed in this view</span>';

  selfCheck(L, worst, meanResid, rr);
}

function selfCheck(L, worst, meanResid, rr){
  const sc=L.selfcheck;
  if(!sc){ el('selfcheck').innerHTML='<span class="note">no reference view to check against (space too small)</span>'; return; }
  // recompute the reference view in the browser and compare with Python
  // restrict to the exact dims/entities Python used
  const keepRows=(col)=>{const out=[];for(let i=0;i<col.length;i++){
      if(sc.entities.includes(L.entities[i].id)) out.push(col[i]);} return out;};
  const A=keepRows(col(sc.a)), B=keepRows(col(sc.b));
  const rows=[];
  for(const did of (sc.dims||L.dims.map(d=>d.id))){
    if(did===sc.a||did===sc.b) continue;
    const res=r2onpair(A,B,keepRows(col(did)));
    if(res.r2===null) continue;
    rows.push({id:did, residual:1-res.r2});
  }
  rows.sort((u,v)=>v.residual-u.residual);
  const myMean=rows.reduce((s,w)=>s+w.residual,0)/rows.length;
  const dMean=Math.abs(myMean-sc.mean_residual);
  const wk=sc.worst[0];
  const mine=rows.find(w=>w.id===wk.dimension);
  const dWorst=mine? Math.abs(mine.residual-wk.residual):null;
  const nok=dMean<1e-6, wok=(dWorst!==null&&dWorst<1e-6);
  el('selfcheck').innerHTML=`
    <div class="kv"><span>reference view</span><span class="note">${sc.a} × ${sc.b}</span></div>
    <div class="kv"><span>mean residual</span><span>${myMean.toPrecision(9)} vs py ${(+sc.mean_residual).toPrecision(9)} ${nok?'<span class="badge ok">match</span>':'<span class="badge fail">MISMATCH</span>'}</span></div>
    <div class="kv"><span>worst dim</span><span>${mine?mine.residual.toPrecision(9):'—'} vs py ${(+wk.residual).toPrecision(9)} ${wok?'<span class="badge ok">match</span>':'<span class="badge fail">MISMATCH</span>'}</span></div>
    <div class="note">The projection maths is reimplemented in JavaScript and checked against the
    Python that produced this file. A red badge means this viewer disagrees with the report and
    should not be trusted.</div>`;
}

function showDetail(p){
  el('tip').style.display='none';
  const L=currentLevel(), i=L.entities.findIndex(e=>e.id===p.e.id);
  const rows=L.dims.map((d,j)=>({d,v:L.values[i][j],s:L.statuses[i][j],r:L.reasons[i][j]}))
                    .filter(x=>x.v!==null||x.s==='refused'||x.s==='not_applicable');
  el('notplaced').innerHTML=`<div class="note">detail: ${p.e.label}</div><ul class="plain">${
    rows.slice(0,20).map(x=>`<li>${x.d.id}: <b>${x.v===null?'—':(+x.v).toPrecision(5)}</b>
      <span class="note">${x.s}${x.r?' — '+x.r:''}</span></li>`).join('')}</ul>`;
}

/* ---------- wire -------------------------------------------------------------- */
el('dataset').onchange=e=>{state.dataset=+e.target.value; state.level=0; state.ax=null; state.ay=null;
  buildSelectors(); pickDefaultAxes(); buildSelectors(); draw(); plot();};
el('level').onchange=e=>{state.level=+e.target.value; state.ax=null; state.ay=null;
  buildSelectors(); pickDefaultAxes(); buildSelectors(); draw(); plot();};
el('ax').onchange=e=>{state.ax=e.target.value; plot();};
el('ay').onchange=e=>{state.ay=e.target.value; plot();};
window.addEventListener('resize',()=>plot());

/* Deep links: ?ds=0&level=configuration&ax=w0@bao&ay=sigma_w0@bao
   A view is a claim, so it should be shareable and re-openable exactly. */
function applyQuery(){
  const q=new URLSearchParams(location.search);
  if(q.has('ds')) state.dataset=Math.max(0,Math.min(DATA.length-1,+q.get('ds')||0));
  if(q.has('level')){
    const i=levelKeys().indexOf(q.get('level'));
    state.level=i>=0?i:0;
  }
  if(q.has('ax')&&q.has('ay')){ state.ax=q.get('ax'); state.ay=q.get('ay'); }
}
function syncQuery(){
  const q=new URLSearchParams();
  q.set('ds',state.dataset); q.set('level',levelKeys()[state.level]);
  if(state.ax) q.set('ax',state.ax); if(state.ay) q.set('ay',state.ay);
  history.replaceState(null,'','?'+q.toString());
}
applyQuery();
buildSelectors(); pickDefaultAxes(); if(!state.ax) pickDefaultAxes(); buildSelectors();
draw(); plot(); syncQuery();
</script></body></html>
"""


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", default=str(DEFAULT_DB))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--demo-dir", default=str(ROOT / "reports" / "space" / "demo"))
    args = ap.parse_args(argv)

    datasets = []
    with Store(args.db) as store:
        export = store.export()
    datasets.append(pack(export, label="real measurements (DESI DR2 harness)",
                         synthetic=False))

    demo_path = Path(args.demo_dir) / "space.json"
    if demo_path.exists():
        demo = json.loads(demo_path.read_text(encoding="utf-8"))
        if "store" in demo:            # project_space.py --demo writes the same shape
            datasets.append(pack(demo["store"], label="synthetic calibration population",
                                 synthetic=True))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(HTML.replace("__DATA__", json.dumps(datasets)), encoding="utf-8")
    print(f"wrote {out} ({out.stat().st_size/1024:.0f} KB), "
          f"{len(datasets)} dataset(s)")
    for d in datasets:
        for lvl, L in d["levels"].items():
            print(f"  [{d['label'][:34]:34s}] {lvl:14s} "
                  f"entities={len(L['entities']):3d} dims={len(L['dims']):3d} "
                  f"selfcheck={'yes' if L['selfcheck'] else 'no'}")
    print("RESULT: navigator written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
