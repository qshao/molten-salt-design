"""Recreate the portable observation browser from numerical outputs."""

import json
from pathlib import Path
from collections import defaultdict
from math import isfinite
from plot36 import DATA, label
from ladder35 import read

KEYS = [
    "V12",
    "JV12",
    "JV1",
    "V1",
    "C1",
    "A3",
    "SP",
    "35",
    "S",
    "C3",
    "Cinf",
    "JC1",
    "SC1",
    "SV1",
    "SV12",
    "DC1",
    "DV1",
    "DV12",
]


def pack():
    curves = defaultdict(dict)
    for r in read("topology_grid"):
        if r["law"] not in ("C1", "SP"):
            continue
        y = curves[label(r["s"], r["a"])].setdefault(r["law"], [])
        assert abs(len(y) / 1000 - float(r["x"])) < 1e-9
        y.append(round(float(r["T"]), 4))
    assert len(curves) == 20 and all(
        len(q["C1"]) == len(q["SP"]) == 1001 for q in curves.values()
    )
    floors = {
        r["id"]: float(r["floor"]) for r in read("hull_points") if r["choices"] == "18"
    }
    rows = []
    assert set(KEYS) == set(DATA)
    for i, p in DATA["V12"].items():
        w = float(p["width"])
        scores = {}
        for key in KEYS:
            r = DATA[key][i]
            e = float(r["error"])
            assert abs(float(p["T"]) + e - float(r["predicted"])) < 1.0e-6
            assert abs(e) + 1.0e-5 >= floors[i]
            scores[key] = [e, r["phase"]]
        rows.append(
            dict(
                id=int(i),
                name=label(p["s"], p["a"]),
                a=p["a"],
                x=list(map(float, p["x"].split("/"))),
                tag=p["tag"],
                ref=p["source"],
                t=float(p["T"]),
                w=w if isfinite(w) else None,
                model=scores,
                bound=floors[i],
            )
        )
    assert len(rows) == 391
    return dict(rows=rows, curves=curves, keys=KEYS)


DOC = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Molten halides • Temperature evidence</title>
<style>
*{box-sizing:border-box}body{font:15px/1.5 system-ui,sans-serif;margin:0;color:#173649;background:#f3f6f6}main{max-width:1240px;padding:22px 26px 40px;margin:auto}header{padding:24px 0;color:white;background:#143448}header>div{max-width:1240px;margin:auto;padding:0 26px}
h1{font-size:clamp(25px,3vw,35px);margin:5px 0;letter-spacing:-.8px;line-height:1.15}h2{font-size:19px;margin:0 0 6px;letter-spacing:-.25px}p{margin:6px 0 10px}header p{color:#dbe9ea;font-size:15px;margin-bottom:0}.kicker{font-size:11px;text-transform:uppercase;letter-spacing:2px;font-weight:750;color:#93e0cc}
section,.card{background:white;border:1px solid #d6e1e3;border-radius:10px;padding:15px 18px}
select,button,input{font:inherit;color:#143448;background:white;border:1px solid #afc6ca;border-radius:6px;padding:9px 11px;max-width:100%;cursor:pointer}button{font-weight:600}button:hover,select:hover{background:#e9f4f2}button:focus-visible,select:focus-visible,summary:focus-visible{outline:3px solid #e59242}label{display:flex;flex-direction:column;gap:5px;font-weight:650;font-size:12px}label select{font-size:14px;font-weight:480;min-height:41px}
.filters{display:grid;grid-template-columns:1.1fr 1.05fr 1.45fr 1.2fr auto;gap:12px;align-items:end}.filters button{height:41px;font-size:14px}
.metrics{display:grid;grid-template-columns:repeat(5,1fr);gap:11px;margin:15px 0}.card{display:flex;flex-direction:column;gap:3px;padding:12px 16px}.card strong{font-size:clamp(21px,2.2vw,30px);line-height:1.3;font-variant-numeric:tabular-nums}.card span,.sub{font-size:13px;color:#486573}.card:first-child strong,.good{color:#007568}.card:nth-child(4) strong,.bad{color:#a84414}
.flex{display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap}
.chart{margin:12px 0}.chart svg{display:block;width:100%;height:auto;max-height:310px}.chart p{margin-bottom:0}
#table{max-height:490px;overflow:auto;margin:12px -8px 0}table{font-size:13px;border-collapse:separate;border-spacing:0;width:100%;white-space:nowrap;text-align:right;font-variant-numeric:tabular-nums}th{background:#ebf2f4;position:sticky;top:0;font-weight:650;z-index:1}th,td{padding:8px;border-bottom:1px solid #e0e8ea}td:nth-child(2),th:nth-child(2),th:nth-child(3),td:nth-child(3){text-align:left}td:nth-child(8){font-weight:700}td small{display:block;color:#496471}tbody tr:hover{background:#f4f9f9}.grid{display:grid;grid-template-columns:1fr 1fr;gap:14px;margin-top:14px}details summary{cursor:pointer;font-weight:650}details p{font-size:14px}#tools{display:flex;gap:9px;flex-wrap:wrap;font-size:13px}.control{padding:5px 10px;font-size:13px}.chart text{font-family:inherit}button.pick{color:#00685f;padding:0;background:none;border:0;text-decoration:underline;text-underline-offset:3px;text-decoration-color:#b5d5cd}
@media(max-width:850px){.filters,.metrics{grid-template-columns:repeat(2,minmax(0,1fr))}.grid{grid-template-columns:1fr}.metrics .card:first-child{grid-column:span 2}main{padding:12px}section{padding:12px}.filters button{grid-column:span 2}.chart svg{min-width:640px}#picture{overflow:auto}}
</style></head>
<body><header><div><div class="kicker">Study 36 &nbsp; / &nbsp; Molten halides</div><h1>Which readings miss the 10 K target?</h1>
<p>Explore 391 temperatures across 34 systems. Select a binary to see its liquidus curves.</p></div></header>
<main>
<section class="filters" aria-label="Choose a comparison">
<label>Model<select id="law"></select></label>
<label>Scope<select id="scope"><option value="all">All readings</option><option value="F">Fluorides</option><option value="Cl">Chlorides</option><option value="2">Two cations</option><option value="3">Three cations</option><option value="4">Four cations</option><option value="width">Widths available</option><option value="floor">Fixed blends excluded</option></select></label>
<label>Salt system<select id="system"></select></label>
<label>Table rows<select id="filter"><option value="all">All residuals</option><option value="miss">Misses ≥10 K</option><option value="pass">Passes &lt;10 K</option><option value="tail">Large misses ≥40 K</option><option value="width">Outside width</option></select></label>
<button id="reset">Reset</button>
</section>
<div class="metrics" id="metrics" aria-live="polite"></div>
<section class="chart"><h2 id="heading"></h2><div id="picture"></div><p class="sub" id="explain"></p></section>
<section><div class="flex"><div><h2 id="tableTitle"></h2><div class="sub">Residual = calculated − observed. Select a salt name to focus on its system.</div></div>
<div id="tools"><select id="order" aria-label="Order table"><option value="abs">Largest absolute error</option><option value="id">Source ID</option><option value="x">First mole fraction</option><option value="t">Observed temperature</option><option value="floor">Fixed blend lower bound</option></select><button id="download">Save rows as CSV</button></div></div>
<div id="table"><table><thead><tr><th>ID</th><th>Salt system</th><th>Fractions in order</th><th>Source</th><th>Observed K</th><th>± K</th><th>Calculated K</th><th>Error K</th><th>First solid</th><th>Bound K</th></tr></thead><tbody id="body"></tbody></table></div>
<p class="sub">Table filters leave the scope totals unchanged. Passes use unrounded values. A dash indicates no reported width.</p></section>
<div class="grid"><section><details open><summary>What do the columns mean?</summary>
<p>RMS weights each reading equally. Equal-system RMS averages the mean square for each chemistry before taking the square root. Observations include diagram markers, reported contacts, and heating and cooling events. Many share sources.</p>
<p>First solid uses L, N, K, R and C for Li, Na, K, Rb and Cs. LN, NK, KC and codes with a plus indicate solid solutions. LC and LR denote compounds. Source codes follow the study ledger.</p>
<p>The bound is a lower limit on absolute error for any nonnegative, composition-independent average of the 18 Gibbs energies under normal freezing and the same solids. A zero means the test is inconclusive. The 10 K threshold applies to the raw residual.</p></details></section>
<section><details open><summary>Which formulas should I compare?</summary>
<p>V12 is the development reference. JV12 gives the lowest nominal point RMS and JV1 the smallest maximum in the shortlist. SP extends the historical binary assessment. Study 35 uses the earlier liquid with the same solids.</p>
<p>C1, C3 and C∞ describe local strain. S is their smooth parent. A3 adds chemical association. V1 and V12 add overlapping sites. J, S and D prefixes indicate competing neighbor entropy corrections.</p>
<p>All results are retrospective. For experimental provenance and event assignments, see the source ledger and pages 2, 4 and 14 of the report.</p></details></section></div>
</main>
<script>
"use strict";
const data=__PAYLOAD__;
const by=id=>document.getElementById(id),opts=(p,arr)=>p.replaceChildren(...arr.map(v=>new Option(v[1],v[0])));
const names={"35":"Study 35","SP":"SP assessment","V12":"V12 · reference","Cinf":"C∞","JV1":"JV1 · lowest peak","JV12":"JV12 · lowest RMS"};
opts(by("law"),data.keys.map(k=>[k,names[k]||k]));
const num=(x,d=2)=>x.toFixed(d), signed=x=>(x>0?"+":"")+num(x), e=r=>r.model[by("law").value][0], pass=r=>Math.abs(e(r))<10, abs=r=>Math.abs(e(r));
const rms=xs=>Math.sqrt(xs.reduce((s,x)=>s+x*x,0)/xs.length),inside=r=>r.w!==null&&abs(r)<=r.w;
const tags={both:"Section",S5:"Section S5",curve:"Series",anchor:"Contact",rb_other:"Rb contact",triple:"Ternary",quad:"Quaternary",INL:"Intercept",kang_heat:"Heating",kang_cool:"Cooling"};
function subset(){
 const s=by("scope").value;
 return data.rows.filter(r=>s==="all"||r.a===s||String(r.x.length)===s||(s==="width"&&r.w!==null)||(s==="floor"&&r.bound>=10));
}
function populate(){
 const keys=[...new Set(subset().map(r=>r.name))].sort();
 opts(by("system"),[["all","All systems ("+keys.length+")"],...keys.map(s=>[s,s])]);render();
}
function plot(rows,s){
 const teal="#007568",rust="#b44918",blue="#3465a4",ink="#284b5f",pale="#d8e7e9";
 let svg=[],ytext=(x,y,t,anchor="middle",size=14,c=ink)=>svg.push('<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" fill="'+c+'" font-size="'+size+'">'+t+'</text>'),
 line=(x1,y1,x2,y2,stroke=pale,width=1)=>svg.push('<line x1="'+x1+'" x2="'+x2+'" y1="'+y1+'" y2="'+y2+'" stroke="'+stroke+'" stroke-width="'+width+'"/>');
 let height;
 if(data.curves[s]){
    height=295;
    const c=data.curves[s],all=[...c.C1,...c.SP,...rows.map(r=>r.t),...rows.map(r=>r.t+e(r))],lo=Math.floor((Math.min(...all)-15)/25)*25,hi=Math.ceil((Math.max(...all)+15)/25)*25,
    X=f=>64+870*f,Y=t=>242-(t-lo)*209/(hi-lo);
    by("heading").textContent=s+"  ·  liquidus temperature (K)";
    by("explain").textContent="Solid green shows C1, V1 and V12. Dashes show SP. Circles are observed temperatures. Orange circles miss the target for the selected model. Crosses denote that model’s predictions at the observed compositions.";
    for(let i=0;i<=4;i++){let t=lo+i*(hi-lo)/4;line(64,Y(t),934,Y(t));ytext(55,Y(t)+5,Math.round(t),"end")}
    for(let i=0;i<=10;i++){ytext(X(i/10),263,num(i/10,1))}
    ytext(500,289,"Mole fraction of "+s.split("–")[0]);
    for(let k of ["SP","C1"]){
       let pts=c[k].map((t,i)=>num(X(i/1000))+","+num(Y(t))).join(" ");
       svg.push('<polyline fill="none" stroke="'+(k==="SP"?blue:teal)+'" stroke-width="2.35" stroke-dasharray="'+(k==="SP"?"6 4":"none")+'" points="'+pts+'"/>');
    }
    for(let r of rows){
       let x=X(r.x[0]),y=Y(r.t),z=Y(r.t+e(r)),color=pass(r)?teal:rust;
       line(x,y,x,z,color);line(x-4,z,x+4,z,color,2);line(x,z-4,x,z+4,color,2);
       svg.push('<circle cx="'+x+'" cy="'+y+'" r="4.1" fill="white" stroke="'+color+'" stroke-width="2"><title>ID '+r.id+' · '+num(r.t)+' K · '+signed(e(r))+' K</title></circle>');
    }
 }else{
    height=189;
    by("heading").textContent="Absolute temperature errors · "+by("law").value;
    by("explain").textContent="Bars count observations in each interval, including the lower endpoint. The first two bars meet the strict target. Temperature widths apply only to the separate width test.";
    const bins=[0,5,10,15,20,30,40,50,60,80,100,Infinity];
    const counts=bins.slice(1).map((b,i)=>rows.filter(r=>abs(r)>=bins[i]&&abs(r)<b).length);
    const max=Math.max(1,...counts);
    for(let [i,n] of counts.entries()){
      let x=26+85*i,h=105*n/max,y=134-h;
      svg.push('<rect x="'+x+'" y="'+y+'" width="62" height="'+h+'" rx="2" fill="'+(i<2?teal:rust)+'"/>');
      ytext(x+31,y-8,n); ytext(x+31,155,(i===10?"≥100":bins[i]+"–"+bins[i+1]),"middle",13);
    }
    line(11,135,953,135);ytext(483,183,"Absolute error (K)");
 }
 by("picture").innerHTML='<svg viewBox="0 0 968 '+height+'" role="img" aria-label="'+by("heading").textContent+'">'+svg.join("")+'</svg>';
}
let tableRows=[];
function render(){
 const s=by("system").value,g=subset().filter(r=>s==="all"||r.name===s);
 const gr=[...new Set(g.map(r=>r.name))].map(n=>g.filter(r=>r.name===n));
 const m=[["Below 10 K",g.filter(pass).length+" / "+g.length],["Point RMS",num(rms(g.map(e)))+" K"],["Equal-system RMS",num(rms(gr.map(rows=>rms(rows.map(e)))))+" K"],["Worst error",num(Math.max(...g.map(abs)))+" K"],["Within reported width",g.some(r=>r.w!==null)?g.filter(inside).length+" / "+g.filter(r=>r.w!==null).length:"—"]];
 by("metrics").innerHTML=m.map(x=>"<div class='card'><span>"+x[0]+"</span><strong>"+x[1]+"</strong></div>").join("");
 plot(g,s);
 const f=by("filter").value,order=by("order").value;
 const position=r=>({id:r.id,x:r.x[0],t:r.t,abs:-abs(r),floor:-r.bound})[order];
 tableRows=g.filter(r=>f==="all"||(f==="miss"&&!pass(r))||(f==="pass"&&pass(r))||(f==="tail"&&abs(r)>=40)||(f==="width"&&r.w!==null&&!inside(r))).sort((a,b)=>position(a)-position(b)||a.id-b.id);
 by("tableTitle").textContent=tableRows.length+" of "+g.length+" readings";
 by("body").innerHTML=tableRows.map(r=>"<tr><td>"+r.id+"</td><td><button class='pick' data-name='"+r.name+"'>"+r.name+"</button></td><td>"+r.x.map(v=>num(v,4)).join(" / ")+"</td><td>"+r.ref+"<small>"+tags[r.tag]+"</small></td><td>"+num(r.t)+"</td><td>"+(r.w===null?"—":num(r.w))+"</td><td>"+num(r.t+e(r))+"</td><td class='"+(pass(r)?"good":"bad")+"'>"+signed(e(r))+"</td><td>"+r.model[by("law").value][1]+"</td><td>"+num(r.bound)+"</td></tr>").join("")||"<tr><td colspan='10'>No readings match this filter.</td></tr>";
 by("table").scrollTop=0;by("download").disabled=!tableRows.length;
}
by("body").onclick=evt=>{if(evt.target.dataset.name){by("system").value=evt.target.dataset.name;render();by("metrics").scrollIntoView()}};
by("reset").onclick=()=>{for(let id of ["scope","law","filter","order"])by(id).selectedIndex=0;populate()};
for(let k of ["order","system","filter","law"])by(k).onchange=render;
by("scope").onchange=populate;
by("download").onclick=()=>{
 const k=by("law").value;
 const lines=["model,id,system,mole_fractions,source,type,observed_K,width_K,predicted_K,error_K,under10,phase,constant_blend_bound_K"];
 for(let r of tableRows)lines.push([k,r.id,r.name,r.x.join("/"),r.ref,r.tag,r.t,r.w,r.t+e(r),e(r),+pass(r),r.model[k][1],r.bound].join(","));
 const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([lines.join("\r\n")],{type:"text/csv;charset=utf-8"}));a.download="study36_"+k+".csv";a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500);
};
populate();
</script></body></html>"""


if __name__ == "__main__":
    payload = json.dumps(
        pack(), ensure_ascii=False, allow_nan=False, separators=(",", ":")
    ).replace("<", r"\u003c")
    Path("explore.html").write_text(
        DOC.replace("__PAYLOAD__", payload), encoding="utf-8"
    )
