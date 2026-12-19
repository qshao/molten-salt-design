"""Offline reader of the symbolic network results, with no external assets."""

import json
from base28 import HERE, read

rows = read("network")
cases = read("network_grid")
assert len(rows) == 21 and len(cases) == 18
html = """<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Choosing a molecular mechanism • molten fluorides</title>
<style>
*{box-sizing:border-box}body{background:#f2f6f6;color:#16374d;font:16px/1.42 system-ui,sans-serif;margin:0}main{max-width:1040px;margin:auto;padding:26px 24px}h1{font:700 clamp(26px,4vw,39px)/1.08 Georgia,serif;letter-spacing:-1px;margin:11px 0}p{margin:10px 0}header{border-bottom:2px solid #007568;padding-bottom:10px}small,label{font-weight:680;color:#006c62;letter-spacing:.03em}section{display:flex;flex-wrap:wrap;gap:12px;margin:16px 0}select{display:block;width:100%;color:#16374d;border:1px solid #aabec8;background:white;border-radius:5px;font:inherit;padding:8px 9px;margin-top:4px}label{flex:1 1 180px;font-size:14px}article{display:grid;grid-template-columns:38% 1fr;gap:19px}aside,.panel{background:white;padding:16px 18px;border-radius:8px;border:1px solid #dce7e9}aside{align-self:start}h2{font-size:17px;margin:0 0 8px}aside p,footer{font-size:14px}.math{background:#e7f4f0;border-left:3px solid #007568;padding:12px;font:19px Georgia,serif;margin:12px 0}table{font-size:14px;width:100%;font-variant-numeric:tabular-nums;border-collapse:collapse}td,th{padding:7px 4px;text-align:right;border-bottom:1px solid #dce7e9}td:first-child,th:first-child{text-align:left}td:last-child{font-weight:700;color:#007568}td.bad,.bad{color:#a34011}svg{width:100%;display:block}footer{margin-top:16px}#flag{padding:10px 12px;background:#fcf0e6;border-radius:5px}a{color:#006c62}@media(max-width:730px){article{grid-template-columns:1fr}main{padding:16px}section{display:grid;grid-template-columns:1fr 1fr}label:first-child{grid-column:span 2}.panel{padding:11px}td,th{padding:6px 2px}table{font-size:13px}}
</style><main><header><small>MOLECULAR THERMODYNAMICS &nbsp; / &nbsp; MOLTEN FLUORIDES</small>
<h1>Can local crowding delay first melting?</h1>
<p>Explore 20 symbolic equations for LiF–NaF–KF–CsF. Each changes a triplet contribution to the same Gibbs energy. All binary limits and ten liquid coefficients stay fixed.</p></header>
<section><label>Mechanism<select id="mode"><option value="mix">Screen induction</option><option value="plus">Add strain</option><option value="switch">Switch to strain</option></select></label>
<label>Minimum repeats<select id="n"><option>1</option><option>2</option><option selected>3</option><option>4</option></select></label>
<label>Strain directions<select id="rank"><option>1</option><option>3</option></select></label></section>
<article><aside><h2>Local energy per triplet</h2><div class="math" id="eq"></div>
<p><b>I</b> is the induction energy. <b>S</b> is the strain cost. <b>w</b> is the chance of finding the specified number of repeats or more in four additional independent contacts.</p>
<svg id="curve" viewBox="0 0 330 194" role="img" aria-label="Crowded-shell probability versus mole fraction"></svg>
<p id="interpret"></p></aside>
<div class="panel"><h2>Performance against the reference</h2>
<table><thead><tr><th>Test</th><th>Reference</th><th>Selected</th></tr></thead><tbody id="summary"></tbody></table>
<p id="flag" role="status" class="bad"></p></div></article>
<footer><b>Reading the comparison.</b> The first event is compared with the 661.55 K mean from Table S6, whose 2.4 K scale describes the spread across compositions. The final solid at 10 mol% CsF has a reported liquidus of 729.5 ± 3 K. Pressure at 900 K and 4.3 mol% CsF has a comparison band of 0.502–0.538 Pa. The 441 cases vary inherited thermal inputs. The combined count requires the six-group test, liquidus and pressure. It excludes onset and shape. A negative curvature flags instability. Positive sampled values alone do not prove stability everywhere. All results are model calculations for research. See <a href="report.pdf">report pp. 17–20</a> and <a href="results/network.csv">full results</a>.</footer></main>
<script>
const data=DATASET, grid=SCENARIOS,$=id=>document.getElementById(id);
function draw(){
const m=$('mode').value,j=+$('n').value;$('rank').disabled=m==='mix';if(m==='mix')$('rank').value='1';
const id=m+j+'_'+$('rank').value,r=data.find(d=>d.model===id),g=grid.find(d=>d.model===id);
$('eq').innerText={mix:'(1 − w) I',plus:'I + w S',switch:'(1 − w) I + w S'}[m];
const prob=x=>[1,4,6,4,1].reduce((a,u,b)=>a+(b<j?0:u*x**b*(1-x)**(4-b)),0);
const path=Array.from({length:101},(_,i)=>(i?'L':'M')+(43+2.7*i)+','+(150-130*prob(i/100))).join(' ');
$('curve').innerHTML='<g stroke="#cbdce3"><path d="M43 20H313M43 85H313M43 150H313M43 20V150"/></g><g fill="#365364" font-size="12"><text x="10" y="24">1.0</text><text x="10" y="89">0.5</text><text x="22" y="154">0</text><text x="40" y="166">0</text><text x="168" y="166">0.5</text><text x="308" y="166">1</text><text x="71" y="188">Mole fraction of the largest ion</text></g><path d="'+path+'" fill="none" stroke="#007568" stroke-width="3"/>';
$('interpret').innerText='At a local sampling fraction of 0.25, the crowded branch has weight '+(100*prob(.25)).toFixed(2)+'%.';
const out=[['onset','First melting (K)',2,v=>Math.abs(v-661.55)>2.4],['hot','Last solid (K)',2,v=>Math.abs(v-729.5)>3],['p','Vapor pressure (Pa)',5,v=>Math.abs(v-.52)>.018],['rms','30 readings, RMS (widths)',3],['peak','30 readings, worst (widths)',3,v=>v>2],['group_max','Worst group RMS',3,v=>v>1],['small_max','10 ternary tests, worst (K)',1],['panels_rms','70 markers, RMS (K)',1],['panels_max','70 markers, worst (K)',1],['kmin','Min. relative curvature',3,v=>v<=0]];
$('summary').innerHTML=out.map(([k,t,d,test])=>'<tr><td>'+t+'</td>'+[data[0],r].map(u=>{let v=Number(u[k]);return '<td class="'+(!isFinite(v)||test&&test(v)?'bad':'')+'">'+(isFinite(v)?v.toFixed(d):'Unresolved')+'</td>'}).join('')+'</tr>').join('')+'<tr><td>Combined passes / 441</td><td>332</td><td>'+(g?g.three_pass:'Unscored')+'</td></tr>';
$('flag').innerText=(r.status!=='ok'?'The four-solid root was unresolved. ':('Formal onset is '+Math.abs(r.onset-661.55).toFixed(1)+' K '+(r.onset<661.55?'below':'above')+' the reported mean. '))+(r.exposed<0?'Negative curvature reaches the liquid above the last-solid boundary.':r.kmin<0?'Negative curvature occurs in the liquid continuation.':'No negative curvature on the sampled grid.');
}
document.querySelectorAll('select').forEach(v=>v.onchange=draw);draw();
</script></html>"""
(HERE / "explorer.html").write_text(
    html.replace("DATASET", json.dumps(rows)).replace("SCENARIOS", json.dumps(cases))
)
