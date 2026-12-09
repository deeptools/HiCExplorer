// The page of hicPlotStructuralVariants: report.html. One file with inline style and script, no network access.
//
// html_head() is everything up to the data, html_tail() everything after it. The data are one JSON object
// of column arrays (see report_data_json in hicPlotStructuralVariants.cpp), placed in <script id="hicplotstructuralvariants-data"
// type="application/json">, which the script of the page reads when it starts. The script draws the genome
// browser on a canvas and the two tables with only the visible rows in the document, so that a table of
// 200,000 rows stays fast.

#ifndef HICX_PLOTSV_REPORT_HPP
#define HICX_PLOTSV_REPORT_HPP

#include <string>

namespace hicx_report {

namespace detail {

inline const char* style() {
    return R"CSS(
:root{--bg:#fff;--fg:#1f2328;--muted:#5b636b;--line:#d0d7de;--soft:#f6f8fa;--accent:#0072B2;--sel:#fff4c2}
*{box-sizing:border-box}
html,body{margin:0;padding:0;background:var(--bg);color:var(--fg);font:14px/1.45 -apple-system,"Segoe UI",Helvetica,Arial,sans-serif}
main{max-width:1500px;margin:0 auto;padding:16px}
h1{font-size:21px;margin:0 0 4px 0;font-weight:600}
h2{font-size:16px;margin:22px 0 8px 0;font-weight:600;border-bottom:1px solid var(--line);padding-bottom:4px}
.meta{color:var(--muted);font-size:13px;display:flex;flex-wrap:wrap;gap:0 18px}
.meta span{overflow-wrap:anywhere}
.grid2{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:20px}
@media(max-width:900px){.grid2{grid-template-columns:minmax(0,1fr)}}
table.plain{border-collapse:collapse;font-size:13px}
table.plain th,table.plain td{border:1px solid var(--line);padding:2px 8px;text-align:left}
table.plain th{background:var(--soft);font-weight:600}
table.plain td.n{text-align:right;font-variant-numeric:tabular-nums}
table.plain tr.total td{font-weight:600}
.lines p{margin:4px 0}
.bar{display:flex;flex-wrap:wrap;gap:8px 14px;align-items:center;margin:6px 0}
.bar label{white-space:nowrap}
input[type=text],input[type=number],select{font:inherit;padding:3px 6px;border:1px solid #9aa4ae;border-radius:3px;background:#fff;color:var(--fg)}
input[type=number]{width:84px}
button{font:inherit;padding:3px 10px;border:1px solid #9aa4ae;border-radius:3px;background:var(--soft);color:var(--fg);cursor:pointer}
button:hover{background:#eaeef2}
button.on{background:#dbeafe;border-color:var(--accent)}
#locus{width:300px}
#browserwrap{display:grid;grid-template-columns:minmax(0,1fr) 300px;gap:12px}
@media(max-width:1100px){#browserwrap{grid-template-columns:minmax(0,1fr)}}
#canvaswrap{border:1px solid var(--line);position:relative;background:#fff}
canvas{display:block;width:100%;cursor:grab;touch-action:none}
canvas.drag{cursor:grabbing}
#details{border:1px solid var(--line);padding:8px 10px;font-size:13px;min-height:120px;background:var(--soft);overflow-wrap:anywhere}
#details h3{font-size:14px;margin:0 0 6px 0}
#details dl{margin:0;display:grid;grid-template-columns:auto 1fr;gap:2px 10px}
#details dt{color:var(--muted)}
#details dd{margin:0}
.legend{font-size:12px;color:var(--muted);margin:4px 0}
.legend i{display:inline-block;width:10px;height:10px;margin:0 3px 0 10px;vertical-align:baseline}
.tabs{display:flex;gap:4px;margin:8px 0 0 0;border-bottom:1px solid var(--line)}
.tabs button{border-bottom:none;border-radius:3px 3px 0 0;background:#fff}
.tabs button.on{background:var(--soft);font-weight:600}
.scroller{height:460px;overflow:auto;border:1px solid var(--line);position:relative;background:#fff}
.thead,.trow{display:flex;min-width:max-content}
.thead{position:sticky;top:0;z-index:2;height:30px;line-height:24px;background:var(--soft);border-bottom:1px solid var(--line)}
.thead div{padding:3px 8px;font-weight:600;cursor:pointer;white-space:nowrap;user-select:none}
.thead div.s::after{content:" \25B2"}
.thead div.s.d::after{content:" \25BC"}
.rows{position:absolute;left:0;right:0}
.trow{height:24px;line-height:24px;border-bottom:1px solid #eef0f2;cursor:pointer}
.trow:hover{background:#f0f6fc}
.trow.sel{background:var(--sel)}
.trow div{padding:0 8px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
.trow .dim{color:#8a929a}
.count{color:var(--muted);font-size:13px}
.hint{color:var(--muted);font-size:12px}
a{color:var(--accent)}
.err{color:#b42318}
)CSS";
}

inline const char* body() {
    return R"HTML(
<main>
<h1 id="title"></h1>
<div class="meta" id="meta"></div>

<h2>Overview</h2>
<div class="grid2">
  <div class="lines" id="lines"></div>
  <div id="counts"></div>
</div>

<h2>Genome browser</h2>
<div class="bar">
  <input type="text" id="locus" placeholder="chr13:28,600,000-28,620,000 or a gene name" aria-label="Locus">
  <button id="go">Go</button>
  <button id="bgenome">Whole genome</button>
  <button id="bout">Zoom out</button>
  <button id="bin">Zoom in</button>
  <label><input type="checkbox" id="showhidden" checked> show events not in the PDF</label>
  <span class="hint" id="status"></span>
</div>
<div id="browserwrap">
  <div id="canvaswrap"><canvas id="cv" height="440"></canvas></div>
  <div id="details"><span class="hint">Click a feature in the browser or a row of a table.</span></div>
</div>
<div class="legend" id="legend"></div>
<div class="hint">Mouse wheel zooms, dragging pans, a click on a chromosome in the whole genome view opens it. Coordinates are 0-based starts as in the tables.</div>

<h2>Tables</h2>
<div class="tabs"><button id="tabsv" class="on">Structural events</button><button id="tabsm">Small variants</button></div>
<div id="pane"></div>
</main>
)HTML";
}

inline const char* script() {
    return R"JS(
(function(){
'use strict';
var D=JSON.parse(document.getElementById('hicplotstructuralvariants-data').textContent);
var $=function(id){return document.getElementById(id);};
var TYPE_COL=['#E69F00','#D55E00','#0072B2','#CC79A7','#009E73','#8C8C8C'];
var TYPE_NAME=D.types, LAYER_NAME=D.layers;
function esc(s){return String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');}
function fi(n){return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g,',');}
function chromName(c){return D.chroms[c][0];}

/* ---- chromosomes and genome offsets ---- */
var NC=0,goff=[],gtotal=0,chromIndex={};
D.chroms.forEach(function(c,i){chromIndex[c[0]]=i;if(c[2]===1)NC=i+1;});
for(var i=0;i<NC;i++){goff.push(gtotal);gtotal+=D.chroms[i][1];}
function resolveChrom(t){
  if(chromIndex.hasOwnProperty(t))return chromIndex[t];
  var a=t.indexOf('chr')===0?t.slice(3):'chr'+t;
  if(chromIndex.hasOwnProperty(a))return chromIndex[a];
  var l=t.toLowerCase();
  for(var k=0;k<D.chroms.length;k++){if(D.chroms[k][0].toLowerCase()===l||D.chroms[k][0].toLowerCase()==='chr'+l)return k;}
  return -1;
}

/* ---- data ---- */
var SV=D.sv,SM=D.sm,G=D.genes;
var nsv=SV.n,nsm=SM.n,ng=G.n;
['c1','p1','c2','p2','ty','sz','ly','su','sc','g1','g2','d1','d2','sh','pg','rs','cf','pa1','pa2'].forEach(function(k){SV[k]=Int32Array.from(SV[k]);});
var smPos=new Float64Array(nsm),smChr=new Int32Array(nsm);
var runStart=[],runEnd=[];
(function(){var i=0,r,prev;for(r=0;r<SM.runs.length;r++){var c=SM.runs[r][0],n=SM.runs[r][1];runStart[c]=i;prev=0;for(var k=0;k<n;k++,i++){prev+=SM.pos[i];smPos[i]=prev;smChr[i]=c;}runEnd[c]=i;}})();
['len','ty','su','af','rk','tr','fl','pg','rs','g','d','fg'].forEach(function(k){SM[k]=Int32Array.from(SM[k]);});
var gStart=new Float64Array(ng),gEnd=new Float64Array(ng),gMax=new Float64Array(ng);
var gRunStart=[],gRunEnd=[];
(function(){var i=0;for(var r=0;r<G.runs.length;r++){var c=G.runs[r][0],n=G.runs[r][1],prev=0,mx=0;gRunStart[c]=i;for(var k=0;k<n;k++,i++){prev+=G.start[i];gStart[i]=prev;gEnd[i]=prev+G.len[i];if(gEnd[i]>mx)mx=gEnd[i];gMax[i]=mx;}gRunEnd[c]=i;}})();
/* breakends of the structural events sorted by chromosome and position */
var beIdx=new Int32Array(2*nsv),beChr=new Int32Array(2*nsv),bePos=new Float64Array(2*nsv),beRunStart=[],beRunEnd=[];
(function(){var ids=[],k;for(k=0;k<2*nsv;k++)ids.push(k);
  function ch(k){return k<nsv?SV.c1[k]:SV.c2[k-nsv];}function ps(k){return k<nsv?SV.p1[k]:SV.p2[k-nsv];}
  ids.sort(function(a,b){var d=ch(a)-ch(b);return d!==0?d:ps(a)-ps(b);});
  for(k=0;k<ids.length;k++){var q=ids[k];beIdx[k]=q;beChr[k]=ch(q);bePos[k]=ps(q);
    var c=beChr[k];if(beRunStart[c]===undefined)beRunStart[c]=k;beRunEnd[c]=k+1;}})();
/* structural events by importance for drawing: shown in the PDF first, then by support */
var svOrder=(function(){var a=[];for(var i=0;i<nsv;i++)a.push(i);
  a.sort(function(x,y){if(SV.sh[x]!==SV.sh[y])return SV.sh[y]-SV.sh[x];return SV.su[y]-SV.su[x];});return Int32Array.from(a);})();

function lowerBound(arr,lo,hi,v){while(lo<hi){var m=(lo+hi)>>1;if(arr[m]<v)lo=m+1;else hi=m;}return lo;}
function geneLabelText(g,d){if(!D.labels[g])return '';return d===0?D.labels[g]:D.labels[g]+' (nearest, '+fi(d)+' bp away)';}
function pageLink(p){return p>0?'<a href="'+D.meta.pdf+'#page='+p+'" target="_blank">page '+p+'</a>':'';}

/* ---- header and overview ---- */
$('title').textContent='Structural variants'+(D.meta.sample?': '+D.meta.sample:'');
document.title='hicPlotStructuralVariants report'+(D.meta.sample?' '+D.meta.sample:'');
$('meta').innerHTML=['sample '+esc(D.meta.sample||'NA'),'matrix '+esc(D.meta.matrix),'structural variants '+esc(D.meta.svs)]
  .concat(D.meta.smallVariants?['small variants '+esc(D.meta.smallVariants)]:[]).concat(D.meta.genes?['genes '+esc(D.meta.genes)]:[])
  .concat(['hicPlotStructuralVariants '+esc(D.meta.version)]).map(function(s){return '<span>'+s+'</span>';}).join('');
(function(){var c=D.counts,L=[];
  L.push('<p><b>Structural events.</b> '+fi(c.svInput)+' in the input, '+fi(c.svShown)+' shown on the genome pages of the PDF, '+fi(c.svPages)+' with an event page. All of them are in the table below, in events.tsv and in events.bedpe.</p>');
  if(c.haveSmall)L.push('<p><b>Small variants.</b> '+fi(c.smallInput)+' in the input, '+fi(c.smallPassing)+' with at least '+D.params.smallMinSupport+' molecules, '+fi(c.smallShown)+' shown on the genome pages (at most '+D.params.genomeMaxSmall+' by priority), '+fi(c.smallPages)+' with an event page; '+fi(c.smallExcluded)+' lie in excluded regions. All variants with the required support are in the table below, in small_variants.tsv and in small_variants.vcf.</p>');
  L.push('<p class="hint">The PDF (<a href="'+D.meta.pdf+'" target="_blank">report.pdf</a>) is an overview. Rank 1 is the first small variant in the priority of the report: ITD-like duplications, then other variants with an allele fraction above 0 by support times allele fraction, then flagged ones.</p>');
  $('lines').innerHTML=L.join('');
  var h='<table class="plain"><tr>'+c.titleHeader.map(function(x){return '<th>'+esc(x)+'</th>';}).join('')+'</tr>';
  c.titleRows.forEach(function(r){h+='<tr'+(r[0]==='all'?' class="total"':'')+'>'+r.map(function(x,i){return '<td'+(i>1?' class="n"':'')+'>'+esc(x)+'</td>';}).join('')+'</tr>';});
  h+='</table><p class="hint">Structural events shown on the genome pages of the PDF, by type, size class and layer.</p>';
  h+='<table class="plain"><tr><th>All structural events</th>'+LAYER_NAME.map(function(x){return '<th>'+x+'</th>';}).join('')+'</tr>';
  var tot=[0,0,0];
  for(var t=0;t<TYPE_NAME.length;t++){var row=[c.allByTypeLayer[0][t],c.allByTypeLayer[1][t],c.allByTypeLayer[2][t]];if(row[0]+row[1]+row[2]===0)continue;
    for(var q=0;q<3;q++)tot[q]+=row[q];
    h+='<tr><td>'+TYPE_NAME[t]+'</td>'+row.map(function(x){return '<td class="n">'+fi(x)+'</td>';}).join('')+'</tr>';}
  h+='<tr class="total"><td>all</td>'+tot.map(function(x){return '<td class="n">'+fi(x)+'</td>';}).join('')+'</tr>';
  $('counts').innerHTML=h+'</table>';
  $('legend').innerHTML='Types:'+TYPE_NAME.map(function(n,i){return '<i style="background:'+TYPE_COL[i]+'"></i>'+n;}).join('')+'<i style="background:#fff"></i>Genes: grey; arcs: intrachromosomal events; diamonds: interchromosomal breakends.';
})();

/* ---- browser ---- */
var cv=$('cv'),ctx=cv.getContext('2d'),W=800,H=440,LEFT=64,PW=700;
var T={ruler:[0,30],genes:[34,150],sv:[154,290],sm:[294,430]};
var view={c:-1,s:0,e:gtotal};
var sel=null,hits=[],needDraw=false;
function chromLen(c){return D.chroms[c][1]||1;}
function gx(c,p){if(view.c<0)return c<NC?goff[c]+p:NaN;return c===view.c?p:NaN;}
function px(v){return LEFT+(v-view.s)/(view.e-view.s)*PW;}
function vx(x){return view.s+(x-LEFT)/PW*(view.e-view.s);}
function resize(){var w=$('canvaswrap').clientWidth;W=Math.max(320,w);PW=W-LEFT-8;var r=window.devicePixelRatio||1;cv.width=Math.round(W*r);cv.height=Math.round(H*r);cv.style.height=H+'px';ctx.setTransform(r,0,0,r,0,0);draw();}
function clampView(){var len=view.c<0?gtotal:chromLen(view.c),span=view.e-view.s;
  if(span>len){view.s=0;view.e=len;return;}
  if(view.s<0){view.e-=view.s;view.s=0;}if(view.e>len){view.s-=view.e-len;view.e=len;}}
function setView(c,s,e){view.c=c;view.s=s;view.e=e;clampView();updateLocus();schedule();}
function updateLocus(){$('locus').value=view.c<0?'':chromName(view.c)+':'+fi(view.s)+'-'+fi(view.e);}
function schedule(){if(!needDraw){needDraw=true;requestAnimationFrame(function(){needDraw=false;draw();});}}
function niceStep(span,px){var raw=span/(px/90),p=Math.pow(10,Math.floor(Math.log10(raw))),f=raw/p;return (f<=1?1:f<=2?2:f<=5?5:10)*p;}
function fmtTick(v,step){if(step>=1e6)return fi(v/1e6)+' Mb';if(step>=1e3)return fi(v/1e3)+' kb';return fi(v);}
function text(s,x,y,col,font,align){ctx.fillStyle=col||'#222';ctx.font=font||'11px sans-serif';ctx.textAlign=align||'left';ctx.fillText(s,x,y);}
function trackFrame(t,label){ctx.strokeStyle='#e5e8eb';ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(0,T[t][1]+0.5);ctx.lineTo(W,T[t][1]+0.5);ctx.stroke();}

function drawRuler(){
  ctx.fillStyle='#f6f8fa';ctx.fillRect(LEFT,T.ruler[0],PW,T.ruler[1]-T.ruler[0]);
  if(view.c<0){
    for(var c=0;c<NC;c++){var x0=px(goff[c]),x1=px(goff[c]+D.chroms[c][1]);
      if(c%2===0){ctx.fillStyle='#eef1f4';ctx.fillRect(Math.max(LEFT,x0),T.ruler[0],Math.min(LEFT+PW,x1)-Math.max(LEFT,x0),T.ruler[1]-T.ruler[0]);}
      if(x1-x0>14){text(chromName(c).replace(/^chr/,''),(x0+x1)/2,T.ruler[0]+19,'#222','12px sans-serif','center');}
      ctx.strokeStyle='#c8ced4';ctx.beginPath();ctx.moveTo(x0+0.5,T.ruler[1]-6);ctx.lineTo(x0+0.5,T.ruler[1]);ctx.stroke();}
  }else{
    var span=view.e-view.s,step=niceStep(span,PW),v=Math.ceil(view.s/step)*step;
    ctx.strokeStyle='#8a929a';ctx.fillStyle='#222';
    for(;v<=view.e;v+=step){var x=Math.round(px(v))+0.5;ctx.beginPath();ctx.moveTo(x,T.ruler[1]-7);ctx.lineTo(x,T.ruler[1]);ctx.stroke();if(x>LEFT+30&&x<LEFT+PW-30)text(fmtTick(v,step),x,T.ruler[0]+14,'#222','11px sans-serif','center');}
    text(chromName(view.c)+'  '+fi(span)+' bp',LEFT+PW-4,T.ruler[0]+27,'#0072B2','11px sans-serif','right');
  }
}

function geneRange(c){return [gRunStart[c],gRunEnd[c]];}
function visibleGenes(c,s,e){var r=geneRange(c);if(r[0]===undefined)return [];var lo=r[0],hi=r[1];
  var up=lowerBound(gStart,lo,hi,e),out=[];
  for(var i=up-1;i>=lo;i--){if(gMax[i]<=s)break;if(gEnd[i]>s)out.push(i);}out.reverse();return out;}
function drawGenes(){
  trackFrame('genes','Genes');var y0=T.genes[0],y1=T.genes[1];
  if(!ng){text('no gene annotation (--genes)',LEFT+6,y0+40,'#8a929a');return;}
  if(view.c<0){var bins=new Int32Array(Math.ceil(PW/3)+1),mx=1;
    for(var c=0;c<NC;c++){var r=geneRange(c);if(r[0]===undefined)continue;for(var i=r[0];i<r[1];i++){var b=Math.floor((px(goff[c]+(gStart[i]+gEnd[i])/2)-LEFT)/3);if(b>=0&&b<bins.length){bins[b]++;if(bins[b]>mx)mx=bins[b];}}}
    ctx.fillStyle='#8C8C8C';for(var b=0;b<bins.length;b++){if(!bins[b])continue;var h=(y1-y0-24)*Math.sqrt(bins[b]/mx);ctx.fillRect(LEFT+b*3,y1-4-h,2.5,h);}
    text('genes per 3 px, whole genome',LEFT+6,y0+12,'#8a929a');return;}
  var vis=visibleGenes(view.c,view.s,view.e);
  if(vis.length>300){var bins=new Int32Array(Math.ceil(PW/3)+1),mx=1;vis.forEach(function(i){var b=Math.floor((px((gStart[i]+gEnd[i])/2)-LEFT)/3);if(b>=0&&b<bins.length){bins[b]++;if(bins[b]>mx)mx=bins[b];}});
    ctx.fillStyle='#8C8C8C';for(var b=0;b<bins.length;b++){if(!bins[b])continue;var h=(y1-y0-24)*Math.sqrt(bins[b]/mx);ctx.fillRect(LEFT+b*3,y1-4-h,2.5,h);}
    text(fi(vis.length)+' genes in view; zoom in to see them one by one',LEFT+6,y0+12,'#8a929a');return;}
  var rows=[],RH=17,maxRows=Math.floor((y1-y0-18)/RH),hiddenGenes=0;
  vis.forEach(function(i){var x0=Math.max(LEFT,px(gStart[i])),x1=Math.min(LEFT+PW,px(gEnd[i]));var name=G.name[i];var lw=name.length*6.4+8;
    var xr=Math.max(x1,x0+lw);var row=-1;for(var r=0;r<rows.length;r++){if(rows[r]<x0-2){row=r;break;}}
    if(row<0){if(rows.length<maxRows){row=rows.length;rows.push(0);}else{hiddenGenes++;return;}}
    rows[row]=xr;var y=y0+20+row*RH,sel_=sel&&sel.kind==='gene'&&sel.i===i;
    ctx.fillStyle=sel_?'#d55e00':'#444';var bw=Math.max(1,x1-x0);ctx.fillRect(x0,y+4,bw,3);
    var st=G.strand.charAt(i);if(bw>16&&st!=='.'){ctx.strokeStyle=sel_?'#d55e00':'#444';ctx.lineWidth=1;for(var a=x0+8;a<x1-3;a+=14){ctx.beginPath();if(st==='+'){ctx.moveTo(a-2,y+1);ctx.lineTo(a+1,y+5.5);ctx.lineTo(a-2,y+10);}else{ctx.moveTo(a+2,y+1);ctx.lineTo(a-1,y+5.5);ctx.lineTo(a+2,y+10);}ctx.stroke();}}
    text(name,x0,y+16,'#222','11px sans-serif');
    hits.push({kind:'gene',i:i,x0:x0,x1:Math.max(x1,x0+lw),y0:y,y1:y+RH});});
  if(hiddenGenes)text(hiddenGenes+' genes not drawn (no room)',LEFT+6,y1-6,'#8a929a');
}

function svColor(i){return TYPE_COL[SV.ty[i]];}
function arc(x1,x2,yb,h){ctx.beginPath();ctx.moveTo(x1,yb);ctx.quadraticCurveTo((x1+x2)/2,yb-2*h,x2,yb);ctx.stroke();}
function drawSV(){
  trackFrame('sv','Structural events');var y0=T.sv[0],y1=T.sv[1],yb=y1-8,showHidden=$('showhidden').checked;
  var maxH=yb-y0-14,drawn=0,BUDGET=view.c<0?150:700,more=0;
  ctx.lineWidth=1.3;
  for(var k=0;k<nsv;k++){var i=svOrder[k];if(!showHidden&&!SV.sh[i])continue;
    var c1=SV.c1[i],c2=SV.c2[i],a=gx(c1,SV.p1[i]),b=gx(c2,SV.p2[i]);
    if(isNaN(a)&&isNaN(b))continue;
    var inter=c1!==c2;
    if(view.c>=0&&inter)continue;
    if(view.c>=0&&c1!==view.c)continue;
    var lo=Math.min(a,b),hi=Math.max(a,b);if(hi<view.s||lo>view.e)continue;
    if(view.c>=0&&!(lo>=view.s&&hi<=view.e))continue;
    var xa=px(a),xb=px(b),w=Math.abs(xb-xa);
    if(w<3&&!inter)continue;
    if(drawn>=BUDGET){more++;continue;}
    drawn++;
    var col=inter?TYPE_COL[0]:svColor(i);ctx.strokeStyle=col;ctx.globalAlpha=SV.sh[i]?0.85:0.3;
    var h=Math.min(maxH,6+0.28*Math.sqrt(w)*6);if(inter)h=Math.min(maxH,10+0.12*w);
    if(!isNaN(xa)&&!isNaN(xb)){arc(xa,xb,yb,h);
      var mid=(xa+xb)/2;hits.push({kind:'sv',i:i,arc:[xa,xb,yb,h]});}
  }
  ctx.globalAlpha=1;
  /* breakend ticks or density */
  var cs=[],ce=[];
  if(view.c<0){for(var c=0;c<NC;c++){if(beRunStart[c]!==undefined){cs.push(c);}}}else if(beRunStart[view.c]!==undefined)cs.push(view.c);
  var vis=[];
  cs.forEach(function(c){var lo=beRunStart[c],hi=beRunEnd[c];
    if(view.c<0){for(var k=lo;k<hi;k++)vis.push(k);}
    else{var a=lowerBound(bePos,lo,hi,view.s),b=lowerBound(bePos,lo,hi,view.e+1);for(var k=a;k<b;k++)vis.push(k);}});
  var filtered=[];
  for(var q=0;q<vis.length;q++){var k=vis[q],id=beIdx[k]%nsv;if(!showHidden&&!SV.sh[id])continue;filtered.push(k);}
  if(filtered.length>2500){var bins=new Int32Array(Math.ceil(PW/3)+1),mx=1;
    filtered.forEach(function(k){var x=px(gx(beChr[k],bePos[k])),b=Math.floor((x-LEFT)/3);if(b>=0&&b<bins.length){bins[b]++;if(bins[b]>mx)mx=bins[b];}});
    ctx.fillStyle='#56B4E9';for(var b=0;b<bins.length;b++){if(!bins[b])continue;var h=maxH*0.5*Math.sqrt(bins[b]/mx);ctx.fillRect(LEFT+b*3,yb+6-h,2.5,h);}
    text(fi(filtered.length)+' breakends in view (density); arcs: '+drawn+' of the highest priority',LEFT+90,y0+12,'#8a929a');
  }else{
    var marks=0;filtered.forEach(function(k){var id=beIdx[k]%nsv,isSecond=beIdx[k]>=nsv,oc=isSecond?SV.c1[id]:SV.c2[id],op=isSecond?SV.p1[id]:SV.p2[id];
      if(view.c>=0&&(oc!==view.c||op<view.s||op>view.e))marks++;});
    filtered.forEach(function(k){var id=beIdx[k]%nsv,isSecond=beIdx[k]>=nsv,c=beChr[k],x=px(gx(c,bePos[k]));if(isNaN(x)||x<LEFT-3||x>LEFT+PW+3)return;
      var oc=isSecond?SV.c1[id]:SV.c2[id],op=isSecond?SV.p1[id]:SV.p2[id];
      var stub=view.c>=0&&(oc!==view.c||op<view.s||op>view.e),inter=SV.c1[id]!==SV.c2[id];
      ctx.globalAlpha=SV.sh[id]?1:0.4;ctx.fillStyle=inter?TYPE_COL[0]:svColor(id);
      if(stub||(inter&&view.c<0)){ctx.beginPath();ctx.moveTo(x,yb-9);ctx.lineTo(x+4.5,yb-4);ctx.lineTo(x,yb+1);ctx.lineTo(x-4.5,yb-4);ctx.closePath();ctx.fill();
        if(stub&&marks<=8){ctx.globalAlpha=1;text('\u2192 '+chromName(oc)+':'+fi(op),x+6,yb-11,'#444','10px sans-serif');}
        hits.push({kind:'sv',i:id,x0:x-6,x1:x+6,y0:yb-10,y1:yb+2});}
      else{ctx.fillRect(x-0.5,yb-3,1.5,8);hits.push({kind:'sv',i:id,x0:x-3,x1:x+3,y0:yb-4,y1:yb+6});}
    });ctx.globalAlpha=1;
    if(more)text(more+' more arcs not drawn',LEFT+90,y0+12,'#8a929a');
  }
  if(!filtered.length&&!drawn)text('no structural events in view',LEFT+6,y0+40,'#8a929a');
}

function drawSM(){
  trackFrame('sm','Small variants');var y0=T.sm[0],y1=T.sm[1],yb=y1-8,maxH=yb-y0-18,showHidden=$('showhidden').checked;
  if(!nsm){text('no small variant table (--smallVariants)',LEFT+6,y0+40,'#8a929a');return;}
  var lo,hi,list=[];
  function pass(i){return showHidden||(SM.fl[i]&2);}
  if(view.c<0){for(var c=0;c<NC;c++){if(runStart[c]===undefined)continue;for(var i=runStart[c];i<runEnd[c];i++)if(pass(i))list.push(i);}}
  else if(runStart[view.c]!==undefined){lo=lowerBound(smPos,runStart[view.c],runEnd[view.c],view.s-10000);hi=lowerBound(smPos,runStart[view.c],runEnd[view.c],view.e+1);
    for(var i=lo;i<hi;i++){if(smPos[i]+SM.len[i]<view.s)continue;if(pass(i))list.push(i);}}
  var span=view.e-view.s,ppb=PW/span;
  if(list.length>PW*0.5){var bins=new Int32Array(Math.ceil(PW/3)+1),mx=1;
    list.forEach(function(i){var x=px(gx(smChr[i],smPos[i])),b=Math.floor((x-LEFT)/3);if(b>=0&&b<bins.length){bins[b]++;if(bins[b]>mx)mx=bins[b];}});
    ctx.fillStyle='#0072B2';for(var b=0;b<bins.length;b++){if(!bins[b])continue;var h=maxH*Math.sqrt(bins[b]/mx);ctx.fillRect(LEFT+b*3,yb-h,2.5,h);}
    text(fi(list.length)+' small variants in view (density per 3 px); zoom in to see them one by one',LEFT+6,y0+12,'#8a929a');
    list.forEach(function(i){if(SM.fl[i]&2){var x=px(gx(smChr[i],smPos[i]));ctx.fillStyle='#D55E00';ctx.beginPath();ctx.moveTo(x,yb+4);ctx.lineTo(x-3.5,yb+10);ctx.lineTo(x+3.5,yb+10);ctx.closePath();ctx.fill();hits.push({kind:'sm',i:i,x0:x-5,x1:x+5,y0:yb,y1:yb+12});}});
    return;}
  list.forEach(function(i){var x=px(gx(smChr[i],smPos[i])),t=SM.ty[i],w=Math.max(1.6,SM.len[i]*ppb*(t===4?0:1)),sup=Math.max(1,SM.su[i]);
    var h=8+(maxH-8)*Math.min(1,Math.log10(sup)/3);
    ctx.globalAlpha=(SM.fl[i]&2)?1:((SM.fl[i]&5)?0.3:0.65);ctx.fillStyle=TYPE_COL[t];ctx.fillRect(x-(t===4?0.8:0),yb-h,w+(t===4?1.6:0),h);
    if(SM.tr[i]===0){ctx.fillStyle='#000';ctx.fillRect(x-0.5,yb-h-3,w+1,2);}
    hits.push({kind:'sm',i:i,x0:x-3,x1:x+Math.max(w,1.6)+3,y0:yb-h-4,y1:yb+2});});
  ctx.globalAlpha=1;
  if(!list.length)text('no small variants in view',LEFT+6,y0+40,'#8a929a');
}

function drawSel(){
  if(!sel)return;var xs=[];
  if(sel.kind==='sv'){var i=sel.i;xs.push(gx(SV.c1[i],SV.p1[i]),gx(SV.c2[i],SV.p2[i]));}
  else if(sel.kind==='sm'){var i=sel.i;xs.push(gx(smChr[i],smPos[i]),gx(smChr[i],smPos[i]+SM.len[i]));}
  else if(sel.kind==='gene'){return;}
  var a=xs[0],b=xs[1];ctx.fillStyle='rgba(230,159,0,0.22)';
  [a,b].forEach(function(v,k){if(isNaN(v))return;var x=px(v);if(x<LEFT||x>LEFT+PW)return;ctx.fillRect(x-1.5,T.genes[0],3,T.sm[1]-T.genes[0]);});
  if(!isNaN(a)&&!isNaN(b)&&sel.kind==='sm'){var xa=px(a),xb=px(b);ctx.fillStyle='rgba(230,159,0,0.18)';ctx.fillRect(Math.max(LEFT,xa),T.genes[0],Math.max(2,Math.min(LEFT+PW,xb)-Math.max(LEFT,xa)),T.sm[1]-T.genes[0]);}
}

function draw(){
  hits=[];ctx.clearRect(0,0,W,H);ctx.fillStyle='#fff';ctx.fillRect(0,0,W,H);
  ctx.save();ctx.beginPath();ctx.rect(LEFT,0,PW,H);ctx.clip();
  /* the clip keeps features inside the data area; labels of tracks are drawn outside */
  drawGenes();drawSV();drawSM();drawSel();drawRuler();
  ctx.restore();
  ctx.fillStyle='#fff';ctx.fillRect(0,T.genes[0],LEFT,H-T.genes[0]);
  text('Genes',4,T.genes[0]+12,'#5b636b','11px sans-serif');text('Structural',4,T.sv[0]+12,'#5b636b','11px sans-serif');text('events',4,T.sv[0]+24,'#5b636b','11px sans-serif');text('Small',4,T.sm[0]+12,'#5b636b','11px sans-serif');text('variants',4,T.sm[0]+24,'#5b636b','11px sans-serif');
  text('Chromosome',2,T.ruler[0]+14,'#5b636b','10px sans-serif');
  ctx.strokeStyle='#d0d7de';ctx.beginPath();ctx.moveTo(LEFT-0.5,0);ctx.lineTo(LEFT-0.5,H);ctx.stroke();
}

function hitTest(x,y){var best=null,bd=1e9;
  for(var k=0;k<hits.length;k++){var h=hits[k],d;
    if(h.arc){var a=h.arc,minD=1e9;for(var t=0;t<=16;t++){var u=t/16,xx=(1-u)*(1-u)*a[0]+2*u*(1-u)*(a[0]+a[1])/2+u*u*a[1],yy=(1-u)*(1-u)*a[2]+2*u*(1-u)*(a[2]-2*a[3])+u*u*a[2];
      var dd=Math.hypot(xx-x,yy-y);if(dd<minD)minD=dd;}d=minD+3;if(minD>6)continue;}
    else{if(x<h.x0||x>h.x1||y<h.y0||y>h.y1)continue;d=Math.hypot((h.x0+h.x1)/2-x,(h.y0+h.y1)/2-y);}
    if(d<bd){bd=d;best=h;}}
  return best;}

/* pointer interaction */
var drag=null;
function localXY(ev){var r=cv.getBoundingClientRect();return [ev.clientX-r.left,ev.clientY-r.top];}
cv.addEventListener('pointerdown',function(ev){var p=localXY(ev);drag={x:p[0],y:p[1],s:view.s,e:view.e,moved:false};cv.setPointerCapture(ev.pointerId);cv.classList.add('drag');});
cv.addEventListener('pointermove',function(ev){var p=localXY(ev);
  if(drag){var dx=p[0]-drag.x;if(Math.abs(dx)>3||drag.moved){drag.moved=true;var span=drag.e-drag.s,d=-dx/PW*span;
    if(view.c<0){view.s=drag.s+d;view.e=drag.e+d;}else{view.s=drag.s+d;view.e=drag.e+d;}clampView();updateLocus();schedule();}return;}
  var h=hitTest(p[0],p[1]);var st=$('status');
  if(h){st.textContent=h.kind==='sv'?SV.id[h.i]+'  '+TYPE_NAME[SV.ty[h.i]]:h.kind==='sm'?(chromName(smChr[h.i])+':'+fi(smPos[h.i])+'  '+TYPE_NAME[SM.ty[h.i]]+' '+SM.len[h.i]+' bp'):G.name[h.i];}
  else if(view.c>=0){st.textContent=chromName(view.c)+':'+fi(vx(p[0]));}else{st.textContent='';}});
cv.addEventListener('pointerup',function(ev){var p=localXY(ev);cv.classList.remove('drag');var d=drag;drag=null;if(!d||d.moved)return;
  if(p[1]<T.ruler[1]&&view.c<0){var v=vx(p[0]),c=chromAtGlobal(v);if(c>=0)setView(c,0,chromLen(c));return;}
  var h=hitTest(p[0],p[1]);
  if(h){select(h.kind,h.i,true);return;}
  if(view.c<0&&p[0]>=LEFT){var c2=chromAtGlobal(vx(p[0]));if(c2>=0)setView(c2,0,chromLen(c2));}});
cv.addEventListener('pointercancel',function(){drag=null;cv.classList.remove('drag');});
cv.addEventListener('dblclick',function(ev){var p=localXY(ev);zoomAt(p[0],0.4);});
cv.addEventListener('wheel',function(ev){ev.preventDefault();var p=localXY(ev);zoomAt(p[0],Math.exp(ev.deltaY*0.0016));},{passive:false});
function chromAtGlobal(v){for(var c=0;c<NC;c++){if(v>=goff[c]&&v<goff[c]+D.chroms[c][1])return c;}return -1;}
function zoomAt(x,factor){
  if(view.c<0){if(factor<1){var c=chromAtGlobal(vx(x));if(c<0)return;var frac=(vx(x)-goff[c])/chromLen(c);view.c=c;view.s=0;view.e=chromLen(c);
      var span=view.e*factor,center=frac*chromLen(c);view.s=center-span*frac;view.e=view.s+span;clampView();updateLocus();schedule();}return;}
  var span=view.e-view.s,center=vx(Math.min(Math.max(x,LEFT),LEFT+PW)),frac=(center-view.s)/span,ns=span*factor;
  if(ns<40)ns=40;
  if(factor>1&&span>=chromLen(view.c)*0.999){setView(-1,0,gtotal);return;}
  view.s=center-ns*frac;view.e=view.s+ns;clampView();updateLocus();schedule();}
$('bin').onclick=function(){zoomAt(LEFT+PW/2,0.5);};
$('bout').onclick=function(){zoomAt(LEFT+PW/2,2);};
$('bgenome').onclick=function(){setView(-1,0,gtotal);};
$('showhidden').onchange=schedule;
window.addEventListener('resize',resize);

/* locus box */
var geneByName=null;
function findGene(q){if(!geneByName){geneByName={};for(var c in gRunStart){for(var i=gRunStart[c];i<gRunEnd[c];i++){var k=G.name[i].toLowerCase();if(!geneByName[k])geneByName[k]=i;}}}
  var l=q.toLowerCase();if(geneByName[l]!==undefined)return geneByName[l];
  var bestKey=null;for(var k in geneByName){if(k.indexOf(l)===0&&(bestKey===null||k.length<bestKey.length))bestKey=k;}return bestKey===null?-1:geneByName[bestKey];}
function geneChrom(i){for(var c in gRunStart){if(i>=gRunStart[c]&&i<gRunEnd[c])return +c;}return -1;}
function goTo(text){
  text=text.trim().replace(/–/g,'-');var st=$('status');st.className='hint';
  if(!text){setView(-1,0,gtotal);return true;}
  var m=/^(\S+?):\s*([\d,]+)(?:\s*-\s*([\d,]+))?$/.exec(text);
  if(m){var c=resolveChrom(m[1]);if(c<0){st.textContent='unknown chromosome '+m[1];st.className='hint err';return false;}
    var s=parseInt(m[2].replace(/,/g,''),10),e=m[3]?parseInt(m[3].replace(/,/g,''),10):s+100;if(!m[3])s=Math.max(0,s-100);if(e<=s)e=s+40;setView(c,s,e);return true;}
  var c0=resolveChrom(text);if(c0>=0){setView(c0,0,chromLen(c0));return true;}
  var gi=ng?findGene(text):-1;
  if(gi>=0){var c1=geneChrom(gi),pad=Math.max(1000,(gEnd[gi]-gStart[gi])*0.25);setView(c1,Math.max(0,gStart[gi]-pad),gEnd[gi]+pad);select('gene',gi,false);return true;}
  st.textContent='no locus or gene named "'+text+'"';st.className='hint err';return false;}
$('go').onclick=function(){goTo($('locus').value);};
$('locus').addEventListener('keydown',function(ev){if(ev.key==='Enter')goTo($('locus').value);});

/* ---- details ---- */
function dl(rows){return '<dl>'+rows.filter(Boolean).map(function(r){return '<dt>'+r[0]+'</dt><dd>'+r[1]+'</dd>';}).join('')+'</dl>';}
function details(){var d=$('details');if(!sel){return;}
  if(sel.kind==='sv'){var i=sel.i,inter=SV.c1[i]!==SV.c2[i];
    d.innerHTML='<h3>'+esc(SV.id[i])+'</h3>'+dl([['Type',TYPE_NAME[SV.ty[i]]],['Layer',LAYER_NAME[SV.ly[i]]],
      ['Breakend 1',esc(chromName(SV.c1[i]))+':'+fi(SV.p1[i])+' '+SV.s1.charAt(i)+(D.labels[SV.g1[i]]?' ('+esc(geneLabelText(SV.g1[i],SV.d1[i]))+')':'')],
      ['Breakend 2',esc(chromName(SV.c2[i]))+':'+fi(SV.p2[i])+' '+SV.s2.charAt(i)+(D.labels[SV.g2[i]]?' ('+esc(geneLabelText(SV.g2[i],SV.d2[i]))+')':'')],
      ['Size',inter?'interchromosomal':(SV.sz[i]>=0?fi(SV.sz[i])+' bp':'NA')],['Support',SV.su[i]>=0?fi(SV.su[i])+' molecules':'none (matrix only)'],
      SV.pa1[i]>=0?['Partners',SV.pa1[i]+' / '+SV.pa2[i]]:null,SV.score[i]!==null?['Score',SV.score[i]]:null,SV.q[i]!==null?['Best q',SV.q[i]]:null,
      ['In the PDF',SV.sh[i]?'shown on the genome pages':esc(D.reasons[SV.rs[i]]||'not shown')],SV.pg[i]>0?['Event page',pageLink(SV.pg[i])]:null])+
      '<p><button id="d1">Go to breakend 1</button> <button id="d2">Go to breakend 2</button></p>';
    $('d1').onclick=function(){jumpPos(SV.c1[i],SV.p1[i]);};$('d2').onclick=function(){jumpPos(SV.c2[i],SV.p2[i]);};}
  else if(sel.kind==='sm'){var i=sel.i;
    d.innerHTML='<h3>Small variant, rank '+(SM.rk[i]>0?fi(SM.rk[i]):'NA')+'</h3>'+dl([['Position',esc(chromName(smChr[i]))+':'+fi(smPos[i])],['Type',TYPE_NAME[SM.ty[i]]+' ('+SM.len[i]+' bp)'],
      ['Support',SM.su[i]>=0?fi(SM.su[i])+' molecules':'NA'],['Allele fraction',SM.af[i]>=0?(SM.af[i]/1000).toFixed(3):'NA'],
      ['Tier',['ITD-like','AF above 0','AF 0 or flagged'][SM.tr[i]]],D.flags[SM.fg[i]]?['Flag',esc(D.flags[SM.fg[i]])]:null,
      D.labels[SM.g[i]]?['Gene',esc(geneLabelText(SM.g[i],SM.d[i]))]:null,
      ['In the PDF',(SM.fl[i]&2)?'shown on the genome pages':esc(D.reasons[SM.rs[i]]||'not shown')],SM.pg[i]>0?['Event page',pageLink(SM.pg[i])]:null])+
      '<p><button id="d1">Zoom here</button></p>';$('d1').onclick=function(){var s=Math.max(60,SM.len[i]*8);setView(smChr[i],Math.max(0,smPos[i]-s/2),smPos[i]+s*1.5);};}
  else if(sel.kind==='gene'){var i=sel.i;d.innerHTML='<h3>'+esc(G.name[i])+'</h3>'+dl([['Locus',esc(chromName(geneChrom(i)))+':'+fi(gStart[i])+'-'+fi(gEnd[i])],['Length',fi(gEnd[i]-gStart[i])+' bp'],['Strand',G.strand.charAt(i)]]);}
}
function jumpPos(c,p){var span=view.c===c&&view.e-view.s<2e6?view.e-view.s:200000;setView(c,Math.max(0,p-span/2),p+span/2);}

/* ---- tables ---- */
function Table(spec){this.spec=spec;this.n=spec.n;this.sortKey=spec.defaultSort;this.sortDir=1;this.view=null;this.rowH=24;this.filters={};}
var tables={};
function mkTable(kind){
  var S=kind==='sv'?svSpec():smSpec();var t=new Table(S);t.kind=kind;tables[kind]=t;
  var pane=document.createElement('div');pane.style.display='none';t.pane=pane;$('pane').appendChild(pane);
  pane.innerHTML='<div class="bar" data-f></div><div class="bar"><span class="count"></span><button data-dl>Download filtered rows as TSV</button></div>'+
    '<div class="scroller"><div class="thead"></div><div class="rows"></div><div class="spacer"></div></div>';
  t.bar=pane.querySelector('[data-f]');t.count=pane.querySelector('.count');t.sc=pane.querySelector('.scroller');t.head=pane.querySelector('.thead');t.rowsEl=pane.querySelector('.rows');t.spacer=pane.querySelector('.spacer');
  S.filterHtml(t);
  t.head.innerHTML=S.cols.map(function(c,k){return '<div data-k="'+k+'" style="width:'+c.w+'px;flex:none" title="Sort">'+esc(c.name)+'</div>';}).join('');
  t.head.onclick=function(ev){var k=ev.target.getAttribute('data-k');if(k===null)return;k=+k;var c=S.cols[k];if(!c.key)return;if(t.sortKey===k)t.sortDir=-t.sortDir;else{t.sortKey=k;t.sortDir=c.desc?-1:1;}t.refresh(false);};
  t.sc.addEventListener('scroll',function(){t.render();});
  t.rowsEl.onclick=function(ev){var r=ev.target.closest('.trow');if(!r||ev.target.tagName==='A')return;select(kind,+r.getAttribute('data-i'),false,true);};
  pane.querySelector('[data-dl]').onclick=function(){t.download();};
  var changed=function(){var before=JSON.stringify(t.filters);t.readFilters();if(JSON.stringify(t.filters)!==before)t.refresh(true);};
  t.bar.addEventListener('input',changed);t.bar.addEventListener('change',changed);
  t.readFilters();t.refresh(true);
}
Table.prototype.readFilters=function(){var f={},els=this.bar.querySelectorAll('[data-name]');
  for(var i=0;i<els.length;i++){var e=els[i],n=e.getAttribute('data-name');f[n]=e.type==='checkbox'?e.checked:e.value;}this.filters=f;};
Table.prototype.refresh=function(refilter){var S=this.spec,self=this;
  if(refilter||!this.base){var out=[],pred=S.makePredicate(this.filters);for(var i=0;i<this.n;i++){if(pred(i))out.push(i);}this.base=Int32Array.from(out);}
  var key=S.cols[this.sortKey].key,dir=this.sortDir,arr=Int32Array.from(this.base);
  if(key){var cmp=S.cols[this.sortKey].cmp?S.cols[this.sortKey].cmp(dir):function(a,b){var x=key(a),y=key(b);if(x===y)return a-b;return x<y?-dir:dir;};arr.sort(cmp);}
  this.view=arr;this.stamp=(this.stamp||0)+1;
  this.head.querySelectorAll('div').forEach(function(d,k){d.className=k===self.sortKey?'s'+(self.sortDir<0?' d':''):'';});
  this.spacer.style.height=(arr.length*this.rowH)+'px';this.count.textContent=fi(arr.length)+' of '+fi(this.n)+' rows';this.sc.scrollTop=0;this.render();};
Table.prototype.render=function(){var S=this.spec,top=this.sc.scrollTop,h=this.sc.clientHeight,first=Math.max(0,Math.floor(top/this.rowH)-3),last=Math.min(this.view.length,Math.ceil((top+h)/this.rowH)+3);
  var selI=sel&&sel.kind===this.kind?sel.i:-1,key=first+'|'+last+'|'+selI+'|'+this.view.length+'|'+this.stamp;
  if(key===this.lastKey)return;this.lastKey=key;
  var htm=[];for(var k=first;k<last;k++){var i=this.view[k];htm.push('<div class="trow'+(sel&&sel.kind===this.kind&&sel.i===i?' sel':'')+'" data-i="'+i+'">'+S.cols.map(function(c){var v=c.html(i);return '<div style="width:'+c.w+'px;flex:none'+(c.right?';text-align:right':'')+'">'+v+'</div>';}).join('')+'</div>');}
  this.rowsEl.style.top=(first*this.rowH+30)+'px';this.rowsEl.innerHTML=htm.join('');};
Table.prototype.scrollTo=function(i){var pos=-1;for(var k=0;k<this.view.length;k++){if(this.view[k]===i){pos=k;break;}}
  if(pos<0)return false;var top=this.sc.scrollTop,h=this.sc.clientHeight-30,y=pos*this.rowH;
  if(y<top||y+this.rowH>top+h)this.sc.scrollTop=Math.max(0,y-h/2);this.render();return true;};
Table.prototype.download=function(){var S=this.spec,lines=[S.tsvHeader.join('\t')];
  for(var k=0;k<this.view.length;k++)lines.push(S.tsvRow(this.view[k]).join('\t'));
  var blob=new Blob([lines.join('\n')+'\n'],{type:'text/tab-separated-values'}),a=document.createElement('a');
  a.href=URL.createObjectURL(blob);a.download=(D.meta.sample||'report')+'_'+S.fileName+'.tsv';document.body.appendChild(a);a.click();
  setTimeout(function(){URL.revokeObjectURL(a.href);a.remove();},1000);};

function chromOptions(){return '<option value="">all chromosomes</option>'+D.chroms.map(function(c,i){return '<option value="'+i+'">'+esc(c[0])+'</option>';}).join('');}
function typeBoxes(prefix,which){return which.map(function(t){return '<label><input type="checkbox" data-name="'+prefix+t+'" checked> '+TYPE_NAME[t]+'</label>';}).join(' ');}
var COORD=/^([^\s:]+):([\d,]+)(?:\s*-\s*([\d,]+))?$/;
function parseSearch(q){q=q.trim();if(!q)return null;var m=COORD.exec(q);
  if(m){var c=resolveChrom(m[1]);if(c>=0){var s=parseInt(m[2].replace(/,/g,''),10),e=m[3]?parseInt(m[3].replace(/,/g,''),10):s;return {coord:true,c:c,s:m[3]?s:s-500,e:m[3]?e:e+500};}}
  return {coord:false,t:q.toLowerCase()};}
function labelMask(t){var m=new Uint8Array(D.labels.length);for(var k=1;k<D.labels.length;k++)if(D.labels[k].toLowerCase().indexOf(t)>=0)m[k]=1;return m;}
function num(v){var x=parseFloat(v);return isNaN(x)?null:x;}

function svSpec(){
  var cols=[
    {name:'id',w:200,key:function(i){return SV.id[i];},html:function(i){return esc(SV.id[i]);}},
    {name:'type',w:110,key:function(i){return SV.ty[i];},html:function(i){return '<span style="color:'+TYPE_COL[SV.ty[i]]+'">&#9632;</span> '+TYPE_NAME[SV.ty[i]];}},
    {name:'layer',w:90,key:function(i){return SV.ly[i];},html:function(i){return LAYER_NAME[SV.ly[i]];}},
    {name:'breakend 1',w:190,key:function(i){return SV.c1[i]*1e10+SV.p1[i];},html:function(i){return esc(chromName(SV.c1[i]))+':'+fi(SV.p1[i])+' '+SV.s1.charAt(i);}},
    {name:'breakend 2',w:190,key:function(i){return SV.c2[i]*1e10+SV.p2[i];},html:function(i){return esc(chromName(SV.c2[i]))+':'+fi(SV.p2[i])+' '+SV.s2.charAt(i);}},
    {name:'size (bp)',w:100,right:true,desc:true,key:function(i){return SV.sz[i];},html:function(i){return SV.sz[i]>=0?fi(SV.sz[i]):'';}},
    {name:'support',w:80,right:true,desc:true,key:function(i){return SV.su[i];},html:function(i){return SV.su[i]>=0?fi(SV.su[i]):'';}},
    {name:'score',w:70,right:true,desc:true,key:function(i){return SV.score[i]===null?-1e9:SV.score[i];},html:function(i){return SV.score[i]===null?'':SV.score[i];}},
    {name:'gene',w:200,key:function(i){return D.labels[SV.g1[i]]+D.labels[SV.g2[i]];},html:function(i){var a=D.labels[SV.g1[i]],b=D.labels[SV.g2[i]];return esc(a&&b&&a!==b?a+' ; '+b:(a||b));}},
    {name:'PDF',w:200,key:function(i){return SV.pg[i]>0?SV.pg[i]:1e9+(1-SV.sh[i]);},html:function(i){return SV.pg[i]>0?pageLink(SV.pg[i]):(SV.sh[i]?'genome pages':'<span class="dim">'+esc(D.reasons[SV.rs[i]]||'')+'</span>');}}
  ];
  var tsvHeader=['id','chrom1','pos1','side1','chrom2','pos2','side2','type','layer','size','support','score','gene1','gene_distance1','gene2','gene_distance2','shown_genome','event_page','hidden_reason'];
  return {n:nsv,cols:cols,defaultSort:9,fileName:'structural_events_filtered',tsvHeader:tsvHeader,
    tsvRow:function(i){return [SV.id[i],chromName(SV.c1[i]),SV.p1[i],SV.s1.charAt(i),chromName(SV.c2[i]),SV.p2[i],SV.s2.charAt(i),TYPE_NAME[SV.ty[i]],LAYER_NAME[SV.ly[i]],SV.sz[i]>=0?SV.sz[i]:'NA',SV.su[i]>=0?SV.su[i]:'NA',SV.score[i]===null?'NA':SV.score[i],D.labels[SV.g1[i]]||'.',SV.d1[i]<0?'.':SV.d1[i],D.labels[SV.g2[i]]||'.',SV.d2[i]<0?'.':SV.d2[i],SV.sh[i]?'yes':'no',SV.pg[i]>0?SV.pg[i]:'.',SV.sh[i]?'.':(D.reasons[SV.rs[i]]||'not_shown')];},
    filterHtml:function(t){t.bar.innerHTML='<input type="text" data-name="q" placeholder="search id, gene, chr13:28,600,000-28,620,000" size="38"> '+
      '<span>'+typeBoxes('t',[0,1,2,3,4,5])+'</span> <span>'+LAYER_NAME.map(function(l,k){return '<label><input type="checkbox" data-name="l'+k+'" checked> '+l+'</label>';}).join(' ')+'</span> '+
      '<label>chromosome <select data-name="chr">'+chromOptions()+'</select></label> <label>min length <input type="number" data-name="minlen" min="0" step="1000"></label> <label>min support <input type="number" data-name="minsup" min="0"></label> '+
      '<label><input type="checkbox" data-name="hide"> hide excluded and low confidence</label> <label><input type="checkbox" data-name="pdf"> only events shown in the PDF</label>';},
    makePredicate:function(f){var q=parseSearch(f.q||''),mask=q&&!q.coord?labelMask(q.t):null,minlen=num(f.minlen),minsup=num(f.minsup),chr=f.chr===''||f.chr===undefined?-1:+f.chr;
      var tOK=[],lOK=[];for(var k=0;k<6;k++)tOK[k]=f['t'+k]!==false;for(k=0;k<3;k++)lOK[k]=f['l'+k]!==false;
      var hiddenReasons={};D.reasons.forEach(function(r,k){if(r==='excluded_region'||r==='low_confidence'||r==='chromosome_not_in_matrix')hiddenReasons[k]=1;});
      return function(i){
        if(!tOK[SV.ty[i]]||!lOK[SV.ly[i]])return false;
        if(chr>=0&&SV.c1[i]!==chr&&SV.c2[i]!==chr)return false;
        if(minlen!==null&&!(SV.sz[i]>=minlen||SV.c1[i]!==SV.c2[i]))return false;
        if(minsup!==null&&!(SV.su[i]>=minsup))return false;
        if(f.hide&&(hiddenReasons[SV.rs[i]]||SV.cf[i]))return false;
        if(f.pdf&&!SV.sh[i])return false;
        if(q){if(q.coord){var a=SV.c1[i]===q.c&&SV.p1[i]>=q.s&&SV.p1[i]<=q.e,b=SV.c2[i]===q.c&&SV.p2[i]>=q.s&&SV.p2[i]<=q.e;if(!a&&!b)return false;}
          else{var hit=SV.id[i].toLowerCase().indexOf(q.t)>=0||mask[SV.g1[i]]||mask[SV.g2[i]]||chromName(SV.c1[i]).toLowerCase()===q.t||chromName(SV.c2[i]).toLowerCase()===q.t||TYPE_NAME[SV.ty[i]].indexOf(q.t)===0;if(!hit)return false;}}
        return true;};}};
}
function smSpec(){
  var tierName=['ITD-like','AF above 0','AF 0 or flagged'];
  var cols=[
    {name:'rank',w:70,right:true,key:function(i){return SM.rk[i]>0?SM.rk[i]:1e9;},html:function(i){return SM.rk[i]>0?fi(SM.rk[i]):'NA';}},
    {name:'position',w:190,key:function(i){return smChr[i]*1e10+smPos[i];},html:function(i){return esc(chromName(smChr[i]))+':'+fi(smPos[i]);}},
    {name:'type',w:120,key:function(i){return SM.ty[i];},html:function(i){return '<span style="color:'+TYPE_COL[SM.ty[i]]+'">&#9632;</span> '+TYPE_NAME[SM.ty[i]];}},
    {name:'length (bp)',w:90,right:true,desc:true,key:function(i){return SM.len[i];},html:function(i){return fi(SM.len[i]);}},
    {name:'support',w:80,right:true,desc:true,key:function(i){return SM.su[i];},html:function(i){return SM.su[i]>=0?fi(SM.su[i]):'';}},
    {name:'AF',w:60,right:true,desc:true,key:function(i){return SM.af[i];},html:function(i){return SM.af[i]>=0?(SM.af[i]/1000).toFixed(3):'';}},
    {name:'tier',w:120,key:function(i){return SM.tr[i];},html:function(i){return tierName[SM.tr[i]];}},
    {name:'gene',w:170,key:function(i){return D.labels[SM.g[i]];},html:function(i){return esc(D.labels[SM.g[i]]);}},
    {name:'flag',w:130,key:function(i){return D.flags[SM.fg[i]];},html:function(i){return esc(D.flags[SM.fg[i]]);}},
    {name:'PDF',w:200,key:function(i){return SM.pg[i]>0?SM.pg[i]:1e9+((SM.fl[i]&2)?0:1);},html:function(i){return SM.pg[i]>0?pageLink(SM.pg[i]):((SM.fl[i]&2)?'genome pages':'<span class="dim">'+esc(D.reasons[SM.rs[i]]||'')+'</span>');}}
  ];
  var tsvHeader=['rank','tier','chrom','start0','type','length','support','af','gene','gene_distance','flag','shown_genome','event_page','hidden_reason'];
  return {n:nsm,cols:cols,defaultSort:0,fileName:'small_variants_filtered',tsvHeader:tsvHeader,
    tsvRow:function(i){return [SM.rk[i]>0?SM.rk[i]:'NA',['itd_like','af_positive','low_confidence'][SM.tr[i]],chromName(smChr[i]),smPos[i],TYPE_NAME[SM.ty[i]],SM.len[i],SM.su[i]>=0?SM.su[i]:'NA',SM.af[i]>=0?(SM.af[i]/1000).toFixed(3):'NA',D.labels[SM.g[i]]||'.',SM.d[i]<0?'.':SM.d[i],D.flags[SM.fg[i]],(SM.fl[i]&2)?'yes':'no',SM.pg[i]>0?SM.pg[i]:'.',(SM.fl[i]&2)?'.':(D.reasons[SM.rs[i]]||'not_shown')];},
    filterHtml:function(t){t.bar.innerHTML='<input type="text" data-name="q" placeholder="search gene, chr13:28,608,000-28,609,000" size="38"> '+
      '<span>'+typeBoxes('t',[1,2,4,5])+'</span> <label>chromosome <select data-name="chr">'+chromOptions()+'</select></label> '+
      '<label>min length <input type="number" data-name="minlen" min="0" step="1"></label> <label>min support <input type="number" data-name="minsup" min="0"></label> <label>min AF <input type="number" data-name="minaf" min="0" max="1" step="0.05"></label> '+
      '<label><input type="checkbox" data-name="hide"> hide excluded and low confidence</label> <label><input type="checkbox" data-name="itd"> ITD-like only</label> <label><input type="checkbox" data-name="pdf"> only variants shown in the PDF</label>';},
    makePredicate:function(f){var q=parseSearch(f.q||''),mask=q&&!q.coord?labelMask(q.t):null,minlen=num(f.minlen),minsup=num(f.minsup),minaf=num(f.minaf),chr=f.chr===''||f.chr===undefined?-1:+f.chr;
      var tOK=[];for(var k=0;k<6;k++)tOK[k]=f['t'+k]!==false;
      var flagMask=null;if(q&&!q.coord){flagMask=new Uint8Array(D.flags.length);D.flags.forEach(function(s,k){if(s.toLowerCase().indexOf(q.t)>=0)flagMask[k]=1;});}
      return function(i){
        if(!tOK[SM.ty[i]])return false;
        if(chr>=0&&smChr[i]!==chr)return false;
        if(minlen!==null&&SM.len[i]<minlen)return false;
        if(minsup!==null&&!(SM.su[i]>=minsup))return false;
        if(minaf!==null&&!(SM.af[i]>=minaf*1000))return false;
        if(f.hide&&(SM.fl[i]&5))return false;
        if(f.itd&&SM.tr[i]!==0)return false;
        if(f.pdf&&!(SM.fl[i]&2))return false;
        if(q){if(q.coord){if(smChr[i]!==q.c||smPos[i]>q.e||smPos[i]+SM.len[i]<q.s)return false;}
          else{var hit=mask[SM.g[i]]||flagMask[SM.fg[i]]||chromName(smChr[i]).toLowerCase()===q.t||TYPE_NAME[SM.ty[i]].indexOf(q.t)===0;if(!hit)return false;}}
        return true;};}};
}

/* ---- selection ---- */
function showTab(k){tables.sv.pane.style.display=k==='sv'?'':'none';if(tables.sm)tables.sm.pane.style.display=k==='sm'?'':'none';
  $('tabsv').className=k==='sv'?'on':'';$('tabsm').className=k==='sm'?'on':'';var t=tables[k];if(t)t.render();}
function select(kind,i,fromBrowser,fromTable){sel={kind:kind,i:i};details();
  if(kind==='sv'||kind==='sm'){var t=tables[kind];if(t){if(fromBrowser||!fromTable){showTab(kind);}var ok=t.scrollTo(i);if(!ok&&fromBrowser)$('status').textContent='not in the current filter of the table';t.render();}}
  if(fromTable){if(kind==='sv'){var c1=SV.c1[i],c2=SV.c2[i];if(c1===c2){var s=SV.p1[i],e=SV.p2[i],pad=Math.max(1000,(e-s)*0.15);if(e-s<=8e6)setView(c1,Math.max(0,s-pad),e+pad);else jumpPos(c1,s);}else jumpPos(c1,SV.p1[i]);}
    else if(kind==='sm'){var l=Math.max(60,SM.len[i]*8);setView(smChr[i],Math.max(0,smPos[i]-l/2),smPos[i]+l*1.5);}}
  schedule();}

$('tabsv').onclick=function(){showTab('sv');};$('tabsm').onclick=function(){if(tables.sm)showTab('sm');};
mkTable('sv');
if(D.counts.haveSmall||nsm>0)mkTable('sm');else $('tabsm').style.display='none';
showTab('sv');
resize();
})();
)JS";
}

}  // namespace detail

inline std::string html_head(const std::string& title) {
    std::string safe;
    for (const char c : title) {
        if (c == '<') {
            safe += "&lt;";
        } else if (c == '&') {
            safe += "&amp;";
        } else {
            safe += c;
        }
    }
    return std::string("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n"
                       "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n<title>hicPlotStructuralVariants report ") +
           safe + "</title>\n<style>" + detail::style() + "</style>\n</head>\n<body>\n" + detail::body() +
           "<script id=\"hicplotstructuralvariants-data\" type=\"application/json\">";
}

inline std::string html_tail() {
    return std::string("</script>\n<script>") + detail::script() + "</script>\n</body>\n</html>\n";
}

}  // namespace hicx_report

#endif
