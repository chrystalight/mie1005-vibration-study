/* MIE1005 study site — shared engine.
   Pure numerics (bisection, Jacobi eig, generalized eig) are defined first and are
   node-testable (exported via module.exports). DOM/animation/quiz code is guarded by
   `typeof document`. Every number the pages show is COMPUTED here, never hard-coded. */
(function(root){
'use strict';

/* ============================== NUMERICS ============================== */
function bisection(f,a,b,tol){
  tol=tol||1e-12; var fa=f(a), fb=f(b);
  if(fa===0)return a; if(fb===0)return b;
  if(fa*fb>0)return NaN;
  for(var i=0;i<200;i++){
    var m=0.5*(a+b), fm=f(m);
    if(fm===0||(b-a)<tol)return m;
    if(fa*fm<0){b=m;fb=fm;}else{a=m;fa=fm;}
  }
  return 0.5*(a+b);
}
/* scan [lo,hi] for sign changes, refine each with bisection; returns sorted roots */
function findRoots(f,lo,hi,steps){
  steps=steps||2000; var roots=[], prev=f(lo), px=lo, dx=(hi-lo)/steps;
  for(var i=1;i<=steps;i++){
    var x=lo+i*dx, cur=f(x);
    // guard against poles (e.g. tan asymptotes): a true root has values of comparable, small magnitude
    if(isFinite(prev)&&isFinite(cur)&&prev*cur<0&&Math.abs(cur-prev)<1e6){
      var r=bisection(f,px,x);
      if(isFinite(r)&&(!roots.length||Math.abs(r-roots[roots.length-1])>1e-6))roots.push(r);
    }
    prev=cur; px=x;
  }
  return roots;
}
function eye(n){var A=[];for(var i=0;i<n;i++){A.push([]);for(var j=0;j<n;j++)A[i].push(i===j?1:0);}return A;}
/* Jacobi eigenvalue method for a real symmetric matrix. Returns {val:[], vec:[[]]} (vec columns). */
function jacobi(Ain){
  // Classic cyclic Jacobi (Numerical Recipes rotation) for real symmetric A.
  var n=Ain.length, A=Ain.map(function(r){return r.slice();}), V=eye(n), i,p,q;
  for(var sweep=0;sweep<100;sweep++){
    var off=0;
    for(p=0;p<n;p++)for(q=p+1;q<n;q++)off+=A[p][q]*A[p][q];
    if(off<1e-28)break;
    for(p=0;p<n;p++)for(q=p+1;q<n;q++){
      var apq=A[p][q]; if(Math.abs(apq)<1e-300)continue;
      var theta=(A[q][q]-A[p][p])/(2*apq);
      var t=(theta>=0?1:-1)/(Math.abs(theta)+Math.sqrt(theta*theta+1));
      var c=1/Math.sqrt(t*t+1), s=t*c, tau=s/(1+c);
      A[p][p]-=t*apq; A[q][q]+=t*apq; A[p][q]=A[q][p]=0;
      for(i=0;i<n;i++){ if(i===p||i===q)continue;
        var aip=A[i][p], aiq=A[i][q];
        A[i][p]=A[p][i]=aip - s*(aiq + tau*aip);
        A[i][q]=A[q][i]=aiq + s*(aip - tau*aiq);
      }
      for(i=0;i<n;i++){ var vip=V[i][p], viq=V[i][q];
        V[i][p]=vip - s*(viq + tau*vip);
        V[i][q]=viq + s*(vip - tau*viq);
      }
    }
  }
  var val=[];for(i=0;i<n;i++)val.push(A[i][i]);
  return {val:val, vec:V};
}
function cholesky(M){ // lower L with M=L L^T
  var n=M.length, L=[];for(var i=0;i<n;i++){L.push(new Array(n).fill(0));}
  for(i=0;i<n;i++)for(var j=0;j<=i;j++){
    var sum=M[i][j];for(var k=0;k<j;k++)sum-=L[i][k]*L[j][k];
    if(i===j)L[i][j]=Math.sqrt(Math.max(sum,1e-300)); else L[i][j]=sum/L[j][j];
  }
  return L;
}
function fsolve(L,b){ // solve L y = b (lower)
  var n=L.length,y=new Array(n);
  for(var i=0;i<n;i++){var s=b[i];for(var k=0;k<i;k++)s-=L[i][k]*y[k];y[i]=s/L[i][i];}return y;
}
function bsolveT(L,b){ // solve L^T x = b (L lower -> L^T upper)
  var n=L.length,x=new Array(n);
  for(var i=n-1;i>=0;i--){var s=b[i];for(var k=i+1;k<n;k++)s-=L[k][i]*x[k];x[i]=s/L[i][i];}return x;
}
/* Generalized symmetric-definite eigenproblem K v = lambda M v (M SPD).
   Returns {val:[asc], vec:[columns], omega:[sqrt(val) asc]} */
function geneig(K,M){
  var n=K.length, L=cholesky(M), i,j;
  // C = L^-1 K L^-T.  Step 1: Y = L^-1 K (forward-solve each column of K).
  var Y=[];for(i=0;i<n;i++)Y.push(new Array(n));
  for(j=0;j<n;j++){var col=fsolve(L,K.map(function(r){return r[j];}));for(i=0;i<n;i++)Y[i][j]=col[i];}
  // Step 2: C = Y L^-T. Since C^T = L^-1 Y^T, solve L against each ROW of Y; that row becomes a row of C.
  var C=[];for(i=0;i<n;i++)C.push(new Array(n));
  for(j=0;j<n;j++){var zc=fsolve(L,Y[j]);for(i=0;i<n;i++)C[j][i]=zc[i];}
  for(i=0;i<n;i++)for(j=i+1;j<n;j++){var a=0.5*(C[i][j]+C[j][i]);C[i][j]=C[j][i]=a;} // symmetrize
  var e=jacobi(C);
  var idx=e.val.map(function(v,k){return k;}).sort(function(a,b){return e.val[a]-e.val[b];});
  var val=[],vec=[],omega=[];
  idx.forEach(function(k){
    val.push(e.val[k]);
    omega.push(Math.sqrt(Math.max(e.val[k],0)));
    var y=e.vec.map(function(r){return r[k];});       // eigenvector of C
    var v=bsolveT(L,y);                                // back to generalized: v=L^-T y
    var nrm=Math.hypot.apply(null,v)||1; vec.push(v.map(function(t){return t/nrm;}));
  });
  return {val:val, vec:vec, omega:omega};
}
/* delete rows & cols listed in `drop` from a square matrix */
function reduce(A,drop){
  var keep=A.map(function(_,i){return i;}).filter(function(i){return drop.indexOf(i)<0;});
  return keep.map(function(i){return keep.map(function(j){return A[i][j];});});
}

var NUM={bisection:bisection,findRoots:findRoots,jacobi:jacobi,cholesky:cholesky,geneig:geneig,reduce:reduce,eye:eye};
if(typeof module!=='undefined'&&module.exports){module.exports=NUM;}

/* ============================== DOM / UI ============================== */
if(typeof document==='undefined'){return;}

var BLOCKS=[
  {n:1,file:'block1.html',title:'Strings & the wave equation',sec:'Inman §6.1–6.2',min:12},
  {n:2,file:'block2.html',title:'Bars & shafts',sec:'§6.3–6.4',min:12},
  {n:3,file:'block3.html',title:'Euler–Bernoulli beams',sec:'§6.5',min:14},
  {n:4,file:'block4.html',title:'Damping & forced response',sec:'§6.7–6.8',min:14},
  {n:5,file:'block5.html',title:'FEM for bars',sec:'§8.1–8.2, 8.4',min:16},
  {n:6,file:'block6.html',title:'FEM for beams',sec:'§8.3',min:14},
  {n:7,file:'block7.html',title:'Membranes & Timoshenko',sec:'§6.6 (skim)',min:10}
];
var $=function(id){return document.getElementById(id);};
var PI=Math.PI;
var reduced=matchMedia('(prefers-reduced-motion: reduce)').matches;

/* ---- progress (localStorage, guarded) ---- */
function pget(n){try{return JSON.parse(localStorage.getItem('mie1005:b'+n))||{solved:[],total:0};}catch(e){return {solved:[],total:0};}}
function pset(n,o){try{localStorage.setItem('mie1005:b'+n,JSON.stringify(o));}catch(e){}}
function pdone(n){var p=pget(n);return p.total>0&&p.solved.length>=p.total;}

/* ---- colour probe (reads CSS vars live, tracks theme + system changes) ---- */
var col={};
function readColors(){
  var p=$('vib-probe'); if(!p){p=document.createElement('span');p.id='vib-probe';p.style.cssText='position:absolute;width:0;height:0;overflow:hidden';p.setAttribute('aria-hidden','true');document.body.appendChild(p);}
  ['ink','muted','cobalt','red','line','green','bg','zone','amber'].forEach(function(k){p.style.color='var(--'+k+')';col[k]=getComputedStyle(p).color;});
}

/* ---- canvas helpers ---- */
function fit(c){var r=c.getBoundingClientRect(),d=window.devicePixelRatio||1,w=Math.max(1,Math.round(r.width*d)),h=Math.max(1,Math.round(r.height*d));if(c.width!==w||c.height!==h){c.width=w;c.height=h;}var x=c.getContext('2d');x.setTransform(d,0,0,d,0,0);x.clearRect(0,0,r.width,r.height);return {x:x,W:r.width,H:r.height};}
function curve(x,m,W,y0,amp,f,color,lw,dash){x.save();x.strokeStyle=color;x.lineWidth=lw;x.lineJoin='round';x.setLineDash(dash||[]);x.beginPath();for(var i=0;i<=240;i++){var u=i/240,X=m+u*(W-2*m),Y=y0-amp*f(u);i?x.lineTo(X,Y):x.moveTo(X,Y);}x.stroke();x.restore();}
function arrow(x,x1,y1,x2,y2,color,lw){var dx=x2-x1,dy=y2-y1,L=Math.hypot(dx,dy);if(L<3)return;x.save();x.strokeStyle=color;x.fillStyle=color;x.lineWidth=lw;x.beginPath();x.moveTo(x1,y1);x.lineTo(x2,y2);x.stroke();var ux=dx/L,uy=dy/L,h=Math.min(10,L*.6);x.beginPath();x.moveTo(x2,y2);x.lineTo(x2-ux*h-uy*h*.55,y2-uy*h+ux*h*.55);x.lineTo(x2-ux*h+uy*h*.55,y2-uy*h-ux*h*.55);x.closePath();x.fill();x.restore();}
function wall(x,px,y0,side,half){half=half||30;x.save();x.strokeStyle=col.ink;x.lineWidth=3;x.beginPath();x.moveTo(px,y0-half);x.lineTo(px,y0+half);x.stroke();x.lineWidth=1.5;var k,n=Math.floor(half*2/10);for(k=0;k<n;k++){var yy=y0-half+4+k*10;x.beginPath();x.moveTo(px,yy);x.lineTo(px+side*9,yy+8);x.stroke();}x.restore();}
function base(x,m,W,y0){x.save();x.strokeStyle=col.line;x.lineWidth=1.5;x.setLineDash([5,6]);x.beginPath();x.moveTo(m,y0);x.lineTo(W-m,y0);x.stroke();x.restore();}
function label(x,t,px,py,color,align){x.save();x.font='13px Inter, system-ui, sans-serif';x.fillStyle=color||col.muted;x.textAlign=align||'center';x.fillText(t,px,py);x.restore();}
function dot(x,px,py,r,color){x.save();x.fillStyle=color;x.beginPath();x.arc(px,py,r,0,2*PI);x.fill();x.restore();}

/* ---- mini-chart: map data coords -> pixels, draw axes, plot functions ---- */
function mapper(box,range){
  var sx=function(v){return box.x+(v-range.xmin)/(range.xmax-range.xmin)*box.w;};
  var sy=function(v){return box.y+box.h-(v-range.ymin)/(range.ymax-range.ymin)*box.h;};
  return {sx:sx,sy:sy,box:box,range:range};
}
function axes(x,mp,o){o=o||{};var b=mp.box,r=mp.range;x.save();
  x.strokeStyle=col.line;x.lineWidth=1;x.strokeRect(b.x,b.y,b.w,b.h);
  // zero lines
  if(r.ymin<0&&r.ymax>0){x.strokeStyle=col.line;x.setLineDash([4,4]);x.beginPath();x.moveTo(b.x,mp.sy(0));x.lineTo(b.x+b.w,mp.sy(0));x.stroke();x.setLineDash([]);}
  if(r.xmin<0&&r.xmax>0){x.beginPath();x.setLineDash([4,4]);x.moveTo(mp.sx(0),b.y);x.lineTo(mp.sx(0),b.y+b.h);x.stroke();x.setLineDash([]);}
  if(o.xlabel)label(x,o.xlabel,b.x+b.w/2,b.y+b.h+22,col.muted);
  if(o.ylabel)label(x,o.ylabel,b.x,b.y-10,col.muted,'left');
  x.restore();
}
function plotfn(x,mp,f,color,lw,dash){var b=mp.box,r=mp.range;x.save();x.strokeStyle=color;x.lineWidth=lw||2;x.setLineDash(dash||[]);x.lineJoin='round';x.beginPath();var started=false;for(var i=0;i<=360;i++){var vx=r.xmin+(r.xmax-r.xmin)*i/360,vy=f(vx);if(!isFinite(vy)){started=false;continue;}var py=mp.sy(vy);if(py<b.y-2000||py>b.y+b.h+2000){started=false;continue;}var px=mp.sx(vx);if(started)x.lineTo(px,py);else{x.moveTo(px,py);started=true;}}x.stroke();x.restore();}
function mark(x,mp,vx,vy,color,txt){var px=mp.sx(vx),py=mp.sy(vy);dot(x,px,py,4.5,color);if(txt)label(x,txt,px,py-10,color);}

/* ---- single animation loop ---- */
var drawers=[], T=0, running=!reduced, last=(typeof performance!=='undefined'?performance.now():0);
function frame(now){var dt=Math.min(.05,(now-last)/1000);last=now;if(running)T+=dt;for(var i=0;i<drawers.length;i++){try{drawers[i](T);}catch(e){}}requestAnimationFrame(frame);}
function anim(fn){drawers.push(fn);}
function setRunning(b){running=b;document.querySelectorAll('[data-pause]').forEach(syncPause);}
function syncPause(btn){btn.textContent=running?'Pause':'Play';btn.setAttribute('aria-pressed',String(!running));}
function wirePause(btn){if(!btn)return;btn.setAttribute('data-pause','');syncPause(btn);btn.addEventListener('click',function(){setRunning(!running);});}

/* ---- nav + pager + theme ---- */
function buildNav(current){
  var nav=$('nav'); if(!nav)return;
  var h='<div class="nav-in"><a class="home'+(current===0?'" aria-current="page"':'"')+' href="index.html">● Vibrations</a>';
  BLOCKS.forEach(function(b){
    var done=pdone(b.n)?'<span class="ck">✓</span>':'';
    h+='<a href="'+b.file+'"'+(current===b.n?' aria-current="page"':'')+'>'+b.n+done+'</a>';
  });
  h+='<span class="sp"></span><button class="theme" id="themeBtn" title="Toggle light / dark" aria-label="Toggle colour theme">◐</button></div>';
  nav.innerHTML=h;
  var tb=$('themeBtn');
  tb.addEventListener('click',function(){
    var cur=document.documentElement.getAttribute('data-theme');
    var next=cur==='dark'?'light':cur==='light'?'':'dark';
    if(next)document.documentElement.setAttribute('data-theme',next);else document.documentElement.removeAttribute('data-theme');
    try{localStorage.setItem('mie1005:theme',next);}catch(e){}
    setTimeout(readColors,0);
  });
}
function buildPager(current){
  var el=$('pager'); if(!el||current===0)return;
  var prev=BLOCKS[current-2], next=BLOCKS[current];
  var h='';
  h+= prev?'<a class="pv" href="'+prev.file+'"><small>← Previous</small><b>'+prev.n+'. '+prev.title+'</b></a>'
          :'<a class="pv" href="index.html"><small>←</small><b>Home</b></a>';
  h+= next?'<a class="nx" href="'+next.file+'"><small>Next →</small><b>'+next.n+'. '+next.title+'</b></a>'
          :'<a class="nx" href="index.html"><small>Done →</small><b>Back to home</b></a>';
  el.innerHTML=h;
}
function applyStoredTheme(){try{var t=localStorage.getItem('mie1005:theme');if(t)document.documentElement.setAttribute('data-theme',t);}catch(e){}}

/* ---- quiz engine ---- */
function quiz(elId, questions, blockN){
  var host=typeof elId==='string'?$(elId):elId; if(!host)return;
  var prog=pget(blockN); prog.total=questions.length; var solved=new Set(prog.solved||[]);
  var sc=document.createElement('div'); sc.className='score';
  function save(){prog.solved=Array.from(solved);pset(blockN,prog);}
  function refresh(){sc.innerHTML='Score <b>'+solved.size+' / '+questions.length+'</b>'+(solved.size===questions.length?' &nbsp;✓ block complete':'');}
  questions.forEach(function(q,qi){
    var card=document.createElement('div'); card.className='q';
    var stem=document.createElement('p'); stem.className='stem'; stem.innerHTML=(qi+1)+'. '+q.q; card.appendChild(stem);
    var opts=document.createElement('div'); opts.className='opts';
    var fb=document.createElement('div'); fb.className='fb';
    var btns=[];
    q.opts.forEach(function(text,oi){
      var b=document.createElement('button'); b.className='opt'; b.type='button';
      b.innerHTML='<span class="tag">'+'ABCDEF'[oi]+'</span><span>'+text+'</span>'; btns.push(b);
      b.addEventListener('click',function(){
        if(solved.has(qi))return;
        if(oi===q.correct){
          b.classList.add('correct'); b.disabled=true;
          btns.forEach(function(bb){if(bb!==b)bb.disabled=true;});
          fb.className='fb show good'; fb.innerHTML='<b>Correct.</b> '+(q.why?q.why[oi]:''); renderMath(fb);
          solved.add(qi); save(); refresh();
        }else{
          b.classList.add('wrong'); b.disabled=true;
          fb.className='fb show bad'; fb.innerHTML='<b>Not quite.</b> '+(q.why?q.why[oi]:'')+' <span class="note" style="display:inline">Try again.</span>'; renderMath(fb);
        }
      });
      opts.appendChild(b);
    });
    card.appendChild(opts); card.appendChild(fb); host.appendChild(card);
  });
  host.appendChild(sc); refresh();
}

/* ---- KaTeX helpers ---- */
function renderMath(root){
  if(typeof window.renderMathInElement!=='function')return;
  try{window.renderMathInElement(root||document.body,{delimiters:[
    {left:'$$',right:'$$',display:true},
    {left:'\\[',right:'\\]',display:true},
    {left:'\\(',right:'\\)',display:false}
  ],throwOnError:false});}catch(e){}
}
// render a single LaTeX string into an element (for JS-updated readouts), with text fallback
function tex(el,latex,fallback){
  if(typeof el==='string')el=$(el); if(!el)return;
  if(window.katex){try{window.katex.render(latex,el,{throwOnError:false,displayMode:false});return;}catch(e){}}
  el.textContent=(fallback!=null?fallback:latex);
}

/* ---- ready queue: runs after DOMContentLoaded AND deferred KaTeX have loaded ---- */
var readyQ=[];
function ready(fn){readyQ.push(fn);}

/* ---- boot ---- */
applyStoredTheme();
document.addEventListener('DOMContentLoaded',function(){
  readColors();
  var cur=typeof window.PAGE==='number'?window.PAGE:0;
  buildNav(cur); buildPager(cur);
  renderMath(document.body);
  readyQ.forEach(function(f){try{f();}catch(e){}});
  var mo=new MutationObserver(readColors); mo.observe(document.documentElement,{attributes:true,attributeFilter:['data-theme']});
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change',function(){setTimeout(readColors,0);});
  requestAnimationFrame(frame);
});

/* expose */
root.VIB={bisection:bisection,findRoots:findRoots,jacobi:jacobi,geneig:geneig,reduce:reduce,eye:eye,
  $:$,PI:PI,col:col,reduced:reduced,fit:fit,curve:curve,arrow:arrow,wall:wall,base:base,label:label,dot:dot,
  mapper:mapper,axes:axes,plotfn:plotfn,mark:mark,anim:anim,time:function(){return T;},isRunning:function(){return running;},
  wirePause:wirePause,quiz:quiz,BLOCKS:BLOCKS,pdone:pdone,pget:pget,tex:tex,renderMath:renderMath,ready:ready};
})(typeof window!=='undefined'?window:this);
