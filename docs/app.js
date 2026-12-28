'use strict';
// 页面只从同源静态目录读取数据。切换视图会销毁旧画布，并屏蔽迟到的异步结果。
const $ = (q, root = document) => root.querySelector(q);
const $$ = (q, root = document) => [...root.querySelectorAll(q)];
// 页面中的计数都是非负整数。千位分组只处理十进制数字，避免首帧初始化区域格式库。
const fmt = n => String(n).replace(/\B(?=(\d{3})+(?!\d))/g,',');
const pct = (a,b) => (a*100/b).toFixed(2)+'%';
const sign = n => (n>0?'+':'') + n.toFixed(2).replace('-','−');
const safe = s => String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const paths = {
  cells:'<g fill="currentColor" stroke="none">'+[[5,15,2],[10,18,1.6],[9,11,2.1],[5,7,1.4],[13,6,1.7],[18,13,2.1],[15,17,1.2],[19,5,1.4],[14,10,1.2],[3,11,1]].map(([x,y,r])=>`<circle cx="${x}" cy="${y}" r="${r}"/>`).join('')+'</g>',
  compare:'<path d="M3 20h18M6 16V9m6 7V4m6 12v-5" stroke-width="2.5"/>',
  gene:'<path d="M4 3c0 14 16 4 16 18M20 3c0 14-16 4-16 18M5 6h14M5 18h14M8 9h6m-4 6h6"/>',
  space:'<path d="m12 2 9 5v10l-9 5-9-5V7zM3 7l9 5 9-5m-9 5v10M7.5 4.5l9 5m0-5-9 5"/>',
  chord:'<circle cx="12" cy="12" r="9"/><path d="M5 6q9 9 14 0M3 12q7 0 12 8M5 18q8-8 16-6"/>',
  info:'<circle cx="12" cy="12" r="9"/><path d="M12 11v5m0-9v.4"/>',
  github:'<path fill="currentColor" stroke="none" d="M12 1a11 11 0 0 0-3.48 21.44c.55.1.75-.24.75-.53v-2.07c-3.05.66-3.7-1.29-3.7-1.29-.5-1.28-1.22-1.62-1.22-1.62-1-.68.07-.67.07-.67 1.1.08 1.68 1.13 1.68 1.13.98 1.69 2.58 1.2 3.21.92.1-.72.38-1.2.7-1.48-2.44-.27-5-1.22-5-5.43 0-1.2.43-2.18 1.13-2.95-.11-.28-.49-1.4.11-2.91 0 0 .93-.3 3.03 1.12a10.55 10.55 0 0 1 5.51 0c2.1-1.42 3.03-1.12 3.03-1.12.61 1.51.23 2.63.11 2.91.71.77 1.14 1.75 1.14 2.95 0 4.22-2.57 5.15-5.02 5.42.4.34.74 1.01.74 2.04v3.05c0 .3.2.64.76.53A11 11 0 0 0 12 1Z"/>',
  external:'<path d="M6 18 18 6M7 6h11v11"/>',
  plus:'<path d="M5 12h14M12 5v14"/>',minus:'<path d="M5 12h14"/>',
  reset:'<path d="M3 9a9 9 0 1 1 .8 8M3 3v6h6"/>',
  save:'<path d="M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5"/>',
  close:'<path d="m6 6 12 12M18 6 6 18"/>',back:'<path d="m10 6-6 6 6 6m-6-6h16"/>',
  search:'<circle cx="10" cy="10" r="6.5"/><path d="m15 15 6 6"/>',
  mouse:'<rect x="5" y="2" width="14" height="20" rx="7"/><path d="M12 6v4"/>',
  up:'<path d="m5 12 7-7 7 7M12 5v14"/>', down:'<path d="m5 12 7 7 7-7M12 19V5"/>'
};
const icon = k=>`<svg aria-hidden="true" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">${paths[k]}</svg>`;
$$('[data-icon]').forEach(i=>i.outerHTML=icon(i.dataset.icon));
const tool = (key,text)=>`<button class="icon" data-act="${key}" aria-label="${text}" title="${text}">${icon(key)}</button>`;
const dot = color=>`<span class="dot" style="--dot:${color}"></span>`;
const sw = (label,on=true)=>`<label class="switch"><input type="checkbox" ${on?'checked':''}><span></span>${label}</label>`;
$('#about').onclick=()=>$('#guide').showModal();
$('#close').onclick=()=>$('#guide').close();
$('#guide').onclick=e=>{if(e.target===$('#guide')) $('#guide').close()};
const scene = $('#scene'), note = $('#note');
$('.skip').onclick=e=>{e.preventDefault();$('#content').focus()};
// 20D 统一用 query 表达可分享状态，同时继续解析 20B 的 hash 链接。
const mobile=()=>matchMedia('(max-width: 800px)').matches;
const pages=['atlas','gene','compare','space','chord'];
const presentMode=()=>new URLSearchParams(location.search).get('present')==='1';
const indexIn=(s,n)=>/^\d+$/.test(s)&&+s<n?+s:null;
function readRouteState(url=location){
  const q=new URLSearchParams(url.search),[key,raw='']=url.hash.slice(1).split('/');
  const view=pages.includes(key)?key:pages.includes(q.get('view'))?q.get('view'):'atlas';
  let gene=q.get('gene')||'',cluster=indexIn(q.get('cluster'),26),type=indexIn(q.get('type'),17);
  let mode=['cluster','origin'].includes(q.get('mode'))?q.get('mode'):'type';
  let origin=indexIn(q.get('origin'),2);
  // 链接显式指定的旧参数优先。普通导航则沿用已选的基因和簇。
  if(key==='gene'&&raw){
    try{gene=decodeURIComponent(raw)}catch{gene=raw}
  }
  if(key==='atlas'&&/^c\d+$/.test(raw)){cluster=indexIn(raw.slice(1),26);type=null;mode='cluster'}
  if((key==='atlas'&&/^t\d+$/.test(raw))||(['compare','space','chord'].includes(key)&&/^\d+$/.test(raw))){
    type=indexIn(raw.replace(/^t/,''),16);cluster=null;mode='type';
  }
  if(view==='gene'&&!gene)gene='FOXP3';
  return {view,gene,cluster,type,mode,origin};
}
function linkedState(state){
  if(state.cluster!=null&&atlas){
    const type=atlas.clusters[state.cluster].type;
    return {...state,type:type<0?null:type,origin:null};
  }
  return state;
}
function routeHref(next={}){
  const state=linkedState({...readRouteState(),...next});
  const q=new URLSearchParams();q.set('view',state.view);
  if(state.gene||state.view==='gene')q.set('gene',state.gene||'FOXP3');
  for(const key of ['cluster','type'])if(state[key]!=null)q.set(key,state[key]);
  if(state.mode!=='type')q.set('mode',state.mode);
  if(state.mode==='origin'&&state.origin!=null)q.set('origin',state.origin);
  return '?'+q.toString();
}
function syncNav(){
  for(const a of $$('nav [data-page],a.brand'))a.setAttribute('href',routeHref({view:a.dataset.page||'atlas'}));
}
function commitRoute(next={},reroute=true){
  const href=routeHref(next);
  if(href!==location.search+location.hash)history.pushState({},'',href);
  if(reroute)route();else{lastRoute=location.href;syncNav()}
}
function installRouteLinks(){
  document.addEventListener('click',e=>{
    if(e.defaultPrevented||e.button!==0||e.ctrlKey||e.metaKey||e.shiftKey||e.altKey)return;
    const a=e.target.closest('a[href]');
    if(!a||a.target||a.hasAttribute('download'))return;
    const url=new URL(a.href,location.href);
    if(url.origin!==location.origin||url.pathname!==location.pathname)return;
    if(!url.searchParams.has('view')&&!pages.includes(url.hash.slice(1).split('/')[0]))return;
    e.preventDefault();commitRoute(readRouteState(url));
  });
}
const narrativeRoot=$('#narrative'),narrativeCanvas=$('#narrative-canvas');
const narrativeKey='fushiproj.narrative.21b';
const narrativeReduced=matchMedia('(prefers-reduced-motion: reduce)');
let narrativeIndex=0,narrativeObserver,narrativeResize,narrativeAnimation=0,narrativeCenters,narrativeScrollLock=false,narrativeScrollUnlock=0;
const isDirectEntry=()=>Boolean((location.search||location.hash)&&!presentMode());
function narrativeWasSeen(){try{return localStorage.getItem(narrativeKey)==='1'}catch{return false}}
function rememberNarrative(){try{localStorage.setItem(narrativeKey,'1')}catch{/* 无持久存储时仍允许本次浏览继续。 */}}
function narrativeLabels(index){
  return [
    [['全图参照',50,47]],
    [['Treg ↑',54,40],['B 谱系 ↑',44,58]],
    [['NK / 细胞毒 T ↓',47,57]],
    [['B 谱系 → TLS 候选',54,45]],
    [['GSE131907',18,86],['GSE154826',50,86],['TCGA-LUAD',82,86]]
  ][index]||[];
}
function narrativeCentroids(){
  if(narrativeCenters||!cells)return narrativeCenters||{b:{x:.5,y:.5}};
  let bX=0,bY=0,bN=0;
  for(let i=0;i<cells.n;i++)if(cells.type[i]===4){bX+=cells.x[i];bY+=cells.y[i];bN++}
  narrativeCenters={b:{x:bN?bX/bN:.5,y:bN?bY/bN:.5}};
  return narrativeCenters;
}
function narrativePoint(index,i){
  const type=cells.type[i],cluster=cells.cluster[i];
  let x=cells.x[i],y=cells.y[i],alpha=.31;
  if(index===1)alpha=type===3?.94:.045;
  else if(index===2)alpha=cluster===3?.035:.3;
  else if(index===3){
    alpha=type===4?.94:.045;
    if(type===4){
      const b=narrativeCentroids().b;x=x*.56+b.x*.44;y=y*.56+b.y*.44;
    }
  }else if(index===4){
    const panel=i%3;x=.08+panel*.32+cells.x[i]*.24;y=.18+cells.y[i]*.62;alpha=.58;
  }
  return {x,y,alpha};
}
function narrativeRender(index=narrativeIndex,mix=1,from=index){
  if(!narrativeCanvas||!cells)return;
  const box=narrativeCanvas.getBoundingClientRect(),ratio=Math.min(devicePixelRatio||1,2);
  if(!box.width||!box.height)return;
  const w=Math.round(box.width*ratio),h=Math.round(box.height*ratio);
  if(narrativeCanvas.width!==w||narrativeCanvas.height!==h){narrativeCanvas.width=w;narrativeCanvas.height=h}
  const c=narrativeCanvas.getContext('2d'); if(!c)return;
  c.setTransform(ratio,0,0,ratio,0,0);c.clearRect(0,0,box.width,box.height);
  c.fillStyle='#f9fdfc';c.fillRect(0,0,box.width,box.height);
  const pad=Math.min(box.width,box.height)*.08;
  const sy=Math.min((box.width-2*pad)/cells.aspect,box.height-2*pad),sx=sy*cells.aspect;
  const px=i=>box.width/2+(cells.x[i]-.5)*sx;
  const py=i=>box.height/2+(cells.y[i]-.5)*sy;
  const radius=Math.max(.7,Math.min(2.1,box.width/520));
  const t=Math.max(0,Math.min(1,mix));
  for(let i=0;i<cells.n;i++){
    const type=cells.type[i],a=narrativePoint(from,i),b=narrativePoint(index,i);
    const x=a.x+(b.x-a.x)*t,y=a.y+(b.y-a.y)*t,alpha=a.alpha+(b.alpha-a.alpha)*t;
    c.globalAlpha=alpha;c.fillStyle=colors[type];c.beginPath();c.arc(box.width/2+(x-.5)*sx,box.height/2+(y-.5)*sy,radius,0,Math.PI*2);c.fill();
  }
  if(index===3&&t>.55){
    const b=narrativeCentroids().b,bx=box.width/2+(b.x-.5)*sx,by=box.height/2+(b.y-.5)*sy;
    c.globalAlpha=.28;c.strokeStyle='#008e86';c.lineWidth=2;c.setLineDash([5,5]);c.beginPath();c.ellipse(bx,by,Math.max(22,sx*.12),Math.max(18,sy*.1),-.2,0,Math.PI*2);c.stroke();c.setLineDash([]);
  }else if(index===4&&t>.55){
    c.globalAlpha=.55;c.strokeStyle='#8bbab355';c.lineWidth=1;
    for(const x of [.333,.666]){c.beginPath();c.moveTo(box.width*x,pad);c.lineTo(box.width*x,box.height-pad);c.stroke()}
  }
  c.globalAlpha=1;c.strokeStyle='#8bbab355';c.lineWidth=1;c.strokeRect(pad,pad,box.width-2*pad,box.height-2*pad);
  const ann=$('#narrative-annotation');ann.replaceChildren();
  for(const [text,left,top] of narrativeLabels(index)){const tag=document.createElement('span');tag.textContent=text;tag.style.left=left+'%';tag.style.top=top+'%';ann.append(tag)}
}
function updateNarrative(index){
  const previous=narrativeIndex;
  narrativeIndex=Math.max(0,Math.min(4,index));
  $$('#narrative [data-narrative-step]').forEach((b,i)=>{
    if(i===narrativeIndex)b.setAttribute('aria-current','step');else b.removeAttribute('aria-current');
  });
  $('#narrative-count').textContent=String(narrativeIndex+1);
  $$('.narrative-step',narrativeRoot).forEach((s,i)=>s.classList.toggle('is-active',i===narrativeIndex));
  cancelAnimationFrame(narrativeAnimation);narrativeAnimation=0;
  if(previous===narrativeIndex||narrativeReduced.matches){narrativeRender(narrativeIndex,1,previous);return}
  const started=performance.now(),duration=620;
  const frame=now=>{
    const p=Math.min(1,(now-started)/duration),e=p<.5?2*p*p:1-((-2*p+2)**2)/2;
    narrativeRender(narrativeIndex,e,previous);
    if(p<1)narrativeAnimation=requestAnimationFrame(frame);else narrativeAnimation=0;
  };
  narrativeAnimation=requestAnimationFrame(frame);
}
function applyPresentation(){
  document.body.classList.toggle('present',presentMode());
  if(narrativeRoot) narrativeRoot.dataset.present=presentMode()?'1':'0';
}
function narrativeJump(index){
  updateNarrative(index);
  const target=$$('.narrative-step',narrativeRoot)[narrativeIndex];
  if(!target)return;
  narrativeScrollLock=true;clearTimeout(narrativeScrollUnlock);
  const distance=Math.abs(target.getBoundingClientRect().top);
  target.scrollIntoView({behavior:narrativeReduced.matches?'auto':'smooth',block:'start'});
  narrativeScrollUnlock=setTimeout(()=>{narrativeScrollLock=false},narrativeReduced.matches?40:Math.min(2400,Math.max(760,Math.round(distance*.85)+700)));
}
function presentationKeydown(e){
  if(!presentMode()||!narrativeRoot||narrativeRoot.hidden)return;
  if(e.target.closest('input,textarea,select')||e.altKey||e.ctrlKey||e.metaKey)return;
  if(e.key==='ArrowRight'||e.key==='ArrowDown'){
    e.preventDefault();narrativeJump(Math.min(4,narrativeIndex+1));
  }else if(e.key==='ArrowLeft'||e.key==='ArrowUp'){
    e.preventDefault();narrativeJump(Math.max(0,narrativeIndex-1));
  }
}
applyPresentation();
window.addEventListener('keydown',presentationKeydown);
function openNarrative(requested=false){
  if(!narrativeRoot||!narrativeRoot.hidden||isDirectEntry()||(!requested&&!presentMode()&&narrativeWasSeen()))return;
  narrativeRoot.removeAttribute('hidden');narrativeRoot.setAttribute('aria-hidden','false');
  document.body.classList.add('narrative-open');
  updateNarrative(0);
  const steps=$$('.narrative-step',narrativeRoot);
  if('IntersectionObserver' in window){
    narrativeObserver?.disconnect();
    narrativeObserver=new IntersectionObserver(entries=>{
      const visible=entries.filter(e=>e.isIntersecting).sort((a,b)=>b.intersectionRatio-a.intersectionRatio)[0];
      if(!narrativeScrollLock&&visible&&visible.intersectionRatio>=.5&&+visible.target.dataset.narrativeIndex!==narrativeIndex)updateNarrative(+visible.target.dataset.narrativeIndex);
    },{root:null,rootMargin:'0px',threshold:[.5,.7]});
    steps.forEach(s=>narrativeObserver.observe(s));
  }else steps.forEach((s,i)=>s.addEventListener('focus',()=>updateNarrative(i)));
  $$('#narrative [data-narrative-step]').forEach(button=>button.onclick=()=>{
    narrativeJump(+button.dataset.narrativeStep);
  });
  narrativeResize=()=>narrativeRender(narrativeIndex,1,narrativeIndex);window.addEventListener('resize',narrativeResize,{passive:true});
}
$('#story').onclick=()=>{
  openNarrative(true);
  narrativeRoot.scrollIntoView({block:'start'});
  $('[data-narrative-step]',narrativeRoot).focus({preventScroll:true});
};
function closeNarrative(){
  if(!narrativeRoot)return;
  rememberNarrative();cancelAnimationFrame(narrativeAnimation);narrativeAnimation=0;clearTimeout(narrativeScrollUnlock);narrativeScrollLock=false;narrativeObserver?.disconnect();narrativeObserver=null;
  if(narrativeResize){window.removeEventListener('resize',narrativeResize);narrativeResize=null}
  narrativeRoot.setAttribute('hidden','');narrativeRoot.setAttribute('aria-hidden','true');document.body.classList.remove('narrative-open');
}
// 叙事结束时由路由统一关闭舞台，退出答辩模式后恢复探索器导航。
const cache = new Map();
async function get(file) {
  if(!cache.has(file)) {
    const p = fetch('data/'+file).then(r=>{
      if(!r.ok) throw Error('资源加载失败 '+r.status);
      return file.endsWith('.json')?r.json():r.arrayBuffer();
    }).catch(e=>{cache.delete(file);throw e});
    cache.set(file,p);
    if(cache.size>32) cache.delete(cache.keys().next().value);
  }
  return cache.get(file);
}
const colors = ['#008e86','#457ad2','#7953be','#df6356','#19acbf','#d38b2f','#b95183','#547699','#92588b','#338657','#62b974','#456e53','#a1a32a','#c17c59','#34677f','#b095cf','#929fa6'];
const clusterColors = ['#018c81','#467ed2','#db913c','#8055b6','#b96a26','#348957','#68b87d','#16a8ba','#c64d80','#d95e4f','#b17755','#945284','#5374a4','#a18cca','#326984','#18839b','#e4ae4c','#9c9d28','#3e6d54','#915449','#718426','#3a9a9c','#415c8c','#95a6a4','#798b98','#576e7a'];
// 深底上的类别与组织来源用浅色，连续变量另用下方的顺序色阶。
const starTypes=['#68d2c8','#80b8eb','#b5a2e6','#f49078','#80d4ef','#e3b975','#d78eaa','#99b8cd','#ca9dc6','#76bda0','#bbd890','#70b4be','#d2c77a','#e8a687','#6db2c7','#b8a7dc','#a0aab9'];
const starClusters=['#6cd6ce','#85b9ec','#efc383','#b8a1e7','#c59a6a','#7cc6a4','#b8d495','#77d4ed','#df8cac','#f18e78','#e9ad8b','#c88ac0','#8ab6d8','#b09fdb','#5bb7ca','#8cace3','#edce92','#c3c778','#81b8a4','#cd9b9b','#b8bf7a','#80cfbb','#939ecb','#bbc6cc','#a2b1bd','#8f99ae'];
const starOrigins=['#80bddf','#efa47c'];
const shortTypes = ['CD4 T','CD8 细胞毒 T','NK / 细胞毒 T 混合簇','Treg','B 谱系','巨噬细胞','炎症单核细胞','树突状细胞','肥大细胞','肿瘤上皮（工作注释）','AT2','AT1','气道上皮','间质细胞','内皮细胞','增殖状态','待复核'];
const origins = ['正常','肿瘤'];
// 与图注色标共用五个色标点，透镜和原图仍按相同下标取色。
const stops = [[54,78,112],[64,138,166],[72,188,178],[154,220,188],[255,226,156]];
const ramp = Array.from({length:256},(_,i)=>{
  const t=i/255*4,k=Math.min(3,Math.floor(t));
  return 'rgb('+stops[k].map((n,j)=>Math.round(n+(stops[k+1][j]-n)*(t-k))).join(',')+')';
});
const scaleKey = (title,max,low='0')=>`<div class="scale"><span>${title}</span><div><small>${low}</small><em></em><small>${max}</small></div></div>`;
let atlas, cells, graph, sequence=0;
const initial = atlasStart.then(([a,raw])=>{
  const n=a.n;
  if(raw.byteLength!==5*n) throw Error('细胞分片长度异常');
  const xy=new Uint16Array(raw,0,2*n),flag=new Uint8Array(raw,4*n);
  const cluster=new Uint8Array(n),origin=new Uint8Array(n),type=new Uint8Array(n);
  const x=new Float32Array(n),y=new Float32Array(n);
  // 一次解码，坐标保留原来的归一化顺序与 Float32 精度。
  for(let i=0;i<n;i++){
    const c=flag[i]&31,t=a.clusters[c].type;
    cluster[i]=c;origin[i]=flag[i]>>5;type[i]=t<0?16:t;
    x[i]=xy[i]/65535;y[i]=1-xy[n+i]/65535;
  }
  const aspect=a.span[0]/a.span[1];
  // 图例只需 26 个簇的已知总数，切换时不再扫描全体细胞。
  const counts={cluster:a.clusters.map(c=>c.n),type:shortTypes.map(()=>0),origin:[n-a.tumor,a.tumor]};
  for(const {type:t,n:size} of a.clusters)counts.type[t<0?16:t]+=size;
  atlas=a;
  cells={n,cluster,type,origin,aspect,x,y,counts,xy};
});
function heading(title,source,items) {
  document.title=title+' · 肺腺癌图谱';
  $('#title').textContent=title;
  $('#source').textContent=source;
  $('#metrics').innerHTML=items.map(([label,n])=>`<div><dt>${label}</dt><dd>${n}</dd></div>`).join('');
}
const plotShell = (top,side='',cls='')=>`<div class="layout ${cls}">
  <section class="card map"><div class="toolbar">${top}</div>
    <div class="plot"><canvas aria-label="可缩放的交互散点图" tabindex="0"></canvas>
      <div class="zoom">${tool('plus','放大')}${tool('minus','缩小')}${tool('reset','复位')}</div>
      <div class="axes" aria-hidden="true"><span>UMAP 2</span>UMAP 1</div>
      <div class="bubble" hidden></div><div class="float" hidden></div>
    </div>
    <div class="caption"></div>
  </section>
  <aside class="card panel" aria-label="图例与详情">${side}</aside>
</div>`;
const hint = (text,phone)=>`<span class="hint">${icon('mouse')}<span class="wide">${text}</span><span class="narrow">${phone}</span></span>`;
const cName = c=>'簇 '+c+' · '+atlas.clusters[c].label;
function tipCell(i,more=''){
  const c=cells.cluster[i],t=cells.type[i];
  return `<strong>${dot(colors[t])}${cName(c)}</strong><br>${t===16?'待复核':atlas.types[t]}　·　${origins[cells.origin[i]]}${more}`;
}
function roundedRect(ctx,x,y,w,h,r){
  ctx.beginPath();
  if(ctx.roundRect) ctx.roundRect(x,y,w,h,r); else ctx.rect(x,y,w,h);
}

// 封面、章节和悬停层都从相同的原始坐标等比投影。亚像素点按距离分给周围四个像素，
// 重叠时沿用原数据顺序。辉光从这张点图缩小、柔化后叠加，不引入任何装饰散点。
function drawStars(ctx,d,groups,palette,ratio,l,t,sx,sy,focus,overlay=false){
  const {width:w,height:h}=ctx.canvas;
  const img=ctx.createImageData(w,h),pixels=img.data;
  if(!overlay){
    const sky=new Uint8Array([10,14,26,255]);
    new Uint32Array(pixels.buffer).fill(new Uint32Array(sky.buffer)[0]);
  }
  const rgb=palette.map(hex=>parseInt(hex.slice(1),16));
  const bright=focus!=null;
  const weight=Math.min(1.85,Math.max(.88,sy*ratio/550))*(bright?1.55:1);
  // 同一细胞的中心落在相邻像素之间时，避免取整造成的跳跃。
  function put(p,a,r,g,b){
    a=Math.min(1,a);
    if(overlay){
      pixels[p]=r;pixels[p+1]=g;pixels[p+2]=b;
      pixels[p+3]+=(255-pixels[p+3])*a;
    }else{
      pixels[p]+=(r-pixels[p])*a;
      pixels[p+1]+=(g-pixels[p+1])*a;
      pixels[p+2]+=(b-pixels[p+2])*a;
    }
  }
  for(let i=0;i<d.n;i++){
    const group=groups[i],dim=bright&&group!==focus;
    if(dim&&overlay)continue;
    const x=(l+sx*d.x[i])*ratio-.5,y=(t+sy*d.y[i])*ratio-.5;
    if(x<0||y<0||x>=w-1||y>=h-1)continue;
    const a=x|0,b=y|0,u=x-a,v=y-b,p=(a+w*b)*4;
    const color=dim?0x344258:rgb[group];
    const r=color>>16,g=(color>>8)&255,blue=color&255;
    const power=dim?.32:weight;
    put(p,power*(1-u)*(1-v),r,g,blue);
    put(p+4,power*u*(1-v),r,g,blue);
    put(p+w*4,power*(1-u)*v,r,g,blue);
    put(p+w*4+4,power*u*v,r,g,blue);
  }
  ctx.putImageData(img,0,0);
  const haze=document.createElement('canvas');
  haze.width=Math.max(1,Math.round(w/6));haze.height=Math.max(1,Math.round(h/6));
  const g=haze.getContext('2d');
  g.drawImage(ctx.canvas,0,0,haze.width,haze.height);
  if(!overlay){
    // 消去背景亮度，让画布边界与页面底色完全一致。
    g.globalCompositeOperation='difference';
    g.fillStyle='#0a0e1a';g.fillRect(0,0,haze.width,haze.height);
  }
  g.filter='blur(2px)';
  g.globalCompositeOperation='copy';
  g.drawImage(haze,0,0);
  ctx.save();
  ctx.resetTransform();
  ctx.globalAlpha=overlay?.82:.54;
  ctx.globalCompositeOperation='screen';
  ctx.drawImage(haze,0,0,w,h);
  ctx.restore();
}

// 封面、静态抽样和动画着陆共用比例。桌面连同新增的画幅空间约放大 15%。
function coverScale(w,h,aspect){
  const wide=matchMedia('(min-width:976px) and (min-height:600px)').matches;
  const fill=mobile() ? .83 : wide ? .978 : .91;
  return Math.min(w/aspect,h)*fill;
}

// 只给代表簇引线，端点使用簇中位数。窄屏向内收，文字不遮挡相邻点云。
function coverLabels(c,labels,w,h,left,top,sx,sy){
  const small=w<500;
  const titles=small?[
    ['巨噬细胞',-.03,-.14],['Treg',.12,-.1],['AT2',-.06,.09]
  ]:[
    ['巨噬细胞',-.04,-.13],['B 谱系',.105,.01],['Treg',.10,-.1],
    ['NK / T',-.01,.14],['AT2',-.075,.08]
  ];
  c.save();
  c.font=(small?'11':'13')+'px "Microsoft YaHei",sans-serif';
  c.textBaseline='middle';
  c.lineJoin='round';c.lineCap='round';
  for(const [name,dx,dy] of titles){
    const [u,v,,key]=labels.find(row=>row[2]===name);
    const x=left+sx*u,y=top+sy*v,sign=Math.sign(dx);
    const width=c.measureText(name).width;
    const leader=small?11:18,ty=y+sy*dy;
    const end=Math.max(width+11,Math.min(w-width-11,x+sx*dx+sign*leader));
    const tx=end-sign*leader;
    c.beginPath();c.moveTo(x,y);c.lineTo(tx,ty);c.lineTo(end,ty);
    c.strokeStyle='#0a0e1abb';c.lineWidth=3;c.stroke();
    c.strokeStyle=starTypes[key];c.lineWidth=small?1.1:1.35;c.stroke();
    c.beginPath();c.arc(x,y,small?2.4:3.2,0,2*Math.PI);
    c.fillStyle=starTypes[key];c.fill();
    c.strokeStyle='#0a0e1a';c.lineWidth=1.5;c.stroke();
    c.textAlign=sign>0?'left':'right';
    c.fillStyle='#e1e9f1';c.fillText(name,end+sign*6,ty);
  }
  c.restore();
}

// 坐标按等比例投影，视窗平移或缩放时合并到下一帧。标签只作引导，不改变点的位置。
class Scatter {
  constructor(data, options) {
    this.d=data;
    this.o=options;
    // 叙事舞台与探索器各有画布，探索器必须只绑定当前视图的画布。
    this.el=$('#scene canvas');
    this.ctx=this.el.getContext('2d',{alpha:false});
    this.bubble=$('.bubble');
    if(!options.cover)this.el.setAttribute('aria-label',options.desc+'。方向键平移，加减号缩放，0 复位。');
    this.observer=new ResizeObserver(()=>this.resize());
    this.observer.observe(this.el);
    if(!options.cover)this.bind();
    this.resize();
  }
  destroy() {
    this.observer.disconnect();
    cancelAnimationFrame(this.frame);
  }
  resize() {
    const w=this.el.clientWidth,h=this.el.clientHeight;
    if(!w||!h||w===this.w&&h===this.h) return;
    this.w=w;this.h=h;
    this.ratio=Math.min(devicePixelRatio||1,2);
    this.el.width=Math.round(w*this.ratio);this.el.height=Math.round(h*this.ratio);
    // 尺寸已确定时直接绘制首帧，交互与后续 resize 仍合并到下一帧。
    if(!this.first&&this.o.kind==='atlas'&&sequence===1){
      this.z=1;this.dx=this.dy=0;this.draw();
    }else this.reset();
  }
  reset(){this.z=1;this.dx=0;this.dy=0;this.schedule()}
  schedule(){
    this.dismiss();
    if(!this.frame) this.frame=requestAnimationFrame(()=>{this.frame=0;this.draw()});
  }
  zoom(f,x=this.w/2,y=this.h/2){
    const z=Math.min(16,Math.max(1,this.z*f)), k=z/this.z;
    this.dx=(this.dx-x+this.w/2)*k+x-this.w/2;
    this.dy=(this.dy-y+this.h/2)*k+y-this.h/2;
    this.z=z;
    if(z===1) this.reset();else this.schedule();
  }
  bind(){
    const el=this.el, points=new Map();
    let start, moved, pinch, mid;
    const pos=e=>{const r=el.getBoundingClientRect();return [e.clientX-r.left,e.clientY-r.top]};
    function two(){
      const [[x,y],[u,v]]=[...points.values()];
      return [Math.max(1,Math.hypot(x-u,y-v)),[(x+u)/2,(y+v)/2]];
    }
    el.onpointerdown=e=>{
      if(e.button!==0)return;
      el.setPointerCapture(e.pointerId);
      const p=pos(e);
      points.set(e.pointerId,p);
      start=p;moved=points.size>1;
      if(points.size===2) [pinch,mid]=two();
      this.dismiss();
    };
    el.onpointermove=e=>{
      const p=pos(e), prev=points.get(e.pointerId);
      if(!prev){if(e.pointerType!=='touch')this.hover(...p);return}
      points.set(e.pointerId,p);
      if(points.size===2){
        const [dist,center]=two();
        this.zoom(dist/pinch,...mid);
        this.dx+=center[0]-mid[0];this.dy+=center[1]-mid[1];
        mid=center;pinch=dist;
      }else if(points.size===1){
        if(!moved&&Math.hypot(p[0]-start[0],p[1]-start[1])<4)return;
        moved=true;
        this.dx+=p[0]-prev[0];this.dy+=p[1]-prev[1];
        this.schedule();
      }
    };
    el.onpointerup=e=>{
      if(!points.delete(e.pointerId))return;
      if(!moved){
        const i=this.hover(...pos(e),e.pointerType==='touch'?16:8);
        if(i>=0 && this.o.click) this.o.click(i);
      }
    };
    el.onpointercancel=el.onlostpointercapture=e=>points.delete(e.pointerId);
    el.onpointerleave=e=>{if(e.pointerType!=='touch')this.dismiss()};
    el.onwheel=e=>{e.preventDefault();this.zoom(Math.exp(-Math.sign(e.deltaY)*.2),...pos(e))};
    el.onkeydown=e=>{
      if(e.key==='Escape')this.dismiss();
      const action={'+':()=>this.zoom(1.3),'=':()=>this.zoom(1.3),'-':()=>this.zoom(.77),'0':()=>this.reset(),
        ArrowLeft:()=>this.dx+=26,ArrowRight:()=>this.dx-=26,ArrowUp:()=>this.dy+=26,ArrowDown:()=>this.dy-=26}[e.key];
      if(action){e.preventDefault();action();this.schedule()}
    };
    const actions={plus:()=>this.zoom(1.4),minus:()=>this.zoom(1/1.4),reset:()=>this.reset(),save:()=>this.save()};
    $$('[data-act]').forEach(b=>b.onclick=actions[b.dataset.act]);
  }
  // 透镜从原始 spot 坐标重画，复用色阶和 TLS 边界，不放大已栅格化的屏幕像素。
  inspectSpot(i){
    if(this.spot===i)return;
    const {d,o,w,h,ratio,sx,sy}=this;
    const x=this.left+sx*d.x[i],y=this.top+sy*d.y[i];
    const size=Math.min(182,Math.floor(w*.42),Math.floor(h*.56)),mid=size/2;
    const glass=this.bubble;
    const lens=$('canvas',glass),mark=$('.spot-target');
    const left=x<w/2?Math.min(w-size-5,x+22):Math.max(5,x-size-22);
    // 缩放控件占据右下角。小屏放大镜靠边时，为控件留出空间。
    const limit=left+size>w-60?h-132-size:h-size-6;
    glass.style.left=left+'px';
    glass.style.top=Math.max(5,Math.min(limit,y-mid))+'px';
    glass.style.width=glass.style.height=size+'px';
    const pixels=Math.round(size*ratio);
    if(lens.width!==pixels||lens.height!==pixels)lens.width=lens.height=pixels;
    const c=lens.getContext('2d');
    c.setTransform(pixels/size,0,0,pixels/size,0,0);
    c.fillStyle='#0a0e1a';c.fillRect(0,0,size,size);
    this.spots(c,d,mid-3*sx*d.x[i],mid-3*sy*d.y[i],3*sx,3*sy,size,size);
    // 同心双描边在最浅和最深色阶都可辨认，保留圆心的真实权重颜色。
    const r=Math.min(mid*.45,3*this.radius+2);
    c.beginPath();c.arc(mid,mid,r,0,Math.PI*2);
    c.strokeStyle='#fff';c.lineWidth=4;c.stroke();
    c.strokeStyle='#123347';c.lineWidth=1.7;c.stroke();
    mark.style.left=x+'px';mark.style.top=y+'px';
    mark.style.width=mark.style.height=Math.max(13,2*this.radius+5)+'px';
    glass.hidden=mark.hidden=false;
    this.spot=i;
    $('#spot-info').innerHTML=o.tip(i);
  }
  dismiss(){
    if(this.bubble)this.bubble.hidden=true;
    this.preview(null);
    if(this.spot!=null){
      this.spot=null;
      $('.spot-target').hidden=true;
      $('#spot-info').textContent=this.o.hint;
    }
  }
  // 悬停只绘制临时图层，不改变已选簇、基因着色或可分享的 URL。
  preview(key,groups=this.d.cluster){
    const {o,d,el,ratio,left,top,sx,sy}=this;
    if(key==null){
      if(this.highlight)this.highlight.hidden=true;
      this.previewKey=null;
      return;
    }
    if(o.kind!=='atlas'||o.cover||o.values||!sx||this.frame)return;
    if(this.previewKey===key&&this.previewGroups===groups)return;
    this.previewKey=key;this.previewGroups=groups;
    if(!this.highlight){
      this.highlight=document.createElement('canvas');
      this.highlight.className='beacon';
      this.highlight.setAttribute('aria-hidden','true');
      el.after(this.highlight);
    }
    const layer=this.highlight;
    layer.width=el.width;layer.height=el.height;
    const palette=groups===o.groups?o.palette:starClusters;
    drawStars(layer.getContext('2d'),d,groups,palette,ratio,left,top,sx,sy,key,true);
    layer.hidden=false;
  }
  hover(x,y,r=8){
    if(!this.sx||this.frame)return -1;
    if(this.o.space)r=Math.max(r,this.radius*1.35);
    const d=this.d,b=this.bubble;
    let best=Math.max(r,this.radius)**2, found=-1;
    for(let i=0;i<d.n;i++){
      const u=d.x[i]*this.sx+this.left-x;
      if(u*u>best)continue;
      const v=d.y[i]*this.sy+this.top-y,dist=u*u+v*v;
      if(dist<=best){found=i;best=dist}
    }
    if(this.o.space){
      if(found<0)this.dismiss();else this.inspectSpot(found);
      return found;
    }
    this.preview(found<0?null:d.cluster[found]);
    b.hidden=found<0;
    if(found>=0){
      b.innerHTML=this.o.tip(found);
      b.style.left=Math.max(4,Math.min(this.w-b.offsetWidth-5,x+14))+'px';
      b.style.top=Math.max(4,y>b.offsetHeight+18?y-b.offsetHeight-12:Math.min(y+16,this.h-b.offsetHeight-4))+'px';
    }
    return found;
  }
  draw(){
    const {ctx:c,w,h,ratio,d,o,z}=this;
    const stars=o.kind==='atlas'&&!o.values;
    const pad=o.space?26:w<500?19:28;
    const sy=o.cover?coverScale(w,h,d.aspect):Math.min((w-2*pad)/d.aspect,h-2*pad)*z;
    const sx=sy*d.aspect;
    this.dx=Math.max(-sx/2,Math.min(sx/2,this.dx));
    this.dy=Math.max(-sy/2,Math.min(sy/2,this.dy));
    const l=(w-sx)/2+this.dx,t=(h-sy)/2+this.dy;
    Object.assign(this,{sx,sy,left:l,top:t});
    c.setTransform(ratio,0,0,ratio,0,0);
    if(stars&&z===1&&c.canvas.width*c.canvas.height<=5000000){
      this.radius=1;
      drawStars(c,d,o.groups,o.palette,ratio,l,t,sx,sy,o.focus);
    }else{
      c.fillStyle='#0a0e1a';c.fillRect(0,0,w,h);
      if(o.space){this.radius=d.pitch*sx*.44;this.spots(c,d,l,t,sx,sy)}
      else this.scatter(c,d,l,t,sx,sy);
    }
    if(o.cover)coverLabels(c,o.labels,w,h,l,t,sx,sy);
    else if(o.labels)this.labels(c,o.labels,l,t,sx,sy);
    if(!this.first){
      this.first=true;
      performance.mark('atlas-'+o.kind+'-drawn');
      this.el.dataset.drawn='true';
      // 用下一帧记录导航开始至首次画布绘制完成的耗时，供现场核验。仅本地显示。
      if(o.kind==='atlas'&&!isDirectEntry()&&(sequence===1||presentMode())){
        requestAnimationFrame(()=>{
          if(this!==graph)return;
          const timing=$('#timing');
          timing.textContent='本次首屏 UMAP 绘制耗时 '+(performance.now()/1000).toFixed(2)+' 秒（本机测量，含网络加载）。';
          timing.hidden=false;
          const curtain=$('#signature');
          if(curtain&&sequence===1&&(curtain.open||curtain.dataset.deferred)){
            try{
              if(!curtain.open)curtain.showModal();
              showSignature(curtain);
            }catch{curtain.close()}
          }else if(presentMode())openNarrative();
        });
      }
    }
  }
  scatter(c,d,l,t,sx,sy){
    const {o,z,w,h}=this;
    const r=this.radius=Math.min(5,Math.max(.83,Math.min(w,h)/450)*Math.pow(z,.62));
    // 小点用缓存的圆形精灵，按原坐标顺序绘制。高亮和未命中层分开，避免稀有信号被遮挡。
    const ratio=this.ratio;
    c.save();c.resetTransform();
    const selected=o.focus, active=selected!=null || !!o.values;
    for(let pass=active?0:1;pass<=1;pass++){
      c.globalAlpha=pass?(active ? .92 : .78):.48;
      const radius=pass?(active?r*1.28:r):r*.76;
      // 每层半径固定，直接用调色板下标复用圆点，避免对每个细胞拼接字符串。
      const size=Math.ceil(radius*2*ratio),u=size/2;
      const makeDot=color=>{
        const sprite=document.createElement('canvas');
        sprite.width=sprite.height=size;
        const ctx=sprite.getContext('2d');
        ctx.fillStyle=color;
        ctx.beginPath();ctx.arc(u,u,radius*ratio,0,Math.PI*2);ctx.fill();
        return sprite;
      };
      const sprites=[];
      for(let i=0;i<d.n;i++){
        const x=l+sx*d.x[i],y=t+sy*d.y[i];
        if(x< -8||x>w+8||y< -8||y>h+8)continue;
        const g=o.groups[i];
        // 表达图最后绘制选中范围内的阳性点，避免零值点覆盖稀有信号。
        if(active){
          const highlight=o.values?g>0&&(selected==null||o.focusGroups[i]===selected):g===selected;
          if(Boolean(pass)!==highlight)continue;
        }
        const key=pass?g:0;
        let sprite=sprites[key];
        if(!sprite)sprite=sprites[key]=makeDot(pass?o.palette[g]:o.values?'#475469':'#283449');
        c.drawImage(sprite,Math.round(x*ratio-u),Math.round(y*ratio-u));
      }
    }
    c.restore();
  }
  spots(c,d,l,t,sx,sy,width=this.w,height=this.h){
    const r=d.pitch*sx*.44;
    const circle=(i,rad,color)=>{
      const x=l+sx*d.x[i],y=t+sy*d.y[i];
      if(x< -rad||x>this.w+rad||y< -rad||y>this.h+rad)return;
      c.beginPath();c.arc(x,y,rad,0,Math.PI*2);c.fillStyle=color;c.fill();
    };
    if(this.o.tls){
      for(const i of d.region)circle(i,r*1.65+2.4,'#cf6415');
      for(const i of d.region)circle(i,r*1.65,'#261f21');
    }
    for(let i=0;i<d.n;i++)circle(i,r,ramp[this.o.groups[i]]);
  }
  labels(c,labels,l,t,sx,sy){
    const small=this.w<550, used=[];
    c.font='600 '+(small?10:12)+'px "Microsoft YaHei",sans-serif';
    c.textAlign='center';c.textBaseline='middle';
    for(const [u,v,name,key] of labels){
      if(this.o.focus!=null&&this.o.focus!==key)continue;
      const x=l+sx*u,y=t+sy*v;
      if(x<0||y<0||x>this.w||y>this.h)continue;
      const a=c.measureText(name).width/2+(small?4:7),b=small?8:10;
      const cx=Math.max(a+5,Math.min(this.w-a-5,x));
      let cy,ok=false;
      for(const off of [0,-2*b-3,2*b+3,-4*b-6,4*b+6]){
        cy=Math.min(this.h-b-3,Math.max(b+3,y+off));
        if(used.every(([X,Y,A])=>Math.abs(X-cx)>a+A+2||Math.abs(Y-cy)>2*b+2)){ok=true;break}
      }
      if(!ok)continue;
      used.push([cx,cy,a]);
      if(Math.abs(y-cy)>b){
        c.strokeStyle='#748d98';c.lineWidth=1;c.beginPath();c.moveTo(x,y);c.lineTo(cx,cy);c.stroke();
      }
      if(this.o.kind==='atlas'&&!this.o.values){
        // 用薄雾底隔开密集高亮点，标签开关仍可还原完整点云。
        roundedRect(c,cx-a+1,cy-b+1,2*a-2,2*b-2,3);
        c.fillStyle='#070d19bb';c.fill();
        c.lineJoin='round';c.strokeStyle='#070d19';c.lineWidth=small?2.5:3.5;
        c.strokeText(name,cx,cy);
        c.fillStyle='#f0f3f5';c.fillText(name,cx,cy);
        continue;
      }
      roundedRect(c,cx-a,cy-b,2*a,2*b,5);
      c.fillStyle='rgba(255,255,255,.91)';c.fill();
      c.fillStyle='#16354a';c.fillText(name,cx,cy+.5);
    }
  }
  save(){
    const out=document.createElement('canvas'),r=this.ratio;
    out.width=this.el.width;out.height=this.el.height+Math.ceil(72*r);
    const c=out.getContext('2d');
    c.fillStyle='white';c.fillRect(0,0,out.width,out.height);c.drawImage(this.el,0,36*r);
    c.scale(r,r);c.fillStyle='#16354a';c.font='bold 14px sans-serif';
    c.fillText(this.o.desc,15,25,this.w-30);
    c.fillStyle='#476276';c.font='12px sans-serif';
    c.fillText((this.o.foot||'GSE131907 · UMAP')+'   /   pub.kk',15,this.h+56,this.w-30);
    const a=document.createElement('a');
    a.download='LUAD-'+this.o.kind+'.png';a.href=out.toDataURL();a.click();
  }
}

// 标签锚点取定版坐标的簇中位数，避免多簇大类的标签漂在空白区。
function anchors(mode) {
  if(mode==='origin') return null;
  // 位置最初量化为 16 位。先数高字节，再只统计中位桶的低字节，
  // 两次顺序读取得到全部簇的精确中位点，偶数个点仍取靠右下标。
  const {cluster,xy,n}=cells;
  const count=atlas.clusters.length*2;
  const bins=new Uint32Array(count*256),mid=new Uint32Array(count);
  const high=new Uint32Array(count);
  for(let i=0;i<count;i++)mid[i]=atlas.clusters[i>>1].n>>1;
  for(let i=0;i<cluster.length;i++){
    const offset=cluster[i]<<9;
    bins[offset+(xy[i]>>8)]++;
    bins[offset+256+((65535-xy[n+i])>>8)]++;
  }
  function bucket(i){
    let k=0;
    while(k<255&&mid[i]>=bins[256*i+k])mid[i]-=bins[256*i+k++];
    return k;
  }
  for(let i=0;i<count;i++)high[i]=bucket(i);
  bins.fill(0);
  for(let i=0;i<cluster.length;i++){
    const k=cluster[i]*2,u=xy[i],v=65535-xy[n+i];
    if((u>>8)===high[k])bins[k*256+(u&255)]++;
    if((v>>8)===high[k+1])bins[(k+1)*256+(v&255)]++;
  }
  const med=i=>Math.fround((high[i]*256+bucket(i))/65535);
  const names=['CD4 T','CD8 T','巨噬细胞','NK / T','巨噬细胞','肿瘤上皮*','AT2','B 谱系','炎症单核','Treg','间质','肥大细胞','树突状细胞','增殖','内皮','B 谱系','巨噬细胞','气道上皮','AT1','间质','气道上皮','内皮','树突状细胞'];
  return atlas.clusters.flatMap(({type},i)=>{
    if(mode==='type'&&(i>=23||[16,19,20,21,22].includes(i)))return [];
    return [[med(2*i),med(2*i+1),mode==='type'?names[i]:String(i),mode==='type'?type:i]];
  });
}
const anchorSets={};
const anchorsCached=key=>anchorSets[key]??(anchorSets[key]=anchors(key));
async function atlasView(state,seq) {
  const projection=state.gene?await loadGeneProjection(state.gene,seq):null;
  if(seq!==sequence)return;
  return ()=>showAtlas(state,projection);
}
function showAtlas(state,geneProjection) {
  if(document.body.classList.contains('cover')){
    document.title='从基因组故障到微环境重塑 · 肺腺癌图谱';
    scene.innerHTML=`<a class="plate" href="?view=atlas" aria-label="进入单细胞图谱">
      <canvas aria-label="96,699 个细胞的 UMAP 星图"></canvas>
    </a><span class="figure-id">FIG. 01　/　UMAP</span>`;
    graph=new Scatter(cells,{kind:'atlas',cover:true,desc:'单细胞 UMAP',groups:cells.type,
      palette:starTypes,labels:anchorsCached('type')});
    $('#story').hidden=false;
    return;
  }
  heading('单细胞图谱','GSE131907　/　scRNA-seq',[['细胞','96,699'],['细胞簇','26'],['细胞大类','16']]);
  const choices=['细胞大类','细胞簇','组织来源'];
  scene.innerHTML=plotShell(`<div class="segment" role="group" aria-label="着色方式">${choices.map(v=>`<button>${v}</button>`).join('')}</div>
    <div class="actions">${sw('标签')}${tool('save','下载当前图像')}</div>`,'','starmap');
  note.innerHTML=icon('info')+'<span>簇 23–25 共 104 个细胞待复核，不计入 16 大类。带 * 的肿瘤上皮为工作注释，尚未验证恶性身份。</span>';
  const side=$('.panel'),toggle=$('.switch input');
  const opts={kind:'atlas',tip:tipCell,desc:'单细胞 UMAP',click:i=>selectCluster(cells.cluster[i],true)};
  if(geneProjection?.values){
    const {symbol,single,expr,stats,values}=geneProjection;
    const means=Array(atlas.clusters.length);
    stats.forEach(r=>means[r.i]=r.mean);
    opts.values=values;opts.groups=values;opts.palette=ramp;
    opts.tip=i=>tipCell(i,'<br>'+safe(symbol)+(single?' · 表达量 ':' · 簇均值 ')+(single?expr[i]/4096:means[cells.cluster[i]]).toFixed(3));
    note.innerHTML=icon('info')+'<span>'+safe(symbol)+(single?' · 逐细胞表达，色阶上限为阳性细胞 P99。':' · 按簇均值着色，同簇各点共享一个均值，无法区分单个细胞的表达。')+'灰色表示未检出或未选中。单位为 log1p（每万 UMI）。</span>';
  }else if(geneProjection){
    note.innerHTML=icon('info')+'<span>未找到基因 '+safe(state.gene)+'，显示原图。</span>';
  }
  const keys=['type','cluster','origin'], palettes=[starTypes,starClusters,starOrigins];
  let mode,focus=null,selected=null;
  function applyFocus(){
    opts.focus=selected??focus;
    opts.focusGroups=selected!=null?cells.cluster:cells[mode];
    if(!opts.values){opts.groups=selected!=null?cells.cluster:cells[mode];opts.palette=selected!=null?starClusters:palettes[keys.indexOf(mode)];}
    opts.labels=toggle.checked?anchorsCached(selected!=null?'cluster':mode):null;
    const label=selected!=null?cName(selected):focus==null?'':(mode==='type'?shortTypes:origins)[focus];
    opts.desc='UMAP · '+(opts.values?geneProjection.symbol+(geneProjection.single?' · 表达量':' · 簇均值')+' · ':'')+(label||choices[keys.indexOf(mode)]);
    if(graph){
      graph.el.setAttribute('aria-label',opts.desc+'。方向键平移，加减号缩放，0 复位。');
      graph.schedule();
    }
    $$('.legend button').forEach((b,i)=>b.setAttribute('aria-pressed',String(i===focus)));
    $('.caption').innerHTML=(label?
      '<button class="link clear">'+icon('close')+'取消高亮</button><b>'+safe(label)+'</b>':
      hint('拖动平移　·　滚轮缩放　·　点击细胞查看簇标记','双指缩放 · 轻点细胞查看簇标记'))+
      (state.gene?'<a class="link reset-gene" href="'+routeHref({gene:''})+'" aria-label="清除基因着色">'+safe(state.gene)+icon('close')+'</a>':label?'':'<span class="tag">UMAP · Harmony</span>');
    if($('.clear'))$('.clear').onclick=clearSelection;
  }
  function clearSelection(){
    focus=selected=null;
    commitRoute({view:'atlas',cluster:null,type:null,origin:null},false);
    legend();applyFocus();
  }
  function selectCluster(c,fromMap,restore=false){
    focus=null;selected=c;
    const info=atlas.clusters[c],type=info.type;
    if(!restore)commitRoute({view:'atlas',cluster:c,origin:null},false);
    const r=geneProjection?.stats.find(row=>row.i===c);
    const rate=r?'<p class="linked-rate"><a class="link" href="'+routeHref({view:'gene'})+'">'+safe(geneProjection.symbol)+' · 簇内检出率 '+pct(r.n,info.n)+' →</a>'+fmt(r.n)+' / '+fmt(info.n)+' 个细胞</p>':'';
    side.innerHTML=`<div class="sideTitle"><button class="link" id="return">${icon('back')}返回图例</button><span>Leiden ${c}</span></div>
      <div class="inside"><p class="overline">${dot(starClusters[c])}簇 ${c}　/　${type<0?'待复核':atlas.types[type]}</p>
        <h2>${info.label}</h2>
        <div class="summary"><div><strong>${fmt(info.n)}</strong>细胞数</div><div><strong>${pct(info.n,atlas.n)}</strong>全图占比</div></div>
        ${rate}<h3>Top 标记基因</h3>
        <div class="markers">${info.markers.map((gene,i)=>`<a href="${routeHref({view:'gene',gene,cluster:c,type})}"><small>${i+1}</small>${safe(gene)}${icon('external')}</a>`).join('')}</div>
        <p class="quiet">按簇内与其余细胞的差异分析排序。点选基因可查看检出率和表达。</p>
      </div>`;
    $('#return').onclick=clearSelection;
    applyFocus();
    if(!restore&&mobile()&&(fromMap||side.getBoundingClientRect().top<0))
      side.scrollIntoView({block:'nearest'});
  }
  function legend(){
    const k=keys.indexOf(mode);
    const labels=[shortTypes,atlas.clusters.map((d,i)=>i+' · '+d.label),origins][k];
    const counts=cells.counts[mode];
    const max=Math.max(...counts);
    side.innerHTML=`<div class="sideTitle"><h2>${choices[k]}</h2><span>细胞数</span></div>
      <div class="legend ${mode}">${labels.map((v,i)=>`<button aria-pressed="${i===focus}" title="${mode==='cluster'?'查看簇标记':'点击高亮'} · ${v} · ${pct(counts[i],cells.n)}">
        ${dot(palettes[k][i])}<span class="lname">${v}</span><span class="spark"><span style="background:${palettes[k][i]};width:${counts[i]/max*100}%"></span></span><span class="count">${fmt(counts[i])}</span>
      </button>`).join('')}</div>
      ${mode==='origin'?'<div class="inside"><h3>组织来源</h3><p class="quiet">肿瘤包含手术及活检组织，正常为远端正常肺。图中显示全队列回收细胞数，配对比较仅使用 10 对手术样本。</p><a class="link" href="'+routeHref({view:'compare'})+'">查看配对组成 →</a></div>':''}`;
    $$('.legend button').forEach((b,i)=>{
      b.onpointerenter=e=>{if(e.pointerType!=='touch')graph?.preview(i,cells[mode])};
      b.onpointerleave=()=>graph?.preview(null);
      b.onfocus=()=>{if(b.matches(':focus-visible'))graph?.preview(i,cells[mode])};
      b.onblur=()=>graph?.preview(null);
      b.onclick=()=>{
        if(mode==='cluster'){selectCluster(i,false);return}
        focus=focus===i?null:i;selected=null;
        commitRoute({view:'atlas',type:mode==='type'?focus:null,origin:mode==='origin'?focus:null,cluster:null},false);
        applyFocus();
      };
    });
  }
  function change(k,restore=false){
    mode=keys[k];selected=focus=null;
    $$('.segment button').forEach((b,i)=>b.setAttribute('aria-pressed',String(i===k)));
    toggle.closest('label').hidden=k===2;
    if(restore){
      if(state.cluster!=null){selectCluster(state.cluster,false,true);return}
      focus=mode==='origin'?state.origin:mode==='type'?state.type:null;
    }else commitRoute({view:'atlas',mode,cluster:null,type:null,origin:null},false);
    legend();applyFocus();
  }
  $$('.segment button').forEach((b,i)=>b.onclick=()=>change(i));
  toggle.onchange=applyFocus;
  change(keys.indexOf(state.mode),true);
  graph=new Scatter(cells,opts);
}
function decodeGene(buf) {
  const v=new DataView(buf),m=v.getUint32(0,true),tail=buf.byteLength-m*2;
  let k=0;
  const expr=new Uint16Array(cells.n);
  function put(i){
    if(i<0||i>=expr.length||k>=m)throw Error('表达位置异常');
    expr[i]=v.getUint16(tail+2*k++,true);
  }
  if(v.getUint8(4)){
    for(let i=0;i<expr.length;i++)if(v.getUint8(5+(i>>3))&(1<<(i&7)))put(i);
  }else{
    for(let p=5,i=-1;p<tail;){
      let shift=0,u;
      do{u=v.getUint8(p++);i+=(u&127)<<shift;shift+=7}while(u&128);
      put(i);
    }
  }
  if(k!==m)throw Error('表达数量异常');
  return expr;
}
function geneStats(buf,idx,g){
  const rows=buf.byteLength/156,offset=(idx%g.block)*26;
  const hits=new Uint16Array(buf,0,rows*26),mean=new Float32Array(buf,rows*52);
  return atlas.clusters.map((c,i)=>({i,n:hits[offset+i],fraction:hits[offset+i]/c.n,mean:mean[offset+i]}))
    .sort((a,b)=>b.fraction-a.fraction||b.mean-a.mean);
}
const geneLink=s=>routeHref({view:'gene',gene:s});
function searchBar(g,symbol) {
  return `<div class="query"><form id="query" role="search">${icon('search')}
    <input id="symbol" autocomplete="off" autocapitalize="characters" spellcheck="false" placeholder="输入基因名" aria-label="输入基因名" value="${safe(symbol)}" role="combobox" aria-autocomplete="list" aria-controls="matches" aria-expanded="false">
    <button>查询</button><div id="matches" role="listbox" hidden></div></form>
    <div class="presets">${g.presets.map(s=>`<a href="${geneLink(s)}" class="${s===symbol?'current':''}">${s}</a>`).join('')}</div>
    </div>`;
}
function setupSearch(g,upper) {
  const input=$('#symbol'), list=$('#matches');
  let active=-1;
  function hide(){list.hidden=true;input.setAttribute('aria-expanded','false');input.removeAttribute('aria-activedescendant');active=-1}
  function suggest(){
    const s=input.value.trim().toUpperCase();
    if(!s){hide();return}
    let indices=[];
    for(let i=0;i<upper.length;i++) if(upper[i].startsWith(s))indices.push(i);
    indices.sort((a,b)=>(upper[a]===s?-1:upper[b]===s?1:(a>=g.single)-(b>=g.single)||upper[a].localeCompare(upper[b])));
    list.innerHTML=indices.slice(0,7).map((i,k)=>`<a role="option" id="match-${k}" href="${geneLink(g.symbols[i])}">${safe(g.symbols[i])}<small>${i<g.single?'逐细胞':'簇级'}</small></a>`).join('')||'<div class="noMatch">未找到基因，请检查拼写</div>';
    active=-1;list.hidden=false;input.setAttribute('aria-expanded','true');
    $$('a',list).forEach(a=>a.onclick=()=>{input.value=a.firstChild.textContent;hide()});
  }
  input.onfocus=()=>input.select();
  input.oninput=suggest;
  input.onkeydown=e=>{
    if(e.key==='Escape')hide();
    if(!['ArrowDown','ArrowUp'].includes(e.key))return;
    e.preventDefault();if(list.hidden)suggest();
    const links=$$('a',list);
    if(!links.length)return;
    active=(active+(e.key==='ArrowDown'?1:links.length-1)+links.length)%links.length;
    links.forEach((a,i)=>a.setAttribute('aria-selected',String(i===active)));
    input.setAttribute('aria-activedescendant','match-'+active);
  };
  $('#query').onfocusout=e=>{if(!$('#query')?.contains(e.relatedTarget))setTimeout(hide,150)};
  $('#query').onsubmit=e=>{
    e.preventDefault();
    if(active>=0&&!list.hidden){$$('a',list)[active].click();return}
    const idx=upper.indexOf(input.value.trim().toUpperCase());
    if(idx<0){input.focus();suggest();return}
    input.value=g.symbols[idx];commitRoute({view:'gene',gene:input.value});hide();input.blur();
  };
}

function bars(stats,full,selectedCluster=null) {
  return `<div class="barHead"><span>簇${full?'与注释':''}</span><span>检出率</span><span>均值</span></div>
    <div class="bars">${stats.map(r=>`<a class="${String(r.i)===String(selectedCluster)?'chosen':''}" href="${routeHref({view:'atlas',cluster:r.i})}" ${String(r.i)===String(selectedCluster)?'aria-current="true"':''} title="${cName(r.i)} · 检出 ${fmt(r.n)} / ${fmt(atlas.clusters[r.i].n)}" aria-label="${cName(r.i)}，检出率 ${pct(r.n,atlas.clusters[r.i].n)}，均值 ${r.mean.toFixed(3)}">
    <span>${r.i}${full?' · '+atlas.clusters[r.i].label:''}</span>
    <span class="det"><i><b style="width:${100*r.fraction}%"></b></i>${(r.fraction*100).toFixed(2)}%</span><span>${r.mean.toFixed(3)}</span></a>`).join('')}</div>`;
}
// 只保留最近一个已解码的投影。空间联动只需簇统计，不额外下载逐细胞数据。
let recentProjection,upperSymbols;
async function loadGeneProjection(name,seq,statsOnly=false){
  const g=await get('genes.json');
  if(seq!==sequence)return null;
  const upper=upperSymbols??=g.symbols.map(x=>x.toUpperCase());
  const idx=upper.indexOf(name.trim().toUpperCase());
  if(idx<0)return {g,upper,idx,symbol:name,stats:[]};
  if(recentProjection?.idx===idx)return recentProjection;
  const single=idx<g.single;
  const [raw,buf]=await Promise.all([get('stats/'+Math.floor(idx/g.block)+'.bin'),
    single&&!statsOnly?get('expr/'+Math.floor(idx/100)+'/'+idx+'.bin'):null]);
  if(seq!==sequence)return null;
  const stats=geneStats(raw,idx,g);
  const projection={g,upper,idx,symbol:g.symbols[idx],single,stats};
  if(statsOnly)return projection;
  if(single){
    const expr=projection.expr=decodeGene(buf);
    const sorted=expr.filter(x=>x>0).sort(),cap=sorted[Math.floor(.99*(sorted.length-1))]||1;
    projection.high=(cap/4096).toFixed(2);
    projection.values=Uint8Array.from(expr,x=>x?Math.min(255,Math.round(66+189*x/cap)):0);
  }else{
    const max=Math.max(...stats.map(r=>r.mean))||1;
    const byCluster=new Float32Array(atlas.clusters.length);
    stats.forEach(r=>byCluster[r.i]=r.mean);
    projection.values=Uint8Array.from(cells.cluster,c=>byCluster[c]?Math.min(255,Math.round(66+189*byCluster[c]/max)):0);
  }
  return recentProjection=projection;
}
async function geneView(state,seq) {
  const projection=await loadGeneProjection(state.gene,seq);
  if(seq!==sequence||!projection)return;
  const {g,upper,idx,symbol}=projection;
  const search=searchBar(g,symbol);
  const showTitle=()=>heading('基因查询','GSE131907　/　Expression',[['可查询基因',fmt(g.symbols.length)],['逐细胞表达',fmt(g.single)],['细胞簇','26']]);
  if(idx<0)return ()=>{
    showTitle();scene.innerHTML=search+'<div class="card loading">未找到该基因。请检查基因符号或使用上方快捷查询。</div>';setupSearch(g,upper);
  };
  return ()=>showGene({projection,g,upper,idx,symbol,search,showTitle});
}
let stopScramble=null;
function scrambleEntrance(el){
  if(!el?.isConnected||!motion.matches||document.hidden)return;
  stopScramble?.();
  const text=el.dataset.scramble,alphabet='ACGTN',start=performance.now();
  let timer;
  stopScramble=()=>{
    clearTimeout(timer);
    el.textContent=text;
    el.classList.remove('scramble-in');
    stopScramble=null;
  };
  // 字符每 50 ms 变化一次。即使绘制帧延迟，也能在下一次换字前恢复原名。
  function tick(){
    const elapsed=performance.now()-start;
    if(!motion.matches||elapsed>=560||!el.isConnected)return stopScramble();
    const keep=Math.floor(text.length*elapsed/560),step=Math.floor(elapsed/50);
    el.textContent=text.slice(0,keep)+Array.from({length:text.length-keep},(_,i)=>alphabet[(i+step)%alphabet.length]).join('');
    timer=setTimeout(tick,Math.min(50,560-elapsed));
  }
  el.classList.add('scramble-in');
  tick();
}
function showGene({projection,g,upper,idx,symbol,search,showTitle}){
  const {single,stats,expr,values}=projection,state=readRouteState(),selectedCluster=state.cluster;
  showTitle();
  const hits=stats.reduce((s,v)=>s+v.n,0),sub=idx<g.hvg?'高变基因':single?'增补标记':'仅簇级统计';
  const title=`<div class="geneTitle"><h2 data-scramble="${safe(symbol)}">${safe(symbol)}</h2><span class="badge">${sub}</span></div>`;
  const summary=`<span class="hits">检出 <b>${fmt(hits)}</b> 个细胞 · ${pct(hits,cells.n)}</span>`;
  note.innerHTML=icon('info')+'<span>检出率按簇内 UMI &gt; 0 的细胞占比计算。均值包含零值，单位为 log1p（每万 UMI）。2,000 个高变基因及 4 个增补标记提供逐细胞投影。点击簇可返回图谱。</span>';
  const spatialLink='<a class="link sync-link" href="'+routeHref({view:'space',gene:symbol})+'">空间权重 →</a>';
  if(single){
    const high=projection.high;
    scene.innerHTML=search+plotShell(title+'<div class="actions">'+summary+spatialLink+tool('save','下载表达图')+'</div>',
      '<div class="sideTitle"><h2>各簇表达</h2><span>按检出率排序</span></div>'+bars(stats,false,selectedCluster),'genes');
    $('.caption').innerHTML=scaleKey('表达量 · log1p','≥ '+high)+'<span>色阶上限为阳性细胞 P99</span>';
    graph=new Scatter(cells,{kind:'gene',desc:symbol+' · 逐细胞表达',foot:'GSE131907 · log1p · P99 = '+high,
      values:expr,groups:values,palette:ramp,focus:selectedCluster==null?null:+selectedCluster,focusGroups:cells.cluster,
      tip:i=>tipCell(i,'<br>'+safe(symbol)+' · '+(expr[i]/4096).toFixed(3)),
      click:i=>commitRoute({view:'atlas',cluster:cells.cluster[i],gene:symbol})});
  }else{
    scene.innerHTML=search+`<div class="layout genes"><section class="card fullstats">
      <div class="toolbar">${title}${summary}</div>${bars(stats,true,selectedCluster)}</section>
      <aside class="card inside"><h2>簇级检出与均值</h2><p>这个基因没有逐细胞分片。左表列出全部 26 个簇的实际统计量。</p>
      <p class="quiet">回到图谱可按簇均值着色。选择快捷基因可查看逐细胞表达分布。</p>${spatialLink}
      <h3>检出率最高的簇</h3><a class="link" href="${routeHref({view:'atlas',cluster:stats[0].i,gene:symbol})}">${cName(stats[0].i)} →</a></aside></div>`;
  }
  setupSearch(g,upper);
  const chosen=$('.bars .chosen');
  if(chosen&&!mobile()){
    const list=chosen.parentElement;
    list.scrollTop=chosen.getBoundingClientRect().top-list.getBoundingClientRect().top-list.clientHeight/2;
  }
  if(motion.matches){
    const symbolTitle=$('[data-scramble]',scene);
    requestAnimationFrame(()=>scrambleEntrance(symbolTitle));
  }
}
function decodeSpots(raw) {
  const n=3858;
  if(raw.byteLength!==n*69)throw Error('空间分片长度异常');
  const x=new Uint16Array(raw,0,n),y=new Uint16Array(raw,2*n,n);
  const minX=Math.min(...x),minY=Math.min(...y);
  const w=Math.max(...x)-minX,h=Math.max(...y)-minY;
  const tls=new Uint8Array(raw,68*n,n);
  const region=Array.from(tls.keys()).filter(i=>tls[i]===1);
  const pitch=Math.min(...Array.from(x,(_,i)=>i?Math.hypot(x[i]-x[0],y[i]-y[0]):Infinity));
  return {n,aspect:w/h,x:Float32Array.from(x,u=>(u-minX)/w),y:Float32Array.from(y,v=>(v-minY)/h),
          weights:new Float32Array(raw,n*4,n*16),region,tls,pitch:pitch/w};
}
// 弦图只在首次进入时下载，首页不加载通路数据和绘图逻辑。
async function chordView(state){
  const {showChord}=await import('./chord.js?v=21b');
  return ()=>showChord(state);
}
async function spaceView(state,seq) {
  const [raw,projection]=await Promise.all([get('spots.bin'),state.gene?loadGeneProjection(state.gene,seq,true):null]);
  if(seq!==sequence)return;
  return ()=>showSpace(raw,projection,state);
}
function showSpace(raw,projection,state){
  const d=decodeSpots(raw);
  // 每个大类先汇总检出数和细胞数。没有显式选择时，定位检出率最高的已注释大类。
  // 切片只有 Tangram 权重。保留各 spot 原值，不把参考队列的检出率当作空间表达。
  const byType=atlas.types.map(()=>({hits:0,n:0}));
  for(const r of projection?.stats||[]){
    const c=atlas.clusters[r.i];
    if(c.type<0)continue;
    byType[c.type].hits+=r.n;
    byType[c.type].n+=c.n;
  }
  const rates=byType.map(r=>r.n?r.hits/r.n:0);
  const highest=Math.max(...rates);
  const manual=state.type!=null&&state.type<atlas.types.length;
  const pending=state.type===16||(state.cluster!=null&&!manual);
  const current=manual?state.type:highest?rates.indexOf(highest):4;
  const w=d.weights.subarray(current*d.n,(current+1)*d.n);
  const max=Math.max(...w);
  const groups=Uint8Array.from(w,v=>Math.round(255*v/max));
  heading('空间权重图','10x Visium　/　肺鳞癌切片',[['组织内 spot','3,858'],['细胞大类','16'],['候选区 spot','142']]);
  const picker=`<label class="pick"><span>细胞类型</span><select aria-label="细胞类型">${atlas.types.map((s,i)=>`<option value="${i}" ${i===current?'selected':''}>${s}</option>`).join('')}</select></label>`;
  let geneChip='';
  if(projection?.stats.length){
    const {hits,n}=byType[current];
    const reason=manual?'':highest?'已定位到参考检出率最高的大类。':'已注释大类均未检出。';
    geneChip='<div class="linked-rate"><a class="link sync-badge" href="'+routeHref({view:'gene'})+'">'+safe(projection.symbol)+' · '+shortTypes[current]+' 检出率 '+pct(hits,n)+' →</a>'+
      '<p class="quiet">单细胞参考中检出 '+fmt(hits)+' / '+fmt(n)+'。'+reason+'颜色表示该类模型权重。此页不提供逐点基因表达。</p></div>';
  }else if(projection)geneChip='<p class="quiet">未找到该基因，显示模型权重。</p>';
  if(pending)geneChip='<p class="quiet">待复核细胞没有对应的空间权重。当前展示'+shortTypes[current]+'，可切换大类。</p>'+geneChip;
  scene.innerHTML=plotShell(picker+'<div class="actions">'+sw('TLS 候选区')+tool('save','下载空间图')+'</div>',
    `<div class="sideTitle"><h2>区域解读</h2><span class="badge amber">跨病理探索</span></div>
    <div class="inside explore">
    <div><p class="overline">${dot('#cc6318')}B 谱系聚集区</p>
    <h2>未成熟 TLS 候选</h2>
    <p>以肺腺癌为参考，探索独立肺鳞癌切片。按 B 谱系权重前 10% 的点，标出六邻接下最大的连通区域。切换细胞类型时，候选边界保持固定。</p>
    <div class="summary"><div><strong>142</strong>区内 spot</div><div><strong>100</strong>检出 CD79A</div></div></div>
    <div>${geneChip}<h3>${atlas.types[current]} · 平均权重</h3>
    ${[true,false].map(inside=>{
      const a=w.filter((_,i)=>Boolean(d.tls[i])===inside),v=a.reduce((s,t)=>s+t,0)/a.length;
      return `<div class="avg"><span>${inside?'区内':'区外'}</span><span class="track"><i style="width:${100*v/max}%"></i></span><b>${v.toFixed(4)}</b></div>`;
    }).join('')}
    <p class="quiet">条长以全片该类的单点最大权重为上限。模型权重无法直接换算成细胞比例。</p>
    <a class="link" target="_blank" rel="noopener" href="https://github.com/2427272221/fushiproj/blob/main/notes/13_tls_ilc.md">核对 TLS 证据 ${icon('external')}</a></div></div>`,'spatial');
  $('.pick select').onchange=e=>commitRoute({view:'space',cluster:null,type:+e.target.value,mode:'type',origin:null});
  $('.axes').remove();
  $('.caption').innerHTML=scaleKey('模型权重',max.toFixed(3))+'<span id="tlsKey"><i class="ring"></i> TLS 候选区</span>';
  note.innerHTML=icon('info')+'<span>肺腺癌参考投影至一张独立肺鳞癌切片，采用 Tangram 验证模型。仅探索空间定位，无法验证肺腺癌配对差异或确诊三级淋巴结构（TLS）。</span>';
  const instruction='悬停或点按 spot 查看权重';
  $('.spatial .plot').insertAdjacentHTML('beforebegin',`<div class="lens-bar">
    <b>3× 放大镜</b><span id="spot-info" role="status">${instruction}</span>
    <button class="link" id="locate-tls">定位候选区</button></div>`);
  const glass=$('.spatial .bubble');
  glass.classList.add('loupe');
  glass.innerHTML='<canvas aria-hidden="true"></canvas>';
  glass.insertAdjacentHTML('afterend','<i class="spot-target" hidden></i>');
  const opts={space:true,kind:'space',desc:atlas.types[current]+' · 空间权重',foot:'肺鳞癌 · 跨病理探索 · 0 – '+max.toFixed(3),
    tls:true,groups,hint:instruction,tip:i=>`权重 <b>${w[i].toFixed(4)}</b> · ${d.tls[i]?'TLS 候选区内':'TLS 候选区外'}`};
  graph=new Scatter(d,opts);
  const locate=$('#locate-tls');
  // 取离候选区几何中心最近的实际 spot。手动定位时复位视窗，不用插值构造权重。
  locate.onclick=()=>{
    const mean=v=>d.region.reduce((s,i)=>s+v[i],0)/d.region.length;
    const x=mean(d.x),y=mean(d.y);
    const dist=i=>Math.hypot((d.x[i]-x)*d.aspect,d.y[i]-y);
    const spot=d.region.reduce((a,b)=>dist(a)<dist(b)?a:b);
    graph.reset();
    const currentGraph=graph;
    requestAnimationFrame(()=>{if(graph===currentGraph&&opts.tls)graph.inspectSpot(spot)});
  };
  $('.switch input').onchange=e=>{
    opts.tls=e.target.checked;
    $('#tlsKey').hidden=locate.hidden=!opts.tls;
    graph.schedule();
  };
}

// 每条线连接该类两侧的汇总中位数。配对差值及其区间从配对统计表单独读取。
async function compareView(state,seq) {
  const data=await get('effects.json');
  if(seq!==sequence)return;
  return ()=>showCompare(data,state);
}
function showCompare(data,state){
  heading('配对组成变化','GSE131907　/　手术样本',[['配对患者','10 对'],['纳入细胞','77,858'],['稳健变化','7 / 16']]);
  const pending=state.type===16||(state.cluster!=null&&state.type==null);
  const selected=pending?-1:state.type==null?0:data.findIndex(d=>d.type===state.type);
  const rows=data.map((d,i)=>{
    const a=d.normal[1],b=d.tumor[1],v=d.clr;
    const y0=46-a*1.38,y1=46-b*1.38;
    return `<a class="effectRow ${i===selected?'chosen':''}" href="${routeHref({view:'compare',type:d.type,cluster:d.type===state.type?state.cluster:null,mode:'type',origin:null})}" ${i===selected?'aria-current="true"':''}>
      <strong><i aria-hidden="true">0${i+1}</i>${shortTypes[d.type]}</strong>
      <span class="slope"><span>${a.toFixed(2)}</span>
        <svg viewBox="0 0 78 52" aria-hidden="true">
          <path d="M6 46H72M6 5H72" stroke="var(--rule)" stroke-dasharray="3 4"/>
          <path d="M6 ${y0}L72 ${y1}" stroke="currentColor" stroke-width="1.5"/>
          <circle cx="6" cy="${y0}" r="4" fill="${starOrigins[0]}"/><circle cx="72" cy="${y1}" r="4" fill="${starOrigins[1]}"/>
        </svg><span>${b.toFixed(2)}</span>
      </span>
      <span class="delta ${v<0?'neg':''}"><span><i style="width:${Math.abs(v)/3.3*50}%"></i></span><b>${sign(v)}</b></span>
      <span class="qval">${d.q.toFixed(5)}</span></a>`;
  }).join('');
  const r=data[selected];
  scene.innerHTML=`<div class="layout comparison">
    <section class="card effects">
      <div class="toolbar"><h2>7 项稳健变化</h2><div class="keys">${dot(starOrigins[0])}正常 ${dot(starOrigins[1])}肿瘤</div></div>
      <div class="effectRow tableHead"><span>细胞大类</span><span>两侧中位数（%）</span><span>配对 ΔCLR</span><span>BH q</span></div>
      ${rows}
      <p class="quiet lineNote">连线表示 10 对样本两侧的比例中位数（统一纵轴 0–30%）。点击任一行查看配对差值。</p>
    </section>
    <aside class="card">
      <div class="sideTitle"><h2>配对差值</h2><span>肿瘤 − 正常</span></div>
      <div class="inside detail" aria-live="polite">
        ${!r?`<h2>${pending?'待复核':atlas.types[state.type]}</h2>
        <p>${pending?'待复核细胞未纳入 16 个大类的配对比较。':'该大类未列入 7 项稳健变化。可在表中选择其他大类查看配对结果。'}</p>
        <a class="link" href="${routeHref({view:'atlas'})}">返回图谱 →</a>`:`
        <h2>${atlas.types[r.type]}</h2>
        <div class="effectBig ${r.delta<0?'neg':''}">${sign(r.delta)} <small>个百分点</small></div>
        <div>患者内比例差中位数</div>
        <p class="quiet">95% CI　${sign(r.ci[0])} 至 ${sign(r.ci[1])} 个百分点</p>
        <div class="quartiles"><div>组织<span>中位数 [Q1, Q3] %</span></div>
          ${[r.normal,r.tumor].map((t,i)=>`<div>${origins[i]}<span>${t[1].toFixed(2)} [${t[0].toFixed(2)}, ${t[2].toFixed(2)}]</span></div>`).join('')}
        </div>
        <h3>患者内 CLR 变化方向</h3>
        <div class="split"><i style="width:${10*r.up}%"></i></div>
        <div class="directions"><span>上升 ${r.up} 对</span><span>下降 ${r.down} 对</span></div>
        <p class="quiet">每位患者等权。逐对计算差值再取中位数，结果可能与两侧中位数之差不同。</p>
        <a class="link" href="${routeHref({view:'atlas',type:r.type,cluster:null,mode:'type',origin:null})}">在图谱中高亮 →</a>`}
      </div>
    </aside>
  </div>
  <details class="method"><summary>统计口径与稳健判据</summary><div>
    <p>各样本以 16 类有效细胞为分母，含跨谱系增殖状态，排除簇 23–25。对零比例作乘法替换后，中心化对数比 CLR 表示该类相对于全部组分几何均值的自然对数比。ΔCLR 为 10 位患者各自肿瘤减正常的 CLR 差中位数。</p>
    <p>配对 CLR 差做双侧精确 Wilcoxon 符号秩检验，16 项一起用 BH 校正。q &lt; 0.05 且与含活检、仅手术两套敏感性分析方向一致才列为稳健。原始比例差的逐项 95% 区间来自 10,000 次患者配对重采样。</p>
  </div></details>`;
  note.innerHTML=icon('info')+'<span>仅表示相对组成变化，不能推断绝对细胞数增减。q 值对应 16 类配对 CLR 检验。页面只展示汇总值，不提供个人轨迹。</span>';
}
// 20A · 仅桌面精细指针启用。换视图、离开窗口或更改系统偏好时立即撤掉临时状态。
const motion=matchMedia('(min-width:801px) and (hover:hover) and (pointer:fine) and (prefers-reduced-motion:no-preference) and (forced-colors:none)');
let magnet,pointerFrame=0,countFrame=0,transition;
function clearPointer(){
  cancelAnimationFrame(pointerFrame);pointerFrame=0;
  magnet?.style.removeProperty('--pull-x');
  magnet?.style.removeProperty('--pull-y');
  magnet=null;
}
function trackPointer(event){
  if(event.pointerType==='touch'||event.buttons){clearPointer();return}
  if(document.body.dataset.view==='atlas')return;
  const button=event.target.closest('.repo,#query button');
  if(magnet!==button)clearPointer();
  if(!button)return;
  magnet=button;
  cancelAnimationFrame(pointerFrame);
  pointerFrame=requestAnimationFrame(()=>{
    pointerFrame=0;
    const box=button.getBoundingClientRect();
    const x=event.clientX-box.left,y=event.clientY-box.top;
    button.style.setProperty('--pull-x',((x/box.width-.5)*7).toFixed(1)+'px');
    button.style.setProperty('--pull-y',((y/box.height-.5)*5).toFixed(1)+'px');
  });
}
function endCount(){
  cancelAnimationFrame(countFrame);countFrame=0;
  $$('#metrics .rolling').forEach(el=>{el.classList.remove('rolling');$('span',el)?.remove()});
}
function countMetrics(){
  // 仅标题栏内完整的整数允许滚动。q 值、比率、样本单位与图内标注均不参与。
  const entries=[];
  for(const el of $$('#metrics dd')){
    const text=el.textContent;
    if(!/^\d{1,3}(,\d{3})*$/.test(text))continue;
    const layer=document.createElement('span');
    layer.setAttribute('aria-hidden','true');
    el.classList.add('rolling');el.append(layer);
    entries.push([layer,Number(text.replaceAll(',',''))]);
  }
  const start=performance.now();
  function tick(now){
    const progress=Math.min(1,Math.max(0,(now-start)/620));
    if(progress===1){endCount();return}
    for(const [layer,n] of entries)layer.dataset.value=fmt(Math.floor(n*(1-(1-progress)**3)));
    countFrame=requestAnimationFrame(tick);
  }
  tick(start);
}
function stopEffects(){
  clearPointer();endCount();
  stopScramble?.();
  transition?.skipTransition();transition=null;
}
function syncMotion(){
  stopEffects();
  if(motion.matches)document.addEventListener('pointermove',trackPointer,{passive:true});
  else document.removeEventListener('pointermove',trackPointer);
}
motion.addEventListener?.('change',syncMotion);
document.documentElement.addEventListener('pointerleave',clearPointer);
window.addEventListener('blur',clearPointer);
document.addEventListener('visibilitychange',()=>{if(document.hidden)stopEffects()});
syncMotion();

// 数据仍按原路径懒加载。仅在目标就绪后捕获两帧，避免等待网络期间冻结旧画面。
async function present(paint,animate){
  if(!animate||!motion.matches||document.hidden||!document.startViewTransition)return paint();
  let change;
  try{change=document.startViewTransition(paint)}catch{return paint()}
  transition=change;
  change.ready.catch(()=>{}); // 快速连点、切到后台等情况允许浏览器跳过动画。
  change.finished.then(()=>{if(transition===change)transition=null},()=>{});
  await change.updateCallbackDone;
}
async function route(){
  lastRoute=location.href;
  const seq=++sequence;
  applyPresentation();
  stopEffects();
  graph?.destroy();graph=null;
  const state=presentMode()?{view:'atlas',mode:'type',gene:'',type:null,cluster:null,origin:null}:readRouteState(),page=state.view;
  if(!narrativeRoot.hidden){closeNarrative();window.scrollTo(0,0)}
  const cover=!location.search&&!location.hash;
  const wasCover=document.body.classList.contains('cover');
  document.body.classList.toggle('cover',cover);
  document.body.dataset.view=page;
  $('#story').hidden=!cover;
  const nav=$('nav [aria-current]'),newPage=nav?.dataset.page!==page;
  $$('nav a').forEach(a=>a.removeAttribute('aria-current'));
  const chapter=$('nav [data-page="'+page+'"]');
  if(!cover)chapter.setAttribute('aria-current','page');
  if(!cover&&mobile())chapter.scrollIntoView({block:'nearest',inline:'nearest'});
  note.textContent='';
  if(seq>1&&(newPage||presentMode()||cover!==wasCover))window.scrollTo(0,0);
  const morph=Boolean(nav&&newPage&&motion.matches&&document.startViewTransition&&$('.layout',scene));
  const timer=setTimeout(()=>{
    if(seq!==sequence)return;
    const status='<div role="status" class="loading">正在载入图谱数据…</div>';
    if(morph)scene.insertAdjacentHTML('beforeend',status);
    else scene.innerHTML=status;
  },180);
  try {
    await initial;
    if(seq!==sequence)return;
    const linked=linkedState(state);
    const paint=await ({atlas:atlasView,gene:geneView,space:spaceView,compare:compareView,chord:chordView})[page](linked,seq);
    if(seq!==sequence)return;
    clearTimeout(timer);
    $('.loading',scene)?.remove();
    syncNav();
    await present(()=>{if(seq===sequence)paint()},morph);
    if(seq!==sequence)return;
    // 只在新的一级视图启动，首屏先交给画布绘制，选簇和换基因不会反复滚数。
    if(newPage&&page!=='atlas'&&motion.matches)requestAnimationFrame(()=>{
      if(seq!==sequence||!motion.matches||document.hidden)return;
      countMetrics();
    });
    if(seq===sequence && !newPage && page==='compare' && innerWidth<=800) $('.comparison aside').scrollIntoView({block:'nearest'});
  }catch(e){
    if(seq!==sequence)return;
    console.error(e);
    $('#signature[open]')?.close();
    scene.innerHTML='<div class="card loading">图谱数据未能载入，请检查网络。 <button class="link">重新加载</button></div>';
    $('button',scene).onclick=()=>location.reload();
  }finally{clearTimeout(timer)}
}
// 同一次 hash 历史跳转可能同时触发 popstate 与 hashchange，只渲染一次。
let lastRoute=location.href;
function restoreRoute(){
  if(lastRoute!==location.href)route();
}
window.addEventListener('hashchange',restoreRoute);
window.addEventListener('popstate',restoreRoute);
installRouteLinks();
route();

// 20C · 把 26 个簇的比例按最大余数法分配到整数名额，再在簇内无放回等概率抽取。
// 只保留公开画布中的行下标，不另存坐标，也不把待复核的小簇归入已注释的大类。
function signatureSample(size){
  const left=atlas.clusters.map(c=>c.n);
  const quotas=left.map(n=>n*size/cells.n),need=quotas.map(Math.floor);
  const order=left.map((_,i)=>i).sort((a,b)=>(quotas[b]-need[b])-(quotas[a]-need[a]));
  const extra=size-need.reduce((a,b)=>a+b,0);
  for(let i=0;i<extra;i++)need[order[i]]++;
  let seed=131907,at=0;
  const ids=new Uint32Array(size);
  for(let i=0;i<cells.n;i++){
    seed=(Math.imul(1664525,seed)+1013904223)>>>0;
    const c=cells.cluster[i];
    if(seed/4294967296*left[c]--<need[c]){
      ids[at++]=i;
      need[c]--;
    }
  }
  return ids;
}

// 每粒只上传一次。沿螺旋轴匹配终点的投影秩，让相邻粒子成束舒展，避免全屏随机对穿。
function signatureFlow(canvas,ids,box){
  const gl=canvas.getContext('webgl',{antialias:false,depth:false,failIfMajorPerformanceCaveat:true});
  if(!gl)return null;
  const program=gl.createProgram();
  function attach(kind,source){
    const shader=gl.createShader(kind);
    gl.shaderSource(shader,source);
    gl.compileShader(shader);
    gl.attachShader(program,shader);
    gl.deleteShader(shader);
  }
  attach(gl.VERTEX_SHADER,`
    precision highp float;
    attribute vec2 target;
    attribute vec3 color;
    attribute vec4 helix;
    uniform vec2 extent;
    uniform float time, diameter;
    varying vec4 ink;
    void main(){
      float u=helix.x, strand=helix.y, noise=helix.z, spread=helix.w;
      float age=clamp((time-.42)*.5,0.,1.);
      float onset=.40*u+.045*noise;
      float p=smoothstep(onset,onset+.555,age);
      float phase=u*16.65-.36+time*.85;
      float depth=cos(phase)*strand;
      vec2 axis=normalize(vec2(1.,-.54)), normal=vec2(-axis.y,axis.x);
      float radius=.157+.007*cos(phase*2.);
      vec2 start=axis*((u-.5)*1.04+depth*.026)+normal*(sin(phase)*strand*radius+spread);
      float arc=p*(1.-p)*4.;
      vec2 drift=normal*(.088*strand+.075*sin(u*10.+3.*p)+noise*.045)
                 +axis*(.045*cos(phase+3.*p)+spread*1.6);
      vec2 point=mix(start*.86,target,p)+arc*drift;
      gl_Position=vec4(point*extent*vec2(1.,-1.),0.,1.);
      float tint=smoothstep(.16,.88,p);
      float light=.5+.5*depth;
      float size=mix(.65+light*.5,1.,p);
      gl_PointSize=diameter*size;
      vec3 teal=mix(vec3(.18,.48,.56),vec3(.59,.97,.91),light);
      ink=vec4(mix(teal,color,tint),mix(.36+.48*light,.88,p));
    }`);
  attach(gl.FRAGMENT_SHADER,`
    precision mediump float;
    varying vec4 ink;
    void main(){
      float a=ink.a*(1.-smoothstep(.23,.5,length(gl_PointCoord-.5)));
      gl_FragColor=vec4(ink.rgb*a,a);
    }`);
  gl.linkProgram(program);
  if(!gl.getProgramParameter(program,gl.LINK_STATUS))return null;
  gl.useProgram(program);
  const {w,h,sy,ratio}=box;
  gl.uniform2f(gl.getUniformLocation(program,'extent'),2*sy/w,2*sy/h);
  gl.uniform1f(gl.getUniformLocation(program,'diameter'),Math.max(2.35,sy/195)*ratio);
  const time=gl.getUniformLocation(program,'time');
  const rgb=starTypes.map(hex=>hex.slice(1).match(/../g).map(v=>parseInt(v,16)/255));
  const points=new Float32Array(ids.length*9);
  const {x,y,type,aspect}=cells;
  const along=i=>x[i]*aspect-.54*y[i];
  ids.sort((i,j)=>along(i)-along(j));
  let seed=20;
  const rand=()=>((seed=Math.imul(1664525,seed)+1013904223>>>0)/4294967296);
  for(let j=0;j<ids.length;j++){
    const i=ids[j],k=j*9;
    points[k]=(x[i]-.5)*aspect;points[k+1]=y[i]-.5;
    points.set(rgb[type[i]],k+2);
    // 两条带状链及 36 组横档共用同一批粒子。疏密、明暗只影响示意起点。
    const rung=j%5===0,u=j/(ids.length-1);
    points[k+5]=rung?(Math.floor(u*36)+.5)/36+(rand()-.5)*.003:u;
    points[k+6]=rung?rand()*2-1:(j%2?1:-1)+(rand()-.5)*.08;
    points[k+7]=rand();
    points[k+8]=(rand()+rand()+rand()-1.5)*(rung ? .003 : .016);
  }
  gl.bindBuffer(gl.ARRAY_BUFFER,gl.createBuffer());
  gl.bufferData(gl.ARRAY_BUFFER,points,gl.STATIC_DRAW);
  for(const [name,n,offset] of [['target',2,0],['color',3,2],['helix',4,5]]){
    const loc=gl.getAttribLocation(program,name);
    gl.enableVertexAttribArray(loc);
    gl.vertexAttribPointer(loc,n,gl.FLOAT,false,36,offset*4);
  }
  gl.enable(gl.BLEND);
  gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
  return seconds=>{
    gl.clear(gl.COLOR_BUFFER_BIT);
    gl.uniform1f(time,seconds);
    gl.drawArrays(gl.POINTS,0,ids.length);
  };
}

// 签名幕在与封面完全相同的画幅着陆，淡出时由全量细胞和簇引线原位接替。
function showSignature(root){
  const field=$('#sig-field'),title=$('#sig-title span');
  const text=title.textContent, compact=mobile()||matchMedia('(pointer:coarse)').matches;
  const ids=signatureSample(compact?8000:16000);
  const weak=navigator.hardwareConcurrency<=2 || navigator.deviceMemory<=2 || navigator.connection?.saveData;
  let frame,timer,canvas;
  function stop(){
    cancelAnimationFrame(frame);
    clearTimeout(timer);
    motion.removeEventListener?.('change',still);
    window.removeEventListener('resize',still);
    document.removeEventListener('visibilitychange',background);
    title.textContent=text;
  }
  function background(){if(document.hidden)root.close()}
  root.addEventListener('close',stop,{once:true});
  function prepare(){
    const w=field.clientWidth,h=field.clientHeight,ratio=Math.min(devicePixelRatio||1,2);
    const sy=coverScale(w,h,cells.aspect);
    canvas?.remove();
    canvas=document.createElement('canvas');
    canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);
    field.prepend(canvas);
    return {w,h,sy,ratio};
  }
  function land({w,h,sy},moving){
    root.dataset.phase='umap';
    $('#sig-stage').textContent='UMAP · 抽样 '+fmt(ids.length);
    timer=setTimeout(()=>{
      if(!root.open)return;
      if(moving&&motion.matches){
        root.animate([{opacity:1},{opacity:0}],{duration:240,fill:'forwards'}).onfinish=()=>root.close();
      }else root.close();
    },moving?530:850);
  }
  function still(){
    if(!root.open)return;
    stop();
    root.dataset.mode='static';
    const box=prepare(),{w,h,sy,ratio}=box;
    const c=canvas.getContext('2d');
    if(!c){root.close();return}
    c.scale(ratio,ratio);
    c.globalAlpha=.83;
    const radius=Math.max(.77,sy/(compact?330:450));
    // 静态路径只画一次，不申请 WebGL 上下文，不启动动画循环。
    for(const i of ids){
      c.fillStyle=starTypes[cells.type[i]];
      c.beginPath();
      c.arc(w/2+(cells.x[i]-.5)*sy*cells.aspect,h/2+(cells.y[i]-.5)*sy,radius,0,Math.PI*2);
      c.fill();
    }
    land(box,false);
  }
  if(!motion.matches||compact||weak||!root.animate)return still();
  const box=prepare();
  let draw;
  try{draw=signatureFlow(canvas,ids,box)}catch{/* 驱动拒绝初始化时切到静态图。 */}
  if(!draw)return still();
  canvas.addEventListener('webglcontextlost',still,{once:true});
  motion.addEventListener?.('change',still);
  window.addEventListener('resize',still,{once:true});
  document.addEventListener('visibilitychange',background);
  root.dataset.mode='flow';
  root.dataset.phase='dna';
  const letters=Array.from(text,(_,i)=>{
    const el=document.createElement('i');
    el.className='base';
    el.textContent='ACGTA'[i];
    return el;
  });
  title.replaceChildren(...letters);
  let last=-1,start;
  function advanceSignature(now){
    if(!root.open)return;
    start??=now;
    const ms=now-start;
    if(ms>=420&&root.dataset.phase==='dna')root.dataset.phase='flow';
    const step=Math.floor(ms/68);
    if(step!==last&&last<21){
      last=step;
      letters.forEach((el,i)=>{
        const decoded=step>=7+3*i;
        el.classList.toggle('base',!decoded);
        el.textContent=decoded?text[i]:'ACGT'[(step*3+i+i*step)%4];
      });
      if(step>=21)title.textContent=text;
    }
    draw(ms/1000);
    if(ms<2420)frame=requestAnimationFrame(advanceSignature);
    else land(box,true);
  }
  // 先提交静止的第一帧，等驱动完成冷启动后，再按浏览器时间轴推进。
  draw(0);
  frame=requestAnimationFrame(()=>{if(root.open)frame=requestAnimationFrame(advanceSignature)});
}
