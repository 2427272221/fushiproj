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
const pages=$$('nav [data-page]').map(a=>a.dataset.page);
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
    e.preventDefault();
    if(url.searchParams.has('view')&&(url.hash.startsWith('#ev-')||url.searchParams.has('target'))){
      history.pushState({},'',url.search+url.hash);route();return;
    }
    commitRoute(readRouteState(url));
  });
}
const narrativeRoot=$('#narrative'),narrativeCanvas=$('#narrative-canvas');
const narrativeReduced=matchMedia('(prefers-reduced-motion: reduce)');
let narrativeController,narrativeModulePromise,narrativeStylePromise;
// 封面不下载图版样式。并行获取两份样式，等待两者就绪后再测量画布。
let viewStyles;
function loadViewStyles(){
  if(viewStyles)return viewStyles;
  const theme=$('#atlas-theme');
  const links=['style.css?v=35a','views.css?v=35a'].map(href=>{
    const link=document.createElement('link');
    link.rel='stylesheet';link.href=href;
    return link;
  });
  viewStyles=Promise.all(links.map((link,i)=>new Promise((resolve,reject)=>{
    link.onload=resolve;
    link.onerror=()=>reject(Error('图版样式加载失败'));
    if(i===0)theme.before(link);
    else theme.after(link);
  }))).catch(error=>{
    links.forEach(link=>link.remove());
    viewStyles=null;
    throw error;
  });
  return viewStyles;
}
const isDirectEntry=()=>Boolean((location.search||location.hash)&&!presentMode());
function applyPresentation(){
  document.body.classList.toggle('present',presentMode());
  if(narrativeRoot)narrativeRoot.dataset.present=presentMode()?'1':'0';
  narrativeController?.applyPresentation();
}
function loadNarrativeStyles(){
  if(narrativeStylePromise)return narrativeStylePromise;
  narrativeStylePromise=new Promise(resolve=>{
    const link=document.createElement('link');
    link.rel='stylesheet';link.href='narrative.css?v=35a';link.dataset.narrativeStyle='1';
    link.onload=link.onerror=resolve;
    document.head.append(link);
  });
  return narrativeStylePromise;
}
async function getNarrativeController(){
  narrativeModulePromise??=import('./narrative.js?v=35a');
  const [{createNarrativeController}]=await Promise.all([narrativeModulePromise,loadNarrativeStyles()]);
  narrativeController??=createNarrativeController({root:narrativeRoot,canvas:narrativeCanvas,cells,colors:starTypes,anchors:anchorsCached('cluster'),reduced:narrativeReduced,presentMode,isDirectEntry});
  return narrativeController;
}
async function openNarrative(requested=false){
  if(!narrativeRoot||!narrativeRoot.hidden||isDirectEntry()||(!requested&&!presentMode()))return false;
  const controller=await getNarrativeController();
  if(!narrativeRoot.hidden||isDirectEntry())return false;
  controller.open(requested);
  return controller.isOpen();
}
$('#story').onclick=()=>{
  openNarrative(true).then(open=>{
    if(!open)return;
    narrativeRoot.scrollIntoView({block:'start'});
    $('[data-narrative-step]',narrativeRoot)?.focus({preventScroll:true});
  }).catch(e=>console.error('叙事模块加载失败',e));
};
function closeNarrative(){narrativeController?.close()}
applyPresentation();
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
const starTypes=['#90c7bc','#9db4d0','#b5a2e6','#ffbd68','#f09b85','#e6c890','#d78eaa','#99b8cd','#ca9dc6','#76bda0','#bbd890','#70b4be','#d2c77a','#e8a687','#6db2c7','#b8a7dc','#a0aab9'];
const starClusters=['#90c7bc','#85b9ec','#efc383','#b8a1e7','#c59a6a','#7cc6a4','#b8d495','#f09b85','#df8cac','#ffbd68','#e9ad8b','#c88ac0','#8ab6d8','#b09fdb','#5bb7ca','#8cace3','#edce92','#c3c778','#81b8a4','#cd9b9b','#b8bf7a','#80cfbb','#939ecb','#bbc6cc','#a2b1bd','#8f99ae'];
const starOrigins=['#80bddf','#efa47c'];
const shortTypes = ['CD4 T','CD8 细胞毒 T','NK / 细胞毒 T 混合簇','Treg','B 谱系','巨噬细胞','炎症单核细胞','树突状细胞','肥大细胞','肿瘤上皮（工作注释）','AT2','AT1','气道上皮','间质细胞','内皮细胞','增殖状态','待复核'];
const origins = ['正常','肿瘤'];
// 与图注色标共用五个色标点，透镜和原图仍按相同下标取色。
const stops = [[54,78,112],[64,138,166],[72,188,178],[154,220,188],[255,226,156]];
// 连续色阶只供基因和空间投影使用。
let ramp;
function getRamp(){
  return ramp??=Array.from({length:256},(_,i)=>{
    const t=i/255*4,k=Math.min(3,Math.floor(t));
    return 'rgb('+stops[k].map((n,j)=>Math.round(n+(stops[k+1][j]-n)*(t-k))).join(',')+')';
  });
}
const scaleKey = (title,max,low='0')=>`<div class="scale"><span>${title}</span><div><small>${low}</small><em></em><small>${max}</small></div></div>`;
// 解码在文档头部随数据就绪启动，路由仍等待 initial。
let graph,sequence=0;
function heading(title,source,items) {
  document.title=title+' · 肺腺癌图谱';
  $('#title').textContent=title;
  $('#folio').textContent=String(pages.indexOf(document.body.dataset.view)+1).padStart(2,'0');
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
// 重叠时沿用原数据顺序。一次写入完整底图，省去画布回读与模糊叠层。
function drawStars(ctx,d,groups,palette,ratio,l,t,sx,sy,focus,overlay=false){
  const {width:w,height:h}=ctx.canvas;

  // 先按运行环境的字节序生成 RGBA 色表，再将红蓝两通道并行混色。
  const pack=rgb=>new Uint32Array(new Uint8Array([rgb>>16,rgb>>8,rgb,255]).buffer)[0];
  const rgb=palette.map(hex=>pack(parseInt(hex.slice(1),16)));
  const muted=pack(0x55525d),bright=focus!=null;
  const power=256*Math.min(2,Math.max(1.06,sy*ratio/475))*(bright?1.55:1);
  // 封面及无选中项的星图走同一混色公式。选中、悬停和叠加仍用下方 JS。
  if(raster&&!bright&&!overlay&&d.n>0){
    try{
      const n=d.n,pal=(9*n+3)&~3,offset=pal+256*4;
      const buf=scratch(offset+4*w*h);
      // 只有首次使用未改变的解码坐标时才复用。缩放、切图和其它数据沿用原来的复制路径。
      if(preparedCoords?.x!==d.x||preparedCoords.y!==d.y){
        new Float32Array(buf,0,n).set(d.x);
        new Float32Array(buf,4*n,n).set(d.y);
      }
      preparedCoords=null;
      new Uint8Array(buf,8*n,n).set(groups);
      new Uint32Array(buf,pal,256).fill(0).set(rgb);
      const image=new Uint32Array(buf,offset,w*h);
      image.fill(pack(0x1b1a21));
      raster.draw(n,pal,offset,w,h,l,t,sx,sy,ratio,power);
      // 绘制完成后直接读取内存中的 RGBA 像素，避免分配并复制第二份整幅图像。
      ctx.putImageData(new ImageData(new Uint8ClampedArray(buf,offset,4*w*h),w,h),0,0);
      return;
    }catch{raster=null}
  }
  const img=ctx.createImageData(w,h),words=new Uint32Array(img.data.buffer);
  if(!overlay)words.fill(pack(0x1b1a21));
  const rb=0x00ff00ff,ga=0xff00ff00;
  // 两组通道共用同一权重。对每组计算 256 × 旧值 + 权重 × (新值 − 旧值)，最后取高字节。
  function put(k,r,g,a){
    const f=Math.min(256,a|0),old=words[k];
    const u=old&rb,v=old>>>8&rb;
    words[k]=(((u<<8)+Math.imul(r-u,f))>>>8&rb) |
      (((v<<8)+Math.imul(g-v,f))&ga);
  }
  for(let i=0;i<d.n;i++){
    const group=groups[i],dim=bright&&group!==focus;
    if(dim&&overlay)continue;
    const x=(l+sx*d.x[i])*ratio-.5,y=(t+sy*d.y[i])*ratio-.5;
    if(x<0||y<0||x>=w-1||y>=h-1)continue;
    const a=x|0,b=y|0,u=x-a,v=y-b,p=a+w*b;
    const color=dim?muted:rgb[group],weight=dim?82:power;
    const lo=weight*(1-v),hi=weight*v;
    const r=color&rb,g=color>>>8&rb;
    put(p,r,g,lo*(1-u));put(p+1,r,g,lo*u);
    put(p+w,r,g,hi*(1-u));put(p+w+1,r,g,hi*u);
  }
  ctx.putImageData(img,0,0);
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
    ['NK / T',-.01,.14],['AT2',-.105,.08]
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
    c.strokeStyle='#1b1a21bb';c.lineWidth=3;c.stroke();
    c.strokeStyle=starTypes[key];c.lineWidth=small?1.25:1.5;c.stroke();
    c.beginPath();c.arc(x,y,small?2.4:3.2,0,2*Math.PI);
    c.fillStyle=starTypes[key];c.fill();
    c.strokeStyle='#1b1a21';c.lineWidth=1.5;c.stroke();
    c.textAlign=sign>0?'left':'right';
    c.fillStyle='#e1e9f1';c.fillText(name,end+sign*6,ty);
  }
  c.restore();
}

// 坐标按等比例投影，视窗平移或缩放时合并到下一帧。标签只作引导，不改变点的位置。
let stopScramble=null;
class Scatter {
  constructor(data, options) {
    this.d=data;
    this.o=options;
    // 叙事舞台与探索器各有画布，探索器必须只绑定当前视图的画布。
    this.el=$('#scene canvas');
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
    const pw=Math.round(w*this.ratio),ph=Math.round(h*this.ratio);
    if(!this.o.cover||this.el.width!==pw)this.el.width=pw;
    if(!this.o.cover||this.el.height!==ph)this.el.height=ph;
    this.ctx??=this.el.getContext('2d',this.o.cover?{alpha:false,willReadFrequently:true}:{alpha:false});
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
    c.fillStyle='#1b1a21';c.fillRect(0,0,size,size);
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
      c.fillStyle='#1b1a21';c.fillRect(0,0,w,h);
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
              import('./signature.js?v=43').then(m=>{
                if(curtain.open&&sequence===1)m.showSignature(curtain);
                else if(curtain.open)curtain.close();
              }).catch(()=>curtain.close());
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
    const palette=getRamp();
    for(let i=0;i<d.n;i++)circle(i,r,palette[this.o.groups[i]]);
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

// 定版 cells.bin 的簇中位点，按簇号排列。两轴分别取右中位数，y 翻转后再取。
// 只缓存 26 对量化坐标，星图仍按原顺序绘制所有细胞。
function clusterMedians(){
  const {stamp,n,xy,cluster}=cells;
  if(n===96699&&atlas.clusters.length===26&&stamp===-316324192)return [
    [40595,30807],[49555,32124],[8504,18991],[59182,36039],[19063,12844],
    [30601,49727],[19682,53452],[45503,3386],[29026,17330],[45090,21358],
    [20689,38123],[2171,38711],[30461,8993],[21136,25956],[12417,37313],
    [27654,31518],[17475,17950],[34982,64057],[41175,56280],[27901,38961],
    [33663,56359],[10563,31093],[33871,1036],[19622,59655],[13453,59405],
    [41141,39753]
  ];
  // 替换了图谱时仍取实际坐标，按簇排序不改变细胞顺序。
  const groups=atlas.clusters.map(({n})=>[new Uint16Array(n),new Uint16Array(n)]);
  const used=new Uint32Array(groups.length);
  for(let i=0;i<n;i++){
    const id=cluster[i],j=used[id]++;
    groups[id][0][j]=xy[i];groups[id][1][j]=65535-xy[n+i];
  }
  return groups.map((pair,id)=>{
    if(used[id]!==pair[0].length)throw Error('细胞簇计数不一致');
    return pair.map(axis=>axis.sort()[axis.length>>1]);
  });
}
function anchors(mode) {
  if(mode==='origin')return null;
  const points=anchorSets.medians??=clusterMedians();
  const names=['CD4 T','CD8 T','巨噬细胞','NK / T','巨噬细胞','肿瘤上皮*','AT2','B 谱系','炎症单核','Treg','间质','肥大细胞','树突状细胞','增殖','内皮','B 谱系','巨噬细胞','气道上皮','AT1','间质','气道上皮','内皮','树突状细胞'];
  return atlas.clusters.flatMap(({type},i)=>{
    if(mode==='type'&&(i>=23||[16,19,20,21,22].includes(i)))return [];
    const [x,y]=points[i];
    return [[Math.fround(x/65535),Math.fround(y/65535),mode==='type'?names[i]:String(i),mode==='type'?type:i]];
  });
}
const anchorSets={};
const anchorsCached=key=>anchorSets[key]??(anchorSets[key]=anchors(key));
async function atlasView(state,seq) {
  if(document.body.classList.contains('cover'))return ()=>showAtlas(state);
  const mod=await import('./explore.js?v=43');
  const projection=state.gene?await mod.loadGeneProjection(state.gene,seq):null;
  if(seq!==sequence)return;
  return ()=>mod.exploreAtlas(state,projection);
}
const coverMarkup=`<a class="plate" href="?view=atlas" aria-label="进入单细胞图谱">
      <canvas aria-label="96,699 个细胞的 UMAP 星图"></canvas>
    </a><span class="figure-id">FIG. 01　/　UMAP</span>`;
// 在分片到达前完成封面的排版和画布申请，按实际 CSS 尺寸复核后再画全部点与标签。
function prepareCover(){
  scene.insertAdjacentHTML("beforeend",coverMarkup);
  const plate=scene.querySelector(".plate"),el=plate.querySelector("canvas");
  plate.dataset.pending="";plate.setAttribute("inert","");
  const ratio=Math.min(devicePixelRatio||1,2);
  const w=el.clientWidth,h=el.clientHeight;
  if(!w||!h)return;
  el.width=Math.round(w*ratio);el.height=Math.round(h*ratio);
  const ctx=el.getContext("2d",{alpha:false,willReadFrequently:true});
  if(ctx){ctx.font=(w<500?"11":"13")+'px "Microsoft YaHei",sans-serif';ctx.measureText("巨噬细胞")}
}
function showAtlas() {
  if(document.body.classList.contains('cover')){
    document.title='从基因组故障到微环境重塑 · 肺腺癌图谱';
    const prepared=scene.querySelector(".plate[data-pending]");
    if(!prepared)scene.innerHTML=coverMarkup;
    else{prepared.removeAttribute("data-pending");prepared.removeAttribute("inert")}
    graph=new Scatter(cells,{kind:'atlas',cover:true,desc:'单细胞 UMAP',groups:cells.type,
      palette:starTypes,labels:anchorsCached('type')});
    $('#story').hidden=false;
    return;
  }
}
async function detailView(state,seq){
  if(state.view==='map'||state.view==='perturb'){
    const page=state.view==='map'?import('./map.js?v=43'):import('./perturb.js?v=43');
    return (await page).prepare({scene,heading,note,atlas,cells,starTypes,clusterMedians,safe});
  }
  const mod=await import('./explore.js?v=43');
  return mod[state.view+'View'](state,seq);
}
// 20A · 仅桌面精细指针启用。换视图、离开窗口或更改系统偏好时立即撤掉临时状态。
const motion=matchMedia('(min-width:801px) and (hover:hover) and (pointer:fine) and (prefers-reduced-motion:no-preference) and (forced-colors:none)');
// 章节过渡也适用于触屏。磁吸、滚数、解码和签名幕仍按设备能力单独判断。
const chapterMotion=matchMedia('(prefers-reduced-motion:no-preference) and (forced-colors:none)');
chapterMotion.addEventListener?.('change',()=>{
  if(!chapterMotion.matches){
    document.body.classList.remove('route-enter');
    stopEffects();
  }
});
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
  if(!animate||!chapterMotion.matches||document.hidden||!document.startViewTransition)return paint();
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
  const nav=$('nav [aria-current]'),previousPage=nav?.dataset.page||'atlas',newPage=previousPage!==page;
  const routeEnter=seq>1&&(newPage||cover!==wasCover);
  document.body.classList.remove('route-enter');
  if(routeEnter)document.documentElement.dataset.transitionDirection=pages.indexOf(page)<pages.indexOf(previousPage)?'prev':'next';
  $$('nav a').forEach(a=>a.removeAttribute('aria-current'));
  const chapter=$('nav [data-page="'+page+'"]');
  if(!cover)chapter.setAttribute('aria-current','page');
  if(!cover&&mobile())chapter.scrollIntoView({block:'nearest',inline:'nearest'});
  note.textContent='';
  if(seq>1&&(newPage||presentMode()||cover!==wasCover))window.scrollTo(0,0);
  const morph=Boolean(nav&&newPage&&chapterMotion.matches&&document.startViewTransition&&$('.layout',scene));
  const timer=setTimeout(()=>{
    if(seq!==sequence)return;
    const status='<div role="status" class="loading">正在载入图谱数据…</div>';
    if(cover&&seq===1)return;
    if(morph)scene.insertAdjacentHTML('beforeend',status);
    else scene.innerHTML=status;
  },180);
  try {
    if(cover){syncNav();if(seq===1)prepareCover();await initial}
    else await Promise.all([initial,loadViewStyles()]);
    if(seq!==sequence)return;
    const linked=linkedState(state);
    const paint=await (page==='atlas'?atlasView:detailView)(linked,seq);
    if(seq!==sequence)return;
    clearTimeout(timer);
    $('.loading',scene)?.remove();
    if(!cover)syncNav();
    await present(()=>{
      if(seq!==sequence)return;
      paint();
      // 等新视图落入文档再开启动画，慢网络下旧图不会重新入场。
      if(routeEnter&&chapterMotion.matches){
        document.body.classList.add('route-enter');
        // 等到最后一行或圆弧真正播放完。慢帧也保留各行的延迟，不等待循环辉光。
        const entering=(scene.getAnimations?.({subtree:true})||[]).filter(a=>
          ['route-slide-next','route-slide-prev','composition-row-rise','chord-arc-grow'].includes(a.animationName));
        Promise.allSettled(entering.map(a=>a.finished)).then(()=>{
          if(seq===sequence)document.body.classList.remove('route-enter');
        });
      }
    },morph);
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
