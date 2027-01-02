// 只在详情图中安装缩放、选点、悬停和下载。
class DetailScatter extends Scatter {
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
// 仅详情视图取用。模块沿用主脚本内的单例图谱与绘图上下文。
export function exploreAtlas(state,geneProjection){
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
    opts.values=values;opts.groups=values;opts.palette=getRamp();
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
  graph=new DetailScatter(cells,opts);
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
    graph=new DetailScatter(cells,{kind:'gene',desc:symbol+' · 逐细胞表达',foot:'GSE131907 · log1p · P99 = '+high,
      values:expr,groups:values,palette:getRamp(),focus:selectedCluster==null?null:+selectedCluster,focusGroups:cells.cluster,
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
// 弦图只在首次进入时下载，首页不加载通路数据和绘图逻辑。
async function chordView(state){
  const {showChord}=await import('./chord.js?v=39m');
  return ()=>showChord(state);
}
// 在路由完成序号检查后再操作 DOM，快速切页时不覆盖新视图。
async function evidenceView(){
  const {prepareEvidence}=await import('./evidence.js?v=45');
  return prepareEvidence({scene,note,heading,safe,routeHref});
}
async function spaceView(state,seq) {
  const [{showSpace},raw,projection]=await Promise.all([
    import('./space.js?v=45'),get('spots.bin'),state.gene?loadGeneProjection(state.gene,seq,true):null
  ]);
  if(seq!==sequence)return;
  return ()=>showSpace(raw,projection,state,DetailScatter);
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
    return `<a class="effectRow ${i===selected?'chosen':''}" style="--row-index:${i}" href="${routeHref({view:'compare',type:d.type,cluster:d.type===state.type?state.cluster:null,mode:'type',origin:null})}" ${i===selected?'aria-current="true"':''}>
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

export {geneView,compareView,spaceView,chordView,evidenceView,loadGeneProjection};
