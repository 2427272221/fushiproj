import {styles,packed,percent} from './tools.js?v=43';
import {classify,parseTable,limit} from './mapper.js?v=43';

let payload;
export async function prepare(ui){
  const [ref,examples]=await (payload??=Promise.all([packed('reference'),packed('examples'),styles()]).catch(e=>{payload=null;throw e}));
  return ()=>mount(ui,ref,examples.demos);
}

function mount({scene,note,heading,atlas,cells,starTypes,clusterMedians,safe},ref,demos){
  heading('参考映射','GSE131907　/　Reference mapping',[['参考细胞','96,699'],['细胞大类','16'],['参考簇','26']]);
  note.textContent='本地计算 · CSV 仅在当前浏览器内解析和计算，不上传服务器，不写入网址或本地存储。';
  const names=[...atlas.types,'待复核','未分配'],colors=[...starTypes,'#c3bdb6'];
  const positions=clusterMedians();
  scene.innerHTML=`<section class="lab lab-map">
    <div class="lab-bar">
      <div class="choices" role="group" aria-label="选择合成示例">
        <strong>合成示例 <small>每组 200 个细胞</small></strong>
        ${demos.map(({name},i)=>`<button data-demo="${i}" aria-pressed="false">${name} 富集</button>`).join('')}
      </div>
      <button class="open-file">选择 CSV <span aria-hidden="true">↑</span></button>
      <input type="file" accept=".csv,text/csv" aria-label="选择表达矩阵" hidden>
    </div>
    <p class="privacy"><b>仅本地计算，不上传服务器</b>　基因 × 细胞，原始非负计数，最多 5 MB、2,000 个细胞。
      <button class="format">查看格式</button></p>
    <div class="format-help" hidden>UTF-8 CSV，第一列填人类基因符号，首行填唯一的细胞名。至少匹配 5 个标记，建议提供完整基因表。每列独立归一化。<br>
      <code>gene,cell_1,cell_2<br>CD3D,2,1<br>FOXP3,3,0<br>IL7R,0,2<br>MS4A1,0,1<br>NKG7,1,4</code>
      <button class="download">下载合成示例 CSV</button></div>
    <p class="alert" role="alert" hidden></p>
    <div class="lab-meta" role="status"></div>
    <div class="lab-split">
      <section class="lab-chart">
        <div class="fig-head"><h2>图谱上的参考位置</h2><span>UMAP　/　01</span></div>
        <div class="map-frame"><canvas role="img" aria-label="参考图谱和映射位置"></canvas></div>
        <p class="key"><i></i>参考细胞　 <b>◎</b> 匹配簇中位点，圆面积随细胞数增加</p>
        <p class="muted">位置表示最近参考簇，不对查询细胞重新计算 UMAP。未分配细胞不画点。</p>
      </section>
      <aside>
        <div class="fig-head"><h2>类型构成</h2><button data-reset>全部类型</button></div>
        <div class="map-bars"></div>
        <div class="fig-head"><h2>每细胞置信度</h2><span class="conf-n"></span></div>
        <div class="conf" role="group" aria-label="相对分差分布"></div>
        <p class="muted conf-label">相对分差越大，前两类越容易区分。分值未经概率校准。</p>
        <div class="map-focus" aria-live="polite"></div>
      </aside>
    </div>
    <details class="lab-method"><summary>映射方法与边界</summary>
      <p>使用定版图谱的 26 个簇和 16 大类的表达质心，共 ${ref.genes.length} 个标记。按每细胞总量归一化至一万并取 log1p，只对输入中存在的标记计算余弦相似度。簇得分取簇相似度的 80% 与所属大类相似度的 20%。簇 23–25 只用簇相似度，归入待复核。</p>
      <p>每类取最高簇分。置信度为前两类得分之差除以第一名得分。并列或标记表达全零时不分配。少量标记或参考外细胞可能误配。簇 3 保留 NK/细胞毒 T 混合注释，簇 9 不代表纯 Treg。合成示例源自群体均值，不能用于估计真实样本准确率。</p>
      <a href="?view=evidence#ev-E23">查阅 24B 外部参考复核 ↗</a>
    </details></section>`;
  const root=scene.firstElementChild,q=s=>root.querySelector(s),buttons=[...root.querySelectorAll('[data-demo]')];
  let result=[],focus=null,epoch=0;
  const file=q('input'),error=q('.alert'),meta=q('.lab-meta'),canvas=q('canvas');
  function plot(){
    const box=canvas.parentElement;
    const w=box.clientWidth,h=box.clientHeight;
    if(!w||!h)return;
    const ratio=Math.min(devicePixelRatio||1,2);
    canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);
    const ctx=canvas.getContext('2d');
    ctx.scale(ratio,ratio);
    const sy=Math.min((w-42)/cells.aspect,h-48),sx=sy*cells.aspect;
    const xy=(u,v)=>[(w-sx)*.5+u*sx,(h-sy)*.5+v*sy];
    ctx.fillStyle='#a9b3c2';ctx.globalAlpha=.13;
    for(let j=0;j<cells.n;j++){
      const [x,y]=xy(cells.x[j],cells.y[j]);
      ctx.fillRect(x,y,1.25,1.25);
    }
    const freq=Array(26).fill(0);
    for(const r of result)if(r.cluster>=0&&(focus==null||r.type===focus))freq[r.cluster]++;
    const used=[];
    ctx.font=(w<380?11:13)+'px system-ui';ctx.textBaseline='middle';
    freq.map((n,i)=>({n,i})).filter(v=>v.n).sort((a,b)=>b.n-a.n).forEach(({i,n},rank)=>{
      const [u,v]=positions[i], [x,y]=xy(u/65535,v/65535);
      const t=atlas.clusters[i].type,color=colors[t<0?16:t],radius=3+Math.sqrt(n/result.length)*Math.min(36,w*.085);
      ctx.beginPath();ctx.arc(x,y,radius,0,2*Math.PI);
      ctx.fillStyle=ctx.strokeStyle=color;ctx.globalAlpha=.32;ctx.fill();ctx.globalAlpha=1;ctx.lineWidth=1.7;ctx.stroke();
      ctx.beginPath();ctx.arc(x,y,2,0,2*Math.PI);ctx.fill();
      if(rank>=6)return;
      const label='C'+i+' · '+n,tw=ctx.measureText(label).width;
      const tx=Math.max(4,Math.min(w-tw-5,x-tw/2));
      for(const dy of [-radius-12,radius+13,-radius-30,radius+31]){
        const ty=y+dy;
        if(ty<10||ty>h-10||used.some(([a,b,l])=>Math.abs(ty-b)<18&&tx<a+l+5&&a<tx+tw+5))continue;
        ctx.fillStyle='#1b1a21dd';ctx.fillRect(tx-3,ty-8,tw+6,16);
        ctx.fillStyle=color;ctx.fillText(label,tx,ty);used.push([tx,ty,tw]);break;
      }
    });
    ctx.globalAlpha=1;
    canvas.setAttribute('aria-label','参考簇中位点。'+freq.map((n,i)=>n?'簇 '+i+' 有 '+n+' 个':'').filter(Boolean).join('，'));
  }
  const obs=new ResizeObserver(plot);
  obs.observe(canvas.parentElement);
  const dispose=new MutationObserver(()=>{if(!root.isConnected){obs.disconnect();dispose.disconnect();epoch++}});
  dispose.observe(scene,{childList:true});
  function highlight(){
    root.querySelectorAll('[data-type]').forEach(b=>b.setAttribute('aria-pressed',String(+b.dataset.type===focus)));
    const active=result.filter(v=>focus==null||v.type===focus),bins=Array(10).fill(0);
    for(const v of active)bins[Math.min(9,Math.floor(v.confidence*10))]++;
    const peak=Math.max(...bins,1);
    q('.conf-n').textContent=active.length+' 个细胞';
    q('.conf').innerHTML=bins.map((n,i)=>`<div title="${i*10}–${(i+1)*10}% · ${n} 个" aria-label="${i*10} 到 ${(i+1)*10}%，${n} 个" role="img"><span style="height:${69*n/peak}%"><em>${n||''}</em></span></div>`).join('')+'<small>0</small><small>0.5</small><small>1</small>';
    q('.map-focus').innerHTML=focus==null?'选择一种类型，可联动查看簇位置与置信度。':
      '<b>'+safe(names[focus])+'</b>　'+active.length+' 个'+[...new Set(active.map(r=>r.cluster))].sort((a,b)=>a-b).filter(c=>c>=0).map(c=>`<p><a href="?view=atlas&cluster=${c}&mode=cluster">簇 ${c} ↗</a> · ${active.filter(r=>r.cluster===c).length} 个　${safe(ref.markers[c].slice(0,4).join(' · '))}</p>`).join('');
    plot();
  }
  function present(rows,use,title){
    result=classify(ref,atlas.clusters,rows,use);
    focus=null;error.hidden=true;
    const freq=names.map((name,type)=>({name,type,n:result.filter(r=>r.type===type).length})).filter(d=>d.n).sort((a,b)=>b.n-a.n);
    meta.textContent=title+'　/　'+rows.length+' 个细胞　/　匹配 '+(use?.length??ref.genes.length)+' 个标记';
    q('.map-bars').innerHTML=freq.map(({name,type,n})=>`<button data-type="${type}" style="--tone:${colors[type]}"><span>${safe(name)}</span><b>${n}　${percent(n,result.length)}</b><i style="width:${100*n/result.length}%"></i></button>`).join('');
    highlight();
  }
  function demo(i){
    epoch++;
    buttons.forEach((b,j)=>b.setAttribute('aria-pressed',String(i===j)));
    present(demos[i].rows,undefined,'合成示例 · '+demos[i].name+' 富集');
  }
  buttons.forEach((b,i)=>b.onclick=()=>demo(i));
  q('.map-bars').onclick=e=>{const b=e.target.closest('button');if(b){focus=focus===+b.dataset.type?null:+b.dataset.type;highlight()}};
  q('[data-reset]').onclick=()=>{focus=null;highlight()};
  q('.format').onclick=e=>{const panel=q('.format-help');panel.hidden=!panel.hidden;e.target.setAttribute('aria-expanded',String(!panel.hidden))};
  q('.download').onclick=()=>{
    const rows=demos.find((_,i)=>buttons[i].getAttribute('aria-pressed')==='true')?.rows??demos[0].rows;
    const matrix=rows.map(([total,...pairs])=>{
      const a=Array(ref.genes.length).fill(0);
      for(let j=0;j<pairs.length;j+=2)a[pairs[j]]=pairs[j+1];
      return [...a,total-a.reduce((s,n)=>s+n,0)];
    });
    const csv=['gene,'+rows.map((_,i)=>'demo_'+(i+1)).join(','),...[...ref.genes,'__OTHER__'].map((g,i)=>g+','+matrix.map(v=>v[i]).join(','))].join('\r\n');
    const a=document.createElement('a');a.download='synthetic.csv';
    a.href=URL.createObjectURL(new Blob([csv],{type:'text/csv'}));a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000);
  };
  q('.open-file').onclick=()=>file.click();
  file.onchange=async()=>{
    const f=file.files[0];if(!f)return;
    file.value='';const id=++epoch;
    try{
      if(f.size>limit)throw Error('文件超过 5 MB（5,000,000 字节），请缩小后重试。');
      if(!/\.csv$/i.test(f.name))throw Error('请选择 CSV 文件。');
      const text=await f.text();if(id!==epoch)return;
      const {rows,use}=parseTable(text,ref.genes);
      present(rows,use,'本地 CSV');
      buttons.forEach(b=>b.setAttribute('aria-pressed','false'));
    }catch(e){
      if(id!==epoch)return;
      error.textContent=(e.message||'文件读取失败。')+' 下方保留上一次结果。';error.hidden=false;
    }
  };
  demo(0);
}
