// 任务 10 重点表的预设方向，发送端固定为巨噬细胞。每行依次为接收大类、
// 配体、受体复合物、配对表达分数差中位数、上升对数、可用对数、正常池是否过门、
// 30B 中最大的两个正差之和占全部正差之和的百分比。仅用汇总结果。
// 这七行在肿瘤池均有排名。NK 对应全图混合簇，未把辅助亚群读出加入网络。
const sender=5;
const pairs=[
  [3,'IL10','IL10RA/IL10RB',.1340,10,10,false,33.2],
  [1,'CXCL9','CXCR3',.1460,8,10,false,50.7],
  [1,'CXCL10','CXCR3',.1840,9,10,false,38.7],
  [1,'CD274','PDCD1',.0350,9,10,false,48.7],
  [2,'HLA-E','KLRC1/KLRD1',.0616,8,10,true,57.6],
  [14,'VEGFA','FLT1/KDR',.1658,8,9,false,42.5],
  [14,'VEGFB','FLT1/KDR',.0648,9,9,true,57.0]
];
const types=[sender,...new Set(pairs.map(p=>p[0]))];
const pairName=([,ligand,receptor])=>ligand+'–'+receptor;
const delta=p=>'+'+p[3].toFixed(4);
const angle=i=>(i-3)*22;
const point=(a,r=174)=>[r*Math.cos(a*Math.PI/180),r*Math.sin(a*Math.PI/180)];

// 起止端在圆周上对称分布。等宽的带只编码方向与类别，不编码分数或显著性。
function ribbon(pair,i){
  const [type,ligand]=pair,a=angle(i),y=(i-3)*40;
  const [x1,y1]=point(a-7),[x2,y2]=point(a+7),[x0,y0]=point(a);
  // 三次曲线在中点的高度固定，给每条带的文字和触摸目标留出独立空间。
  const curve=(x,v,h)=>{
    const cy=(4*h-v)/3;
    return `M${-x} ${v} C${-x*.46} ${cy} ${x*.46} ${cy} ${x} ${v}`;
  };
  const cy=(4*(y+12)-y2)/3;
  const body=curve(x1,y1,y-12)+` L${point(a,181)} L${x2} ${y2}
    C${x2*.46} ${cy} ${-x2*.46} ${cy} ${-x2} ${y2} A174 174 0 0 1 ${-x1} ${y1}Z`;
  return `<g data-pair="${i}" role="button" aria-pressed="false" tabindex="0"
    aria-label="巨噬细胞到${atlas.types[type]}，${pairName(pair)}" style="--cell:${colors[type]}">
    <path class="band" d="${body}" fill="url(#band-${type})"/>
    <path class="flow" d="${curve(x0,y0,y)}"/>
    <rect x="-47" y="${y-15}" width="94" height="30" rx="15"/>
    <text y="${y}" dy=".34em">${ligand}</text>
  </g>`;
}
function node(type){
  const hub=type===sender;
  const targets=pairs.map(p=>p[0]);
  const a=hub?106:angle(targets.indexOf(type))-9,b=hub?254:angle(targets.lastIndexOf(type))+9;
  const d=`M${point(a,188)}A188 188 0 0 1 ${point(b,188)}`;
  const [x,y,text,sub]=({
    5:[-244,-14,'巨噬细胞','发送'],
    3:[98,-204,'Treg'],
    1:[233,-83,'CD8 T'],
    2:[238,66,'NK / T','混合簇'],
    14:[140,184,'内皮细胞']
  })[type];
  return `<g data-type="${type}" role="button" aria-pressed="false" tabindex="0" style="--cell:${colors[type]}"
      aria-label="联动高亮${atlas.types[type]}">
    <path d="${d}" class="arc-halo"/><path d="${d}" class="arc"/>
    <rect x="${x-49}" y="${y-21}" width="98" height="${sub?72:42}" rx="11"/>
    <text x="${x}" y="${y}" dy=".34em">${text}</text>
    ${sub?`<text class="sub" x="${x}" y="${y+32}" dy=".34em">${sub}</text>`:''}
  </g>`;
}
function diagram(){
  const gradients=types.slice(1).map(t=>`<linearGradient id="band-${t}">
    <stop stop-color="${colors[sender]}"/><stop offset="90%" stop-color="${colors[t]}"/>
  </linearGradient>`).join('');
  return `<svg class="wheel" viewBox="-300 -230 600 460" role="group" aria-label="巨噬细胞发出的七条候选通路。选弦查看配体与受体，选圆弧联动细胞类型。">
    <defs>${gradients}</defs>
    <circle r="188" fill="none" stroke="#dce9e7" stroke-width="2"/>
    <circle r="166" fill="none" stroke="#d5e6e4" stroke-width="2" stroke-dasharray="2 7"/>
    ${pairs.map(ribbon).join('')}
    ${types.map(node).join('')}
  </svg>`;
}

export function showChord(state){
  heading('细胞通讯弦图','GSE131907　/　LIANA',[['发送类型','1'],['接收类型','4'],['配体–受体对','7']]);
  scene.innerHTML=`<div class="chord-limit">${icon('info')}<strong>7 条候选在肿瘤池内均有表达富集。按 81 个预设方向校正后，7 条患者配对差异均未达显著。</strong></div>
    <div class="layout chords">
      <section class="card chord-main" aria-label="通讯弦图">
        <div class="toolbar"><h2>巨噬细胞 <span>→</span> 接收细胞</h2>
          <button class="link" id="chord-clear">${icon('reset')}重置</button>
        </div>
        <div class="wheel-wrap">${diagram()}</div>
        <div class="chord-readout" aria-live="polite" aria-atomic="true"></div>
        <div class="caption"><span id="chord-selected"></span><div id="chord-links"></div></div>
      </section>
      <aside class="card chord-side" aria-label="候选通路与配对汇总">
        <div class="sideTitle"><h2>配体–受体对</h2><span>配对中位差</span></div>
        <div class="pair-list">${pairs.map((p,i)=>`<button data-pair="${i}" aria-pressed="false" style="--cell:${colors[p[0]]}">
          ${dot(colors[p[0]])}<span>${pairName(p)}<small>${atlas.types[p[0]]}${p[0]===2?' · 候选':''}</small></span><b>${delta(p)}</b>
        </button>`).join('')}</div>
        <div class="chord-method">
          <p>表达富集不等于患者配对差异。差值取肿瘤减正常的配对表达分数差中位数。弦宽一致，不表示通讯强度。</p>
          <p>HLA-E 为 NK / 细胞毒 T 混合簇候选。两支 NK 亚群的辅助读出方向不一致。</p>
          <a class="link" target="_blank" rel="noopener" href="https://github.com/2427272221/lung-immune-atlas/blob/main/notes/10_communication.md">核对任务 10 结果 ${icon('external')}</a>
        </div>
      </aside>
    </div>`;
  const concentrated=pairs.filter(p=>p[7]>50).sort((a,b)=>b[7]-a[7]).map(p=>p[1]+' '+p[7].toFixed(1)+'%');
  note.innerHTML=icon('info')+`<span><b>患者间异质性 · 30B / E37</b>　每条方向有 9 或 10 个有效配对。逐一剔除一对（共 68 次）或两对（共 297 次）后，配对中位差始终为正。但各方向的增幅分布不同。以全部正差之和为分母，增幅最大的两对合计占比超过一半的有 ${concentrated.join('、')}。方向稳定仍未达到统计显著，81 项校正后七条配对 q 均为 0.312。
    <br><br><b>低检出对照</b>　TGFB 与 CCL5–CCR5 的 34 个方向均未通过 10% 表达门槛。其中 4 个在肿瘤池内相对随机标签富集，配对差异均未通过校正。表达证据不能证明受体结合或通路活性。</span>`;

  // 悬停或键盘聚焦只是预览。点选才写入 20D 的 type，清除冲突的簇和来源，保留基因。
  const readout=$('.chord-readout'),clear=$('#chord-clear');
  const edges=$$('[data-pair]',scene),nodes=$$('[data-type]',scene);
  let selected=state.type,locked=null;
  function preview(i=locked){
    const pair=pairs[i];
    const target=pair?.[0]??selected;
    for(const el of edges){
      const j=+el.dataset.pair,hot=i===j;
      el.classList.toggle('hot',hot);
      el.classList.toggle('dim',pair?!hot:types.includes(target)&&target!==sender&&pairs[j][0]!==target);
      el.setAttribute('aria-pressed',String(j===locked));
    }
    for(const el of nodes){
      const t=+el.dataset.type;
      el.classList.toggle('dim',types.includes(target)&&target!==sender&&t!==sender&&t!==target);
      el.setAttribute('aria-pressed',String(t===selected));
    }
    readout.innerHTML=pair?`<strong>${pairName(pair)}</strong>
      <span>巨噬细胞 → ${atlas.types[target]}${target===2?' · 候选':''}</span>
      <small>${delta(pair)}　${pair[4]}/${pair[5]} 对上升　·　前两对占正增量 ${pair[7].toFixed(1)}%　·　${pair[6]?'肿瘤池和正常池均有排名':'肿瘤池有排名，正常池未过阈值'}</small>`:
      '<strong>悬停或点按弦，查看配体–受体对</strong><small>点选圆弧或细胞名称，可在图谱和空间视图中联动查看。</small>';
  }
  function sync(){
    const label=selected==null?'':shortTypes[selected];
    $('#chord-selected').innerHTML=label?dot(colors[selected])+label+(types.includes(selected)?'':' · 未列入本图'):'选择细胞类型联动';
    $('#chord-links').innerHTML=`<a class="link" href="${routeHref({view:'atlas'})}">图谱 ↗</a><a class="link" href="${routeHref({view:'space'})}">空间 ↗</a>`;
    preview();
  }
  function select(type,i=null){
    locked=i;selected=type;
    commitRoute({view:'chord',type,mode:'type',cluster:null,origin:null},false);
    sync();
  }
  for(const el of [...edges,...nodes]){
    const i=el.hasAttribute('data-pair')?+el.dataset.pair:null;
    const activate=()=>i==null?select(+el.dataset.type):select(pairs[i][0],locked===i?null:i);
    el.onclick=activate;
    if(el.tagName==='g')el.onkeydown=e=>{
      if(e.key==='Enter'||e.key===' '){e.preventDefault();activate()}
    };
    if(i!=null){
      el.onpointerenter=e=>{if(e.pointerType!=='touch')preview(i)};
      el.onpointerleave=()=>preview();
      el.onfocus=()=>{if(el.matches(':focus-visible'))preview(i)};
      el.onblur=()=>preview();
    }
  }
  clear.onclick=()=>select(null);
  sync();
}
