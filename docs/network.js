// 手工排布主题区域。布局不表示效应量、显著性或节点强弱。
const topics=[
 ['组成与复现','E01 E02 E05 E06 E13 E24 E30 E36 E45 E57 N30 N07 N13 N22'],
 ['注释与邻域','E03 E04 E12 E16 E21 E23 E27 E39 E44 E53 N14 N16 N21 N26'],
 ['稳健性与工具','E20 E46 E47 E48 E49 E50 E54 E55 N09 N23'],
 ['通讯与调控','E07 E08 E09 E15 E22 E26 E31 E37 E41 E43 E52 E56 N27 N28 N32'],
 ['检验边界','N01 N02 N03 N10 N11 N18 N20 N25 N29'],
 ['空间与受体','E10 E11 E29 E59 N31 E32 E33 E40 E51 N12 N17 N24'],
 ['跨组学与结局','E14 E17 E18 E19 E25 E28 E34 E35 E38 E42 E58 N04 N05 N33 N06 N08 N15 N19']
];
const categories=['共享数据','共享方法','互证'];
const links=id=>id==='N27'?'<a href="?view=perturb&target=IL10RA">41D · 查看 IL10RA 扰动 ↗</a>':
  id==='E56'?'<a href="?view=perturb&target=FOXP3">41D · 查看 FOXP3 扰动 ↗</a>':
  id==='E23'?'<a href="?view=map">返回参考映射 ↗</a>':'';
export async function prepareNetwork(){
  const response=await fetch(new URL('edges.csv?v=49',import.meta.url));
  if(!response.ok)throw Error('边表读取失败');
  const edges=(await response.text()).trim().split(/\r?\n/).slice(1).map(row=>row.split(','));
  return (host,ctx)=>render(host,ctx,edges);
}
function render(host,{claims,negatives,safe,select},edges){
  const records=new Map(claims.map(r=>[r.id,{...r,title:r.claim,body:r.evidence,limit:r.boundary}]));
  negatives.forEach((r,i)=>{
    const id='N'+String(i+1).padStart(2,'0');
    records.set(id,{id,title:r.test,grade:'N',body:r.result,meaning:r.means,limit:r.does_not_mean,tasks:r.tasks||r.id});
  });
  const order=topics.flatMap(t=>t[1].split(' '));
  if(new Set(order).size!==92||order.length!==92||order.some(k=>!records.has(k))||edges.some(([a,b,r])=>!records.has(a)||!records.has(b)||!categories.includes(r)))throw Error('网络索引不匹配');
  const q=s=>host.querySelector(s);
  host.innerHTML=`<div class="net-head"><h2>证据网络</h2><span class="net-count" aria-live="polite"></span>
     <a download href="nodes.csv?v=49">下载节点表 ↓</a><a download href="edges.csv?v=49">下载边表 ↓</a></div>
    <div class="net-options" role="group" aria-label="证据网络筛选">
      <button data-filter="all">全部</button><button data-filter="B">只看 B 级</button>
      <button data-filter="N">只看阴性</button><button data-filter="new">只看新增</button>
    </div>
    <div class="net-key"><span data-tier="A">● A</span><span data-tier="B">● B</span><span data-tier="C">● C</span><span data-tier="N">◇ 阴性与限制</span>
      <span>— 共享数据</span><span>┄ 共享方法</span><span>═ 互证</span></div>
    <div class="net-body"><div class="net-field"><div class="net-draw"></div><div class="net-list" aria-label="证据节点列表"></div></div>
    <div class="net-reading" aria-live="polite"></div></div>
    <p class="net-foot">选中编号查看依据。线条表示资料或方法上的联系，互证也包括反例与复核，不代表独立重复或因果方向。筛选后只显示两端都在图中的边。本批两条限制各有相关依据，彼此没有直接连线。</p>`;
  let selected='E01',active=new Set(),visible=[],connections=[];
  const node=(id,loc='')=>{
    const r=records.get(id);
    return `<button type="button" data-node="${id}" data-tier="${r.grade}" aria-label="${id} ${safe(r.title)}" title="${safe(r.title)}" ${loc}>${id}${loc?'':'　'+safe(r.title)}</button>`;
  };
  function choose(id,focus=false){
    if(!active.has(id))return;
    selected=id;
    const r=records.get(id),around=edges.filter(([a,b])=>a===id||b===id);
    const peers=around.map(([a,b])=>a===id?b:a);
    for(const el of host.querySelectorAll('[data-node]')){
      el.setAttribute('aria-pressed',String(el.dataset.node===id));
      el.classList.toggle('neighbour',peers.includes(el.dataset.node));
    }
    for(const el of host.querySelectorAll('path[data-a]'))el.classList.toggle('lit',el.dataset.a===id||el.dataset.b===id);
    q('.net-reading').innerHTML=`<div class="net-code" data-tier="${r.grade}">${r.id}　/　${r.grade==='N'?'阴性与限制':r.grade+' 级'}　·　${safe(r.tasks)}</div>
      <h3 tabindex="-1">${safe(r.title)}</h3><p>${safe(r.body)}</p>
      ${r.meaning?'<p>'+safe(r.meaning)+'</p>':''}<p class="net-limit">${safe(r.limit)}</p>
      <div class="net-actions"><a href="reports.html?v=49#${id}" target="_blank" rel="noopener">阅读报告 ↗</a>
      <button type="button" data-ref="${id}">定位原文 ↓</button>${links(id)}</div>
      <div class="net-peers"><strong>关联依据 · ${around.length}</strong>
      ${around.map(([a,b,kind,why])=>{
        const to=id===a?b:a;
        return `<button type="button" data-peer="${to}"><b>${to}</b>　${kind} · ${safe(why)}</button>`;
      }).join('')}</div>`;
    if(focus){
      const el=q('.net-reading h3');el.focus({preventScroll:true});
      q('.net-reading').scrollIntoView({block:'nearest'});
    }
  }
  function paint({ids,grade,latest,part}){
    host.hidden=part==='cross';if(host.hidden)return;
    active=new Set(ids);visible=order.filter(id=>active.has(id));
    connections=edges.filter(([a,b])=>active.has(a)&&active.has(b));
    const limit=part==='negative';
    for(const b of host.querySelectorAll('[data-filter]')){
      const k=b.dataset.filter;
      const on=k==='B'?!limit&&grade==='B':k==='N'?limit:k==='new'?latest:ids.length===92;
      b.setAttribute('aria-pressed',String(on));
    }
    q('.net-count').textContent=ids.length+' / 92 节点　·　'+connections.length+' 条边';
    const draw=q('.net-draw'),list=q('.net-list');
    if(!ids.length){draw.innerHTML=list.innerHTML='';q('.net-reading').textContent='没有匹配节点。请更换筛选条件。';return}
    // 大屏按主题分栏并将节点错开。小屏只提供原生按钮列表。
    const pos=new Map(),groups=topics.map(([title,keys])=>[title,keys.split(' ').filter(k=>active.has(k))]).filter(t=>t[1].length);
    const count=groups.length,max=Math.max(...groups.map(t=>t[1].length)),height=Math.max(218,max*39+55);
    draw.style.height=height+'px';
    const heads=groups.map(([label,nodes],i)=>{
      const mid=100*(i+.5)/count;
      nodes.forEach((id,j)=>pos.set(id,[mid+(j%2?1:-1)*Math.min(3,10/count),48+(j+.5)*(height-61)/nodes.length]));
      return `<span style="left:${mid}%">${label}</span>`;
    }).join('');
    const curves=connections.map(([a,b,kind],i)=>{
      const [x,y]=pos.get(a),[u,v]=pos.get(b);
      const off=Math.abs(x-u)<5?(i%2?1:-1)*4:0;
      return `<path data-a="${a}" data-b="${b}" class="rel-${categories.indexOf(kind)}" d="M${x*10} ${y} C${(x+off)*10} ${(y+v)/2} ${(u+off)*10} ${(y+v)/2} ${u*10} ${v}"/>`;
    }).join('');
    draw.innerHTML=`<svg aria-hidden="true" preserveAspectRatio="none" viewBox="0 0 1000 ${height}">${curves}</svg>${heads}`+
      visible.map(id=>{const [x,y]=pos.get(id);return node(id,`style="left:${x}%;top:${y}px"`)}).join('');
    list.innerHTML=visible.map(id=>node(id)).join('');
    choose(active.has(selected)?selected:visible[0]);
  }
  host.addEventListener('click',e=>{
    const b=e.target.closest('button');if(!b)return;
    const {node:id,filter,peer}=b.dataset;
    if(filter)select(filter);
    if(id)choose(id,q('.net-draw').offsetWidth===0);
    if(peer){if(!active.has(peer))select('all');choose(peer,true)}
  });
  host.addEventListener('keydown',e=>{
    const id=e.target.dataset.node;
    if(!id||!['ArrowUp','ArrowDown','ArrowLeft','ArrowRight'].includes(e.key))return;
    e.preventDefault();
    const step=e.key==='ArrowUp'||e.key==='ArrowLeft'?-1:1;
    const to=visible[(visible.indexOf(id)+visible.length+step)%visible.length];
    e.target.parentElement.querySelector('[data-node="'+to+'"]').focus();
    choose(to);
  });
  return {paint,choose};
}
