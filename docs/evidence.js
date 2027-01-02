// 仅在进入证据视图时加载。保留 28A 原编号和 26B 的四组分对照。
import {prepareNetwork} from './network.js?v=49';
const additions=new Set(['48A','48B']);
let resources;
function style(file){
  const link=document.createElement('link');
  link.rel='stylesheet';
  link.href=new URL(file,import.meta.url);
  return new Promise((resolve,reject)=>{
    link.onload=resolve;
    link.onerror=()=>{link.remove();reject(Error('证据页样式加载失败'))};
    document.head.append(link);
  });
}
export async function prepareEvidence(ui){
  resources??=Promise.all([
    fetch(new URL('./evidence.json?v=49',import.meta.url)).then(r=>{
      if(!r.ok)throw Error('证据表加载失败');
      return r.json();
    }),prepareNetwork(),style('./evidence.css?v=35a'),style('./network.css?v=43')
  ]).catch(e=>{resources=null;throw e});
  const [data,network]=await resources;
  const ids=new Set(data.claims.map(r=>r.id));
  if(ids.size!==59||data.claims.length!==ids.size||data.negatives.length!==33||data.comparison.length!==9||
     data.claims.some((r,i)=>r.id!=='E'+String(i+1).padStart(2,'0')||!/^[ABC]$/.test(r.grade))||
     data.negatives.some(r=>r.id.split(' ').some(id=>!ids.has(id))))throw Error('证据表不完整');
  return ()=>show({...ui,network},data);
}

const grades=[
  ['A','多队列、多组学同向','方向在不同队列和测量层均有支持。两条结论共享部分证据。'],
  ['B','队列内或条件性证据','含同层复现、固定模型下的关联和技术记录。分级不表示因果关系。'],
  ['C','仍需验证或无法判定','涉及机制、细胞身份或缺少关键测量的命题。']
];
const sections=[['claims','结论分级'],['negative','阴性与限制'],['cross','跨癌种对照']];
const destinations={
  E03:'atlas',E04:'atlas',E05:'compare',E06:'compare',E08:'chord',E09:'chord',
  E10:'space',E11:'space',E13:'compare',E15:'gene',E22:'chord',E23:'atlas',E27:'compare',E33:'space',
  E36:'compare',E37:'chord',E38:'compare',E39:'atlas',E40:'space',E41:'chord',
  E43:'chord',E44:'atlas',E46:'atlas',E47:'compare',E48:'gene',E49:'compare',E50:'compare',
  E51:'space',E52:'chord',E53:'atlas',E54:'compare'
};
const followUp={
  E05:'E36',E09:'E37',E18:'E38',E23:'E39',E10:'E40',E33:'E40',E22:'E41',E25:'E42',
  E08:'E43',E13:'E43',E37:'E43',E39:'E43',E21:'E44',E30:'E45',
  E03:'E47',E04:'E48',E06:'E46',E27:'E53',E36:'E49',E40:'E51',E41:'E52',E44:'E50',
  E46:'E54',E47:'E49',E48:'E53',E49:'E50',E50:'E54',E56:'N28',E07:'N29',E57:'E58',E59:'N31',E29:'N31'
};
const destinationLabels={atlas:'图谱',compare:'组成',chord:'通讯',space:'空间',gene:'基因'};
function show({scene,note,heading,safe,routeHref,network},{claims,negatives,comparison}){
  const recentIds=new Set(claims.filter(r=>String(r.tasks).split(' ').some(t=>additions.has(t))).map(r=>r.id));
  const newLimits=negatives.filter(row=>additions.has(row.tasks));
  heading('证据分级','证据总览　/　更新至 48B',[['结论',claims.length],['阴性与限制',negatives.length],['跨癌种对照',comparison.length+' 格']]);
  note.textContent='分级反映证据覆盖范围。相对占比下降不能推出绝对细胞数减少。同一队列的重复分析不增加独立样本数。';
  const gradeButtons=grades.map(([id,label,description])=>`
    <button type="button" class="ev-grade" data-grade="${id}" aria-pressed="false">
      <span>${id}</span><b>${label}</b><em>${claims.filter(r=>r.grade===id).length} 条</em>
      <small>${description}</small>
    </button>`).join('');
  const rows=claims.map(r=>{
    const view=destinations[r.id];
    const link=view?`<a href="${safe(routeHref({view}))}">查看${destinationLabels[view]}视图 ↗</a>`:'';
    const next=followUp[r.id];
    return `<details class="ev-entry" id="ev-${r.id}" data-tier="${r.grade}" ${r.id==='E01'?'open':''}>
      <summary><span>${r.id}</span><b>${r.grade}</b><strong>${safe(r.claim)}</strong><small>${safe(r.layer)}</small></summary>
      <div class="ev-body">
        <p><b>观察</b>${safe(r.evidence)}</p>
        <p><b>边界</b>${safe(r.boundary)}</p>
        <div>${['E31','E56'].includes(r.id)?'<button type="button" data-ref="N32">签名缺测 N32 ↗</button>':r.id==='E25'?'<button type="button" data-ref="N33">生存预测 N33 ↗</button>':''} ${r.id==='E57'?'<button type="button" data-ref="N30">蛋白限制 N30 ↗</button>':r.id==='E59'?"<a href=\"https://pubmed.ncbi.nlm.nih.gov/36098652/\" target=\"_blank\" rel=\"noopener\">Hao 等 · 摘要 ↗</a>　<a href=\"https://pmc.ncbi.nlm.nih.gov/articles/PMC8873609/\" target=\"_blank\" rel=\"noopener\">微浸润腺癌 · 图 2 ↗</a>":''} 任务 ${safe(r.tasks)} ${link} ${r.id==='E20'?'（历史计时仅涵盖 24A 与其基线）':''}
          ${r.id==='E56'?'<a href="?view=perturb&target=FOXP3">41D · FOXP3 扰动 ↗</a>':''}
          ${r.id==='E23'?'<a href="?view=map">打开参考映射 ↗</a>':''}
          ${next?`<button type="button" data-ref="${next}">后续复核 ${next} ↗</button>`:''}
          ${r.id==='E13'?'<button type="button" data-ref="E57">三队列 E57 ↗</button>':''}
          ${r.id==='E08'||r.id==='E22'?'<button type="button" data-ref="N27">下游检验 N27 ↗</button>':''}</div>
      </div>
    </details>`;
  }).join('');
  const numbers=new Map(negatives.map((r,i)=>[r,'N'+String(i+1).padStart(2,'0')]));
  const negative=[...new Set(negatives.map(r=>r.type))].map(type=>{
    const group=negatives.filter(r=>r.type===type);
    return `<section class="ev-neg"><h3>${safe(type)} <small>${group.length} 条</small></h3>
      <div>${group.map(r=>`<article id="ev-${numbers.get(r)}" tabindex="-1" ${newLimits.includes(r)?'data-new':''}>
        <h4>${numbers.get(r)}　${r.tasks?safe(r.tasks)+' · ':''}${safe(r.test)}</h4>
        <p>${safe(r.result)}</p>
        <p><b>可解读为</b>${safe(r.means)}</p>
        <p><b>推断边界</b>${safe(r.does_not_mean)}</p>
        ${numbers.get(r)==='N27'?'<a href="?view=perturb&target=IL10RA">41D · IL10RA 扰动 ↗</a>':''}
        ${r.id.split(' ').map(id=>`<button type="button" data-ref="${id}">回看 ${id} ↗</button>`).join('')}
      </article>`).join('')}</div></section>`;
  }).join('');
  scene.innerHTML=`<div class="ev">
    <div class="ev-index" role="group" aria-label="证据章节">
      ${sections.map(([key,label],i)=>`<button type="button" data-part="${key}" aria-controls="ev-${key}" aria-pressed="${i===0}">${label}</button>`).join('')}
      <button type="button" data-recent aria-pressed="false" aria-controls="ev-claims ev-negative">只看新增</button>
    </div>
    <section class="network" aria-label="证据网络"></section>
    <section id="ev-claims">
      <h2>免疫评分能改善生存预测吗？</h2>
      <p class="ev-lead">在 462 例肺腺癌中，临床模型加入七基因评分后，校正后的 C-index 由 0.66063 变为 0.65916。增量为 −0.00147，未见稳定改善。</p>
      <p class="ev-update"><b>本批新增 2 条限制，59 条结论分级不变</b>生存模型做了内部验证。三个靶点缺少可判读的化合物签名，方向仍未知。<br><button type="button" data-ref="N33">生存预测 N33 ↗</button>　<button type="button" data-ref="N32">签名缺测 N32 ↗</button></p>
      <div class="ev-grades" role="group" aria-label="按等级筛选">${gradeButtons}</div>
      <div class="ev-tools">
        <label>查找结论<input type="search" placeholder="编号、基因或关键词" autocomplete="off"></label>
        <span aria-live="polite" role="status"></span>
        <button type="button" data-clear>显示全部</button>
      </div>
      <div class="ev-rows">${rows}</div>
      <p data-empty hidden>没有符合当前等级与关键词的结论。请清除筛选或更换关键词。</p>
    </section>
    <section id="ev-negative" hidden>
      <h2>哪些问题仍没有答案？</h2>
      <p class="ev-lead">48A 缺少可比较的化合物签名，48B 的预测增益未获支持。两项依据不同，可分别查看原始判断。</p>
      ${negative}
    </section>
    <section id="ev-cross" hidden>
      <h2>结直肠癌只复现了 Treg 相对富集。</h2>
      <p class="ev-lead">下表沿用 26B 的两批肺腺癌与一批结直肠癌，不含 41C 新增的 He 队列。结直肠癌中，B 谱系在 10 对中全部下降，NK 仅 3 对下降，尚无统计证据判定 NK 反向。</p>
      ${crossTable(comparison)}
      <div class="ev-method">
        <p>每格依次给出肿瘤减配对正常的 ΔCLR 中位数、BH q 值和符合肺腺癌预期方向的对数。预期为 Treg 升、NK 降、B 谱系升。结直肠癌 B 谱系 0/10 表示无人上升。</p>
        <p>按 Treg、NK、B 谱系和其余细胞四组分中心化，各队列仅对三项目标做 BH 校正。GSE154826 的 24 对中有 1 对无法按规则替零，纳入 23 对。此处的 NK 与全图谱混合簇口径不同。</p>
        <p>上表只比较方向和统计支持，未检验癌种交互，无法判定肺特异性或泛癌规律。</p>
        <p><b>34C · 另看原始占比</b>　肺腺癌和结直肠癌各 10 对。正常组织的 B 谱系占比中位数分别为 1.18% 和 32.09%，肿瘤为 6.15% 和 6.17%。这组百分比与表中的 ΔCLR 单位不同。正常基线是候选解释，肿瘤侧数值接近也不能判定等效。</p>
      </div>
      <button type="button" data-ref="E13">回看 E13 · 肺腺癌复现 ↗</button>
      <button type="button" data-ref="E30">回看 E30 · 部分泛化 ↗</button>
      <button type="button" data-ref="E45">回看 E45 · 正常基线 ↗</button>
      <button type="button" data-ref="E57">另看 E57 · 肺腺癌三队列 ↗</button>
    </section>
    <div class="ev-end"><span>28A 分级口径　/　26B 跨癌种对照　/　30A–32C、34A–34C、37A–38C、41A–41C、44A–44C、46A–46B、48A–48B 补充复核 · pub.kk</span><button type="button" data-top>返回章节目录 ↑</button></div>
  </div>`;
  const root=scene.querySelector('.ev');
  const all=q=>[...root.querySelectorAll(q)];
  const input=root.querySelector('input'),entries=all('.ev-entry');
  const recent=root.querySelector('[data-recent]');
  let grade='',latest=false,partKey='claims';
  const net=network(root.querySelector('.network'),{claims,negatives,safe,select(mode){
    grade=mode==='B'&&grade!=='B'?'B':'';
    input.value='';
    section(mode==='new'&&!latest||mode==='N'&&(partKey!=='negative'||latest)?'negative':'claims');
    setRecent(mode==='new'&&!latest);
  }});
  function syncNetwork(){
    const ids=partKey==='negative'?[]:entries.filter(el=>!el.hidden).map(el=>el.id.slice(3));
    if(partKey==='negative'||(!grade&&!input.value.trim()))for(const card of all('.ev-neg article'))if(!card.hidden)ids.push(card.id.slice(3));
    net.paint({ids,grade,latest,part:partKey});
  }
  function filter(){
    const term=input.value.trim().toLowerCase();
    let n=0;
    all('[data-grade]').forEach(b=>b.setAttribute('aria-pressed',String(grade===b.dataset.grade)));
    entries.forEach((el,i)=>{
      const r=claims[i];
      el.hidden=Boolean((latest&&!recentIds.has(r.id))||(grade&&r.grade!==grade)||!Object.values(r).join(' ').toLowerCase().includes(term));
      if(!el.hidden)n++;
    });
    root.querySelector('[role=status]').textContent=`${n} / ${claims.length} 条`;
    root.querySelector('[data-empty]').hidden=n!==0;
    syncNetwork();
  }
  // 仅按本批编号切换两组记录，不写 URL，也不把跨癌种表当成新增结果。
  function setRecent(on){
    latest=on;
    recent.setAttribute('aria-pressed',String(on));
    for(const group of all('.ev-neg')){
      let n=0;
      for(const card of group.querySelectorAll('article')){
        card.hidden=on&&!card.hasAttribute('data-new');
        if(!card.hidden)n++;
      }
      group.hidden=n===0;
      group.querySelector('small').textContent=n+' 条';
    }
    filter();
  }
  function section(key){
    partKey=key;
    recent.hidden=key==='cross';
    for(const el of all('[data-part]')){
      const active=el.dataset.part===key;
      el.setAttribute('aria-pressed',String(active));
      root.querySelector('#ev-'+el.dataset.part).hidden=!active;
    }
    syncNetwork();
  }
  input.oninput=filter;
  root.onclick=e=>{
    const b=e.target.closest('button');
    if(!b)return;
    const {grade:g,part,ref}=b.dataset;
    if(part){if(part!=='negative'&&latest)setRecent(false);section(part)}
    if(b===recent){
      grade=input.value='';
      if(!latest)section('negative');setRecent(!latest);
    }
    if(g){grade=grade===g?'':g;filter()}
    if(ref||b.hasAttribute('data-clear')){
      grade=input.value='';setRecent(false);
      if(ref){
        const isLimit=ref.startsWith('N');
        section(isLimit?'negative':'claims');
        const el=root.querySelector('#ev-'+ref);
        if(!isLimit)el.open=true;
        net.choose(ref);
        (isLimit?el:el.querySelector('summary')).focus({preventScroll:true});
        el.scrollIntoView({block:'start'});
      }else input.focus();
    }
    if(b.hasAttribute('data-top')){
      root.querySelector('[data-part][aria-pressed=true]').focus({preventScroll:true});
      root.scrollIntoView({block:'start'});
    }
  };
  filter();
  const deep=location.hash.match(/^#ev-([EN]\d{2})$/)?.[1];
  if(deep&&root.querySelector('#ev-'+deep)){
    const el=root.querySelector('#ev-'+deep);
    section(deep[0]==='N'?'negative':'claims');
    net.choose(deep);
    if(deep[0]==='E')el.open=true;
    requestAnimationFrame(()=>{
      if(!root.isConnected)return;
      (el.querySelector('summary')||el).focus({preventScroll:true});
      el.scrollIntoView({block:'start'});
    });
  }
}

function crossTable(rows){
  const cohorts=[['GSE131907','肺腺癌'],['GSE154826','独立肺腺癌'],['GSE132465','结直肠癌']];
  const targets=[['Treg','Treg ↑'],['NK','NK ↓'],['B_lineage','B 谱系 ↑']];
  return `<table class="ev-table">
    <caption>26B　/　配对相对组成 · 三队列对照</caption>
    <thead><tr><th scope="col">预期方向</th>${cohorts.map(([id,name])=>`<th scope="col">${name}<small>${id}</small></th>`).join('')}</tr></thead>
    <tbody>${targets.map(([key,label])=>`<tr><th scope="row">${label}</th>${cohorts.map(([id,name])=>{
      const r=rows.find(v=>v.target===key&&v.analysis===id);
      const n=r.median_delta_clr,q=r.q_bh;
      const status=q>=.05?'未过校正':n*(key==='NK'?-1:1)>0?'同向':'反向';
      return `<td data-status="${status}"><span class="ev-cohort">${name} · ${id}</span>
        <strong>${n>0?'+':'−'}${Math.abs(n).toFixed(3)}</strong><b>${status}</b>
        <small>q ${q<.0001?q.toExponential(2):q.toFixed(5)} · ${r.n_concordant}/${r.pairs} 同向</small></td>`;
    }).join('')}</tr>`).join('')}</tbody>
  </table>`;
}
