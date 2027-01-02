import {styles,packed,pp,percent} from './tools.js?v=43';
let resource;
export async function prepare(ui){
  const [data]=await (resource??=Promise.all([packed('perturb'),styles()]).catch(e=>{resource=null;throw e}));
  return ()=>mount(ui,data.targets);
}
function mount({scene,note,heading},all){
  heading('扰动浏览器','41D　/　Geneformer · 单词元删除',[['靶点','3'],['患者','16'],['同细胞对照','4 组']]);
  note.textContent='模型预测，未经实验验证，分类概率变化≠免疫功能';
  scene.innerHTML=`<section class="lab lab-perturb">
    <div class="lab-bar"><div class="choices" role="group" aria-label="切换删除靶点"><strong>虚拟敲除</strong>
      ${all.map(t=>`<button data-target="${t.gene}">${t.gene}</button>`).join('')}</div>
      <span class="muted">模型预测 · 仅纳入序列中含靶词元的细胞</span></div>
    <div class="outcome"></div>
    <div class="related"><a href="?view=evidence#ev-N27">41A　IL10 下游检验 · 阴性与限制 ↗</a>
      <a href="?view=evidence#ev-E56">41B　TBX21 与 FOXP3 调控集 ↗</a></div>
    <details class="lab-method"><summary>如何计算变化和对照带？</summary>
      <p>三分类读出区分 Treg、NK 和其余已注释 T/NK 亚型。每次从前 2,048 个词元中删除一个，预测概率减去原概率，以百分点（pp）计。每个细胞在靶点前后各十名内随机抽取四个不同的基因作匹配对照。未纳入细胞不按零效应计算。</p>
      <p>直方图按细胞等权，四条随机删除分布各用同一批细胞。阴影为每个区间四组占比的最小到最大值，不是置信区间。原始变化量四舍五入至 0.01 pp 后分箱。选中滑杆，可用方向键逐箱读取。</p>
      <p>大字值在同一细胞内用靶点变化减去四次随机变化的均值，再按患者内平均、16 人等权。95% 区间由固定读出下的患者重采样 10,000 次得到，不涵盖模型重训、重新抽对照或跨队列泛化。患者图只保留分箱人数，不能跨靶点配对。</p>
    </details></section>`;
  const root=scene.firstElementChild,buttons=[...root.querySelectorAll('[data-target]')];
  const draw=gene=>{
    const t=all.find(t=>t.gene===gene)||all[0];
    buttons.forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.target===t.gene)));
    const message=t.gene==='IL10RA'?'阴性结果 · 未支持预期的 Treg 概率下降。直接变化的区间跨零，扣对照差值为正，不能解释为 IL-10 功能增强。':
     t.gene==='FOXP3'?'删除 FOXP3 后，模型给 Treg 的概率相对随机删除降低。分类边界的变化不能证明抑制功能受损。':
     '删除 NKG7 后，模型给 NK 的概率相对随机删除降低。不能由此判断 NK 数量、杀伤能力或细胞命运发生变化。';
    root.querySelector('.outcome').innerHTML=`<div class="lab-meta" role="status">${t.gene} → ${t.group}　/　${t.n.toLocaleString('en-US')} 个细胞　/　四折患者留出</div>
      <div class="lab-split"><section>
        <div class="fig-head"><h2>每细胞概率变化</h2><span>细胞等权 · %</span></div>
        <div class="legend-line"><b>删除 ${t.gene}</b><b>四组对照范围</b><b>对照均值</b></div>
        <div class="hist"></div>
        <label for="bin" class="muted">逐箱查看 · 概率变化（pp）</label>
        <input id="bin" class="brush" type="range" min="0" step="1">
        <div class="reading" aria-live="polite"></div>
      </section><aside>
        <div class="fig-head"><h2>扣除对照后</h2><span>患者等权 · ${t.group}</span></div>
        <div class="effect">${pp(t.mean,3)} <small>pp</small></div>
        <div class="ci">95% 区间　${pp(t.ci[0],3)} 至 ${pp(t.ci[1],3)} pp</div>
        <div class="readout"><div>直接删除<b>${pp(t.raw,3)} pp</b></div><div>随机对照均值<b>${pp(t.ctrl,3)} pp</b></div></div>
        <p class="interpret">${message}</p>
        <div class="lab-people"><div class="fig-head"><h2>患者间差异</h2><span>负向 ${t.negative} / 16 人</span></div>
        ${people(t)}<p class="muted">每点代表 1 人，位置为 ${t.step} pp 分箱中心。仅展示人数，不显示个人精确值。</p></div>
      </aside></div>`;
    histogram(root,t);
  };
  for(const b of buttons)b.onclick=()=>{
    const url=new URL(location.href);url.searchParams.set('target',b.dataset.target);
    history.replaceState({},'',url);draw(b.dataset.target);
  };
  draw(new URLSearchParams(location.search).get('target'));
}
function people(t){
  const lo=Math.min(t.bins[0][0],-1),hi=Math.max(t.bins.at(-1)[0]+1,1);
  const px=v=>34+292*(v-lo)/(hi-lo),max=Math.max(...t.bins.map(b=>b[1])),h=max*13+54;
  const labels=[...new Set([lo,0,hi])].filter(k=>k===0||Math.abs(px(k)-px(0))>37);
  const line=h-33;
  return `<svg class="people" viewBox="0 0 360 ${h}" role="img" aria-label="扣除对照后，16 人中 ${t.negative} 人负向。分箱人数为 ${t.bins.map(([b,n])=>b*t.step+' 至 '+(b+1)*t.step+' pp 有 '+n+' 人').join('，')}">
    <path d="M34 ${line} H326 M${px(0)} 6 V${line+3}" stroke="#9d9388" stroke-width="1"/>
    ${labels.map(v=>`<text x="${px(v)}" y="${h-10}" text-anchor="middle" font-size="13" fill="#c3bdb6">${v*t.step}</text>`).join('')}
    ${t.bins.map(([b,n])=>Array.from({length:n},(_,i)=>`<circle cx="${px(b+.5)}" cy="${line-10-i*13}" r="5.2" fill="${b<0?'#f3c680':'#94cec6'}"><title>区间 [${b*t.step}, ${(b+1)*t.step}) pp · ${n} 人</title></circle>`).join('')).join('')}</svg>`;
}
function histogram(root,t){
  const bins=28,step=t.group==='NK'?1:.5,half=step*bins/2;
  const groups=t.dist.map(rows=>{
    const a=Array(bins).fill(0);
    for(const [k,n] of rows)a[Math.min(bins-1,Math.max(0,Math.floor((k/100+half)/step)))]+=n;
    return a;
  });
  const columns=groups[0].map((n,j)=>{
    const ctrl=groups.slice(1).map(r=>r[j]);
    return {n,j,ctrl,min:Math.min(...ctrl),max:Math.max(...ctrl),avg:ctrl.reduce((a,b)=>a+b)/4};
  });
  const top=Math.max(5,Math.ceil(Math.max(...groups.flat())/t.n*100/5)*5);
  const W=580,l=47,dx=(W-l-22)/bins,base=264,sy=238/top;
  const x=j=>l+dx*j,y=n=>base-sy*n/t.n*100;
  const coords=(key,back=false)=>(back?[...columns].reverse():columns).map(c=>
    [x(c.j+(back?1:0))+','+y(c[key]),x(c.j+(back?0:1))+','+y(c[key])].join(' ')).join(' ');
  const interval=j=>j===0?'小于 '+(-half+step):j===bins-1?'至少 '+(half-step):'['+(j*step-half)+', '+((j+1)*step-half)+')';
  const q=s=>root.querySelector(s);
  q('.hist').innerHTML=`<svg viewBox="0 0 580 310" class="histogram" role="img" aria-label="删除 ${t.gene} 和四个随机对照的细胞变化分布。两端包含尾部。">
    ${[0,.5,1].map(f=>`<path d="M${l} ${base-238*f} H${x(bins)}" stroke="#e2c69744"/><text x="39" y="${base-238*f+5}" text-anchor="end" fill="#c3bdb6" font-size="16">${top*f}%</text>`).join('')}
    <path d="M${x(14)} 18 V${base}" stroke="#eee4d7" stroke-dasharray="4 5"/>
    ${columns.map(c=>`<rect x="${x(c.j)+1}" y="${y(c.n)}" width="${dx-2}" height="${base-y(c.n)}" fill="#f3c680" opacity=".81"/>`).join('')}
    <polygon points="${coords('max')} ${coords('min',true)}" fill="#70c1bd80" stroke="#94cec6" stroke-width="1"/>
    <polyline points="${coords('avg')}" fill="none" stroke="#9ee9df" stroke-width="2.5"/>
    ${[0,7,14,21,28].map(i=>`<text x="${x(i)}" y="293" text-anchor="middle" fill="#e6ded0" font-size="17">${i*step-half}</text>`).join('')}
    <rect class="bin-mark" y="18" width="${dx}" height="248" fill="#f6eddd16" stroke="#ede4d2"/>
    ${columns.map(({j,n})=>`<rect x="${x(j)}" y="14" width="${dx}" height="250" fill="transparent" data-bin="${j}"><title>${interval(j)} pp · ${n} 个细胞</title></rect>`).join('')}
    </svg><p class="muted">两端包含范围外的细胞。对照带表示四组占比范围。</p>`;
  const slider=q('.brush');slider.max=bins-1;
  function select(j){
    const {n,ctrl}=columns[j];slider.value=j;
    q('.bin-mark').setAttribute('x',x(j));
    slider.setAttribute('aria-valuetext',interval(j)+' pp，靶点 '+n+' 个细胞');
    q('.reading').textContent=interval(j)+' pp　·　删除靶点 '+n+' 个（'+percent(n,t.n)+'）　·　四组随机对照 '+ctrl.map(u=>percent(u,t.n)).join(' / ');
  }
  slider.oninput=()=>select(+slider.value);
  q('.hist').onclick=e=>{if(e.target.hasAttribute('data-bin'))select(+e.target.dataset.bin)};
  select(columns.reduce((a,b)=>a.n>=b.n?a:b).j);
}
