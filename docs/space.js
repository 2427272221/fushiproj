// 地图只使用原肺鳞癌片的权重。两片的实测 RNA 复核独立展示。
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
export function showSpace(raw,projection,state,DetailScatter){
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
    `<div class="sideTitle"><h2>肺鳞癌片解读</h2><button type="button" class="link" id="to-slices">两张切片对照 ↓</button></div>
    <div class="inside explore">
    <div><p class="overline">${dot('#cc6318')}B 谱系聚集区</p>
    <h2>TLS 候选区</h2>
    <p>以肺腺癌为参考，探索独立肺鳞癌切片。按 B 谱系权重前 10% 的点，标出六邻接下最大的连通区域。切换细胞类型时，候选边界保持固定。</p>
    <div class="summary"><div><strong>142</strong>区内 spot</div><div><strong>100</strong>检出 CD79A</div></div></div>
    <div>${geneChip}<h3>${atlas.types[current]} · 平均权重</h3>
    ${[true,false].map(inside=>{
      const a=w.filter((_,i)=>Boolean(d.tls[i])===inside),v=a.reduce((s,t)=>s+t,0)/a.length;
      return `<div class="avg"><span>${inside?'区内':'区外'}</span><span class="track"><i style="width:${100*v/max}%"></i></span><b>${v.toFixed(4)}</b></div>`;
    }).join('')}
    <p class="quiet">条长以全片该类的单点最大权重为上限。模型权重无法直接换算成细胞比例。</p>
    <a class="link" target="_blank" rel="noopener" href="https://github.com/2427272221/lung-immune-atlas/blob/main/notes/13_tls_ilc.md">核对 TLS 证据 ${icon('external')}</a></div></div>`,'spatial');
  $('.pick select').onchange=e=>commitRoute({view:'space',cluster:null,type:+e.target.value,mode:'type',origin:null});
  $('.axes').remove();
  $('.caption').innerHTML=scaleKey('模型权重',max.toFixed(3))+'<span id="tlsKey"><i class="ring"></i> TLS 候选区</span>';
  // 32A 只增加两张切片的汇总。地图、透镜、下载及细胞类型选择仍对应原肺鳞癌切片。
  $('.spatial').insertAdjacentHTML('beforeend',`
    <section class="slice-compare" aria-labelledby="slice-title" tabindex="-1">
      <div class="sideTitle"><h2 id="slice-title">两张切片对照</h2><span>32A · E40　/　B 级</span></div>
      <p>巨噬细胞与 Treg 的 RNA 签名在两张切片上都呈正相关。肺腺癌片未复现肺鳞癌片的相关强度。</p>
      <table>
        <caption>实测 RNA · 校正测序深度与 PTPRC 后的相关系数</caption>
        <thead><tr><th scope="col">空间范围</th><th scope="col">肺鳞癌</th><th scope="col">肺腺癌</th></tr></thead>
        <tbody>
          <tr><th scope="row">同一点</th><td>0.260</td><td>0.032</td></tr>
          <tr><th scope="row">相邻点，排除中心</th><td>0.308</td><td>0.024</td></tr>
          <tr><th scope="row">相邻点，仅保留 IL10 未检出的接收点</th><td>0.296</td><td>0.018</td></tr>
        </tbody>
      </table>
      <p>两片的 B 富集区内，CXCL13、CD4 和 T 细胞标记的联合检出率均高于区外。肺鳞癌片为 17.6% 对 13.6%，肺腺癌片为 26.5% 对 11.1%。但区内 CXCL13 与 CD4 T 签名相关更强的现象只见于肺鳞癌片。</p>
      <p class="quiet">肺鳞癌片有 3,858 个组织点，肺腺癌片有 4,870 个。PTPRC 检出率分别为 15.2% 和 68.6%。每种病理各一张，无法区分个体、取材、平台和病理类型的影响。</p>
    </section>`);
  $('#to-slices').onclick=()=>{
    const section=$('.slice-compare');
    section.focus({preventScroll:true});
    section.scrollIntoView({block:'start'});
  };
  note.innerHTML=icon('info')+'<span>上方交互图仅显示肺鳞癌片的 Tangram 验证模型权重。两片实测 RNA 对照独立于图中选项。多细胞点不能确认细胞接触或通讯方向。三级淋巴结构（TLS）身份及 IL-10 因果机制仍属 C 级，需另行验证。</span>';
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
  graph=new DetailScatter(d,opts);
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
