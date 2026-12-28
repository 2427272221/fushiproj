'use strict';
// 五幕叙事只在用户进入叙事或答辩模式时载入，首屏脚本不包含粒子形变路径。
export function createNarrativeController({root,canvas,cells,colors,reduced,presentMode,isDirectEntry}) {
  let index=0,observer,resize,animation=0,centers,scrollLock=false,scrollUnlock=0;
  const count=root?.querySelector('#narrative-count');
  const annotation=root?.querySelector('#narrative-annotation');
  const steps=()=>[...root.querySelectorAll('.narrative-step')];
  const buttons=()=>[...root.querySelectorAll('[data-narrative-step]')];
  const wasSeen=()=>{try{return localStorage.getItem('fushiproj.narrative.21c')==='1'}catch{return false}};
  const remember=()=>{try{localStorage.setItem('fushiproj.narrative.21c','1')}catch{/* 无持久存储时仍允许本次浏览继续。 */}};
  const labels=i=>[
    [['全图参照',50,47]],
    [['Treg ↑',54,40],['B 谱系 ↑',44,58]],
    [['NK / 细胞毒 T ↓',47,57]],
    [['B 谱系 → TLS 候选',54,45]],
    [['GSE131907',18,86],['GSE154826',50,86],['TCGA-LUAD',82,86]]
  ][i]||[];
  function centroids(){
    if(centers||!cells)return centers||{b:{x:.5,y:.5}};
    let x=0,y=0,n=0;
    for(let i=0;i<cells.n;i++)if(cells.type[i]===4){x+=cells.x[i];y+=cells.y[i];n++}
    centers={b:{x:n?x/n:.5,y:n?y/n:.5}};
    return centers;
  }
  function point(i,cell){
    const type=cells.type[cell],cluster=cells.cluster[cell];
    let x=cells.x[cell],y=cells.y[cell],alpha=.31;
    if(i===1)alpha=type===3?.94:.045;
    else if(i===2)alpha=cluster===3?.035:.3;
    else if(i===3){
      alpha=type===4?.94:.045;
      if(type===4){const b=centroids().b;x=x*.56+b.x*.44;y=y*.56+b.y*.44}
    }else if(i===4){const panel=cell%3;x=.08+panel*.32+cells.x[cell]*.24;y=.18+cells.y[cell]*.62;alpha=.58}
    return {x,y,alpha};
  }
  function render(i=index,mix=1,from=i){
    if(!canvas||!cells)return;
    const box=canvas.getBoundingClientRect(),ratio=Math.min(devicePixelRatio||1,2);
    if(!box.width||!box.height)return;
    const w=Math.round(box.width*ratio),h=Math.round(box.height*ratio);
    if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h}
    const c=canvas.getContext('2d');if(!c)return;
    c.setTransform(ratio,0,0,ratio,0,0);c.clearRect(0,0,box.width,box.height);
    c.fillStyle='#f9fdfc';c.fillRect(0,0,box.width,box.height);
    const pad=Math.min(box.width,box.height)*.08;
    const sy=Math.min((box.width-2*pad)/cells.aspect,box.height-2*pad),sx=sy*cells.aspect;
    const radius=Math.max(.7,Math.min(2.1,box.width/520)),t=Math.max(0,Math.min(1,mix));
    for(let cell=0;cell<cells.n;cell++){
      const type=cells.type[cell],a=point(from,cell),b=point(i,cell);
      const x=a.x+(b.x-a.x)*t,y=a.y+(b.y-a.y)*t,alpha=a.alpha+(b.alpha-a.alpha)*t;
      c.globalAlpha=alpha;c.fillStyle=colors[type];c.beginPath();c.arc(box.width/2+(x-.5)*sx,box.height/2+(y-.5)*sy,radius,0,Math.PI*2);c.fill();
    }
    if(i===3&&t>.55){
      const b=centroids().b,bx=box.width/2+(b.x-.5)*sx,by=box.height/2+(b.y-.5)*sy;
      c.globalAlpha=.28;c.strokeStyle='#008e86';c.lineWidth=2;c.setLineDash([5,5]);c.beginPath();c.ellipse(bx,by,Math.max(22,sx*.12),Math.max(18,sy*.1),-.2,0,Math.PI*2);c.stroke();c.setLineDash([]);
    }else if(i===4&&t>.55){
      c.globalAlpha=.55;c.strokeStyle='#8bbab355';c.lineWidth=1;
      for(const x of [.333,.666]){c.beginPath();c.moveTo(box.width*x,pad);c.lineTo(box.width*x,box.height-pad);c.stroke()}
    }
    c.globalAlpha=1;c.strokeStyle='#8bbab355';c.lineWidth=1;c.strokeRect(pad,pad,box.width-2*pad,box.height-2*pad);
    annotation?.replaceChildren();
    for(const [text,left,top] of labels(i)){const tag=document.createElement('span');tag.textContent=text;tag.style.left=left+'%';tag.style.top=top+'%';annotation?.append(tag)}
  }
  function update(next){
    const previous=index;index=Math.max(0,Math.min(4,next));
    buttons().forEach((button,i)=>{if(i===index)button.setAttribute('aria-current','step');else button.removeAttribute('aria-current')});
    if(count)count.textContent=String(index+1);
    steps().forEach((step,i)=>step.classList.toggle('is-active',i===index));
    cancelAnimationFrame(animation);animation=0;
    if(previous===index||reduced.matches){render(index,1,previous);return}
    const started=performance.now(),duration=620;
    const frame=now=>{const p=Math.min(1,(now-started)/duration),e=p<.5?2*p*p:1-((-2*p+2)**2)/2;render(index,e,previous);if(p<1)animation=requestAnimationFrame(frame);else animation=0};
    animation=requestAnimationFrame(frame);
  }
  function jump(next){
    update(next);const target=steps()[index];if(!target)return;
    scrollLock=true;clearTimeout(scrollUnlock);
    const distance=Math.abs(target.getBoundingClientRect().top);
    target.scrollIntoView({behavior:reduced.matches?'auto':'smooth',block:'start'});
    scrollUnlock=setTimeout(()=>{scrollLock=false},reduced.matches?40:Math.min(2400,Math.max(760,Math.round(distance*.85)+700)));
  }
  function keydown(e){
    if(!presentMode()||root.hidden)return;
    if(e.target.closest('input,textarea,select')||e.altKey||e.ctrlKey||e.metaKey)return;
    if(e.key==='ArrowRight'||e.key==='ArrowDown'){e.preventDefault();jump(Math.min(4,index+1))}
    else if(e.key==='ArrowLeft'||e.key==='ArrowUp'){e.preventDefault();jump(Math.max(0,index-1))}
  }
  function applyPresentation(){
    document.body.classList.toggle('present',presentMode());
    if(root)root.dataset.present=presentMode()?'1':'0';
  }
  function open(requested=false){
    if(!root||!root.hidden||isDirectEntry()||(!requested&&!presentMode()&&!wasSeen()))return;
    root.removeAttribute('hidden');root.setAttribute('aria-hidden','false');document.body.classList.add('narrative-open');
    update(0);
    const currentSteps=steps();
    if('IntersectionObserver' in window){
      observer?.disconnect();
      observer=new IntersectionObserver(entries=>{
        const visible=entries.filter(e=>e.isIntersecting).sort((a,b)=>b.intersectionRatio-a.intersectionRatio)[0];
        if(!scrollLock&&visible&&visible.intersectionRatio>=.5&&+visible.target.dataset.narrativeIndex!==index)update(+visible.target.dataset.narrativeIndex);
      },{root:null,rootMargin:'0px',threshold:[.5,.7]});
      currentSteps.forEach(step=>observer.observe(step));
    }else currentSteps.forEach((step,i)=>step.addEventListener('focus',()=>update(i)));
    buttons().forEach(button=>button.onclick=()=>jump(+button.dataset.narrativeStep));
    resize=()=>render(index,1,index);window.addEventListener('resize',resize,{passive:true});
  }
  function close(){
    if(!root)return;
    remember();cancelAnimationFrame(animation);animation=0;clearTimeout(scrollUnlock);scrollLock=false;observer?.disconnect();observer=null;
    if(resize){window.removeEventListener('resize',resize);resize=null}
    root.setAttribute('hidden','');root.setAttribute('aria-hidden','true');document.body.classList.remove('narrative-open');
  }
  // 演示中临时切换系统偏好时也立即结束粒子插值和滚动。
  reduced.addEventListener?.('change',()=>{
    if(!reduced.matches||root.hidden)return;
    if(scrollLock)steps()[index]?.scrollIntoView({behavior:'instant',block:'start'});
    update(index);
  });
  window.addEventListener('keydown',keydown);
  applyPresentation();
  return {open,close,applyPresentation,isOpen:()=>Boolean(root&&!root.hidden)};
}
