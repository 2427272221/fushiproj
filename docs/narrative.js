'use strict';

// 滚动位置是唯一的时钟。镜头使用全图已有的簇中位点，回滚时沿原路径返回。
const clamp=t=>Math.max(0,Math.min(1,t));
const smooth=t=>{t=clamp(t);return t*t*(3-2*t)};
const mix=(a,b,t)=>a+(b-a)*t;
const titles=[
  ['全图参照'],['Treg ↑','B 谱系 ↑'],['NK / 细胞毒 T ↓'],['B 谱系 → TLS 候选'],
  ['GSE131907','GSE154826','TCGA-LUAD']
];
const legends=[
  'GSE131907　/　UMAP　·　向下滚动',
  '配对组成　/　金色为 Treg，珊瑚色为 B 谱系',
  '原簇 3　/　灰色表示相对占比下降',
  '环形为聚集示意，非切片实测坐标',
  '三列复用原图点位示意，非三套实测 UMAP'
];

function makeField(canvas,cells,colors,anchors){
  const {x,y,n,type,cluster,aspect}=cells;
  const ctx=canvas.getContext('2d',{alpha:false});
  const [tx,ty]=anchors[9],[nx,ny]=anchors[3];
  // Treg 近景把上侧的 B 细胞留在画内，随后移向原簇 3。
  const frames=[[.5,.5,.89],[tx,ty-.09,2.25],[nx-.04,ny,3.32],[.60,.26,1.56],[.5,.5,.89]];
  // 只让 B 谱系离开原来的投影。固定角度和半径，避免滚动中重新抽样产生闪烁。
  const ringX=new Float32Array(n),ringY=new Float32Array(n);
  for(let i=0;i<n;i++)if(type[i]===4){
    const angle=i*2.39996323,r=.254+.065*Math.sin(i*31.71)*Math.sin(i*17.48)+.014*Math.cos(3*angle);
    ringX[i]=r*Math.cos(angle);ringY[i]=r*Math.sin(angle);
  }
  const rgb=colors.map(hex=>[1,3,5].map(k=>parseInt(hex.slice(k,k+2),16)));
  const table=new Uint8ClampedArray(colors.length*4);
  let frame,pixels,w,h,unit;
  function resize(){
    const box=canvas.getBoundingClientRect();
    if(!box.width||!box.height)return;
    const ratio=Math.min(devicePixelRatio||1,2,1100/Math.max(box.width,box.height));
    w=canvas.width=Math.round(box.width*ratio);
    h=canvas.height=Math.round(box.height*ratio);
    unit=Math.min(w,h);
    frame=ctx.createImageData(w,h);
    pixels=frame.data;
  }
  // 亚像素分摊到四个相邻像素，避免慢滚时散点按整数像素跳动。
  function dot(p,a,r,g,b){
    a=Math.min(1,a);
    pixels[p]+=(r-pixels[p])*a;
    pixels[p+1]+=(g-pixels[p+1])*a;
    pixels[p+2]+=(b-pixels[p+2])*a;
  }
  function draw(progress){
    if(!frame)return;
    const i=Math.min(3,Math.floor(progress)),t=smooth((progress-i-.08)/.88);
    const a=frames[i],b=frames[i+1],cx=mix(a[0],b[0],t),cy=mix(a[1],b[1],t);
    const scale=unit*a[2]*(b[2]/a[2])**t;
    const ring=smooth((progress-2.53)/.44),panels=smooth((progress-3.1)/.84);
    const side=Math.min(unit*.72,w*.28);
    const treg=smooth((progress-.40)/.33)*(1-smooth((progress-1.06)/.39));
    const nk=smooth((progress-1.28)/.28)*(1-smooth((progress-2.07)/.4));
    const grey=smooth((progress-1.62)/.27);
    const earlyB=smooth((progress-.76)/.17)*(1-smooth((progress-1.03)/.25));
    const lateB=smooth((progress-2.31)/.34)*(1-panels);
    // 色彩和曝光随文字揭示。原簇 3 保留全部点位，在第三幕由紫色退到灰色。
    const context=(1-smooth((progress-.08)/.48))+.88*panels;
    // 第三幕保留原簇 3 的灰色语义，同时抬高整片点云的可读亮度。
    const act3Light=smooth((progress-1.92)/.24)*(1-smooth((progress-2.82)/.32));
    const travel=Math.sin(Math.PI*t)**2;
    for(let k=0;k<rgb.length;k++){
      const hot=k===3?treg:k===2?nk:k===4?earlyB+lateB:0;
      const exposure=clamp(.21+.79*context+.33*travel+.16*act3Light+hot-.09*lateB);
      for(let j=0;j<3;j++){
        const base=[27,26,33][j];
        let color=rgb[k][j];
        if(k===2)color=mix(color,[129,126,124][j],nk*grey);
        if(k===3)color=mix(color,[255,214,132][j],treg);
        if(k===4)color=mix(color,[255,188,130][j],lateB);
        table[4*k+j]=mix(base,color,exposure);
      }
      table[4*k+3]=Math.min(255,68+context*65+hot*187+travel*51)-(k===2?58*nk*grey:0);
    }
    const buf=new Uint32Array(pixels.buffer);
    pixels.set([27,26,33,255]);buf.fill(buf[0]);
    const power=Math.max(.86,Math.min(1.7,unit/500));
    for(let id=0;id<n;id++){
      let u=(x[id]-cx)*scale*aspect,v=(y[id]-cy)*scale;
      if(ring&&type[id]===4){
        u=mix(u,ringX[id]*unit,ring);
        v=mix(v,ringY[id]*unit,ring);
      }
      // 三列仅为方向对照插图。每个原始点有唯一去处，列宽不编码队列规模。
      if(panels){
        u=mix(u,(id%3-1)*w*.38+(x[id]-.5)*side*aspect,panels);
        v=mix(v,(y[id]-.5)*side,panels);
      }
      u+=w/2-.5;v+=h/2-.5;
      if(u<0||v<0||u>=w-1||v>=h-1)continue;
      const key=(cluster[id]===3?2:type[id])*4;
      const ix=u|0,iy=v|0,p=(iy*w+ix)*4,dx=u-ix,dy=v-iy;
      const r=table[key],g=table[key+1],blue=table[key+2];
      const weight=table[key+3]*power/128;
      const lo=(1-dy)*weight,hi=dy*weight;
      dot(p,(1-dx)*lo,r,g,blue);dot(p+4,dx*lo,r,g,blue);
      dot(p+4*w,(1-dx)*hi,r,g,blue);dot(p+4*w+4,dx*hi,r,g,blue);
    }
    ctx.putImageData(frame,0,0);
    // 光只落在调节性 T 细胞的投影中心，不随时间自行闪动。
    if(treg){
      const x0=w/2+(tx-cx)*scale*aspect,y0=h/2+(ty-cy)*scale;
      const glow=ctx.createRadialGradient(x0,y0,0,x0,y0,.34*unit);
      glow.addColorStop(0,'#ffb14f4a');glow.addColorStop(1,'#ffac4600');
      ctx.globalAlpha=treg;ctx.fillStyle=glow;ctx.fillRect(0,0,w,h);ctx.globalAlpha=1;
    }
  }
  return {resize,draw};
}

export function createNarrativeController({root,canvas,cells,colors,anchors,reduced,presentMode,isDirectEntry}){
  const field=makeField(canvas,cells,colors,anchors);
  const stage=root.querySelector('.narrative-stage'),count=root.querySelector('#narrative-count');
  const notes=root.querySelector('#narrative-annotation'),legend=root.querySelector('.narrative-legend');
  const steps=[...root.querySelectorAll('.narrative-step')];
  const buttons=[...root.querySelectorAll('[data-narrative-step]')];
  let index=-1,request=0,last=-1,stride=0,destination=null;
  function select(next){
    if(next===index)return;
    index=next;
    for(const [i,el] of steps.entries()){
      const current=i===index;
      el.classList.toggle('is-active',current);
      el.inert=!current;
      if(current)buttons[i].setAttribute('aria-current','step');
      else buttons[i].removeAttribute('aria-current');
    }
    count.textContent=String(index+1);
    legend.textContent=legends[index];
    notes.dataset.act=index;
    notes.replaceChildren(...titles[index].map(text=>{
      const label=document.createElement('span');label.textContent=text;return label;
    }));
  }
  function render(){
    request=0;
    if(root.hidden||!stride)return;
    const raw=clamp(-root.getBoundingClientRect().top/(4*stride))*4;
    const next=Math.round(raw),p=reduced.matches?next:raw;
    if(destination!==null&&Math.abs(raw-destination)<.003)destination=null;
    if(p===last)return;
    last=p;
    select(next);
    // 上一幕退出后再逐句显露，读数和脚注作为整体出现，数字从不插值。
    const phase=p-index,leave=1-smooth((phase-.22)/.34);
    const reveal=delay=>smooth((phase+.55-delay)/.22)*leave;
    const step=steps[index];
    step.style.setProperty('--lead',reveal(0));
    step.style.setProperty('--line',reveal(.11));
    step.style.setProperty('--detail',reveal(.24));
    step.style.setProperty('--caption',reveal(.30));
    notes.style.opacity=reveal(.13);
    if(index===1)notes.lastChild.style.opacity=reveal(.27);
    legend.style.opacity=reveal(.18);
    field.draw(p);
  }
  function queue(){if(!request)request=requestAnimationFrame(render)}
  function resize(){
    if(root.hidden)return;
    // 横竖屏切换时保持当前阅读位置。首开由原路由定位到第一幕。
    const previous=stride;
    stride=stage.offsetHeight;
    root.style.height=5*stride+'px';
    if(last>=0&&stride!==previous&&-root.getBoundingClientRect().top<=4*previous+1)jumpTo(last);
    last=-1;field.resize();queue();
  }
  function jumpTo(p,behavior='instant'){
    const top=scrollY+root.getBoundingClientRect().top+stride*p;
    window.scrollTo({top,behavior});
  }
  function jump(i){
    destination=Math.max(0,Math.min(4,i));
    jumpTo(destination,reduced.matches?'instant':'smooth');
    queue();
  }
  function keydown(e){
    if(!presentMode()||root.hidden||e.altKey||e.ctrlKey||e.metaKey||e.target.closest('input,textarea,select'))return;
    const by={ArrowRight:1,ArrowDown:1,ArrowLeft:-1,ArrowUp:-1}[e.key];
    if(!by)return;
    e.preventDefault();jump((destination??index)+by);
  }
  function applyPresentation(){
    document.body.classList.toggle('present',presentMode());
    root.dataset.present=presentMode()?'1':'0';
  }
  function interrupt(){destination=null}
  function open(requested=false){
    if(!root.hidden||isDirectEntry()||(!requested&&!presentMode()))return;
    root.hidden=false;root.setAttribute('aria-hidden','false');
    document.body.classList.add('narrative-open');
    resize();
    window.addEventListener('scroll',queue,{passive:true});
    window.addEventListener('resize',resize);
    window.addEventListener('wheel',interrupt,{passive:true});
    window.addEventListener('touchstart',interrupt,{passive:true});
    window.addEventListener('keydown',keydown);
  }
  function close(){
    window.removeEventListener('scroll',queue);
    window.removeEventListener('resize',resize);
    window.removeEventListener('wheel',interrupt);
    window.removeEventListener('touchstart',interrupt);
    window.removeEventListener('keydown',keydown);
    cancelAnimationFrame(request);request=0;destination=null;last=-1;
    root.hidden=true;root.setAttribute('aria-hidden','true');
    document.body.classList.remove('narrative-open');
  }
  reduced.addEventListener?.('change',()=>{
    if(root.hidden)return;
    if(reduced.matches)jump(destination??index);
    queue();
  });
  buttons.forEach((button,i)=>button.onclick=()=>jump(i));
  applyPresentation();
  return {open,close,applyPresentation,isOpen:()=>!root.hidden};
}
