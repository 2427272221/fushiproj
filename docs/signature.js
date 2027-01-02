// 20C · 把 26 个簇的比例按最大余数法分配到整数名额，再在簇内无放回等概率抽取。
// 只保留公开画布中的行下标，不另存坐标，也不把待复核的小簇归入已注释的大类。
function signatureSample(size){
  const left=atlas.clusters.map(c=>c.n);
  const quotas=left.map(n=>n*size/cells.n),need=quotas.map(Math.floor);
  const order=left.map((_,i)=>i).sort((a,b)=>(quotas[b]-need[b])-(quotas[a]-need[a]));
  const extra=size-need.reduce((a,b)=>a+b,0);
  for(let i=0;i<extra;i++)need[order[i]]++;
  let seed=131907,at=0;
  const ids=new Uint32Array(size);
  for(let i=0;i<cells.n;i++){
    seed=(Math.imul(1664525,seed)+1013904223)>>>0;
    const c=cells.cluster[i];
    if(seed/4294967296*left[c]--<need[c]){
      ids[at++]=i;
      need[c]--;
    }
  }
  return ids;
}

// 每粒只上传一次。沿螺旋轴匹配终点的投影秩，让相邻粒子成束舒展，避免全屏随机对穿。
function signatureFlow(canvas,ids,box){
  const gl=canvas.getContext('webgl',{antialias:false,depth:false,failIfMajorPerformanceCaveat:true});
  if(!gl)return null;
  const program=gl.createProgram();
  function attach(kind,source){
    const shader=gl.createShader(kind);
    gl.shaderSource(shader,source);
    gl.compileShader(shader);
    gl.attachShader(program,shader);
    gl.deleteShader(shader);
  }
  attach(gl.VERTEX_SHADER,`
    precision highp float;
    attribute vec2 target;
    attribute vec3 color;
    attribute vec4 helix;
    uniform vec2 extent;
    uniform float time, diameter;
    varying vec4 ink;
    void main(){
      float u=helix.x, strand=helix.y, noise=helix.z, spread=helix.w;
      float age=clamp((time-.42)*.5,0.,1.);
      float onset=.40*u+.045*noise;
      float p=smoothstep(onset,onset+.555,age);
      float phase=u*16.65-.36+time*.85;
      float depth=cos(phase)*strand;
      vec2 axis=normalize(vec2(1.,-.54)), normal=vec2(-axis.y,axis.x);
      float radius=.157+.007*cos(phase*2.);
      vec2 start=axis*((u-.5)*1.04+depth*.026)+normal*(sin(phase)*strand*radius+spread);
      float arc=p*(1.-p)*4.;
      vec2 drift=normal*(.088*strand+.075*sin(u*10.+3.*p)+noise*.045)
                 +axis*(.045*cos(phase+3.*p)+spread*1.6);
      vec2 point=mix(start*.86,target,p)+arc*drift;
      gl_Position=vec4(point*extent*vec2(1.,-1.),0.,1.);
      float tint=smoothstep(.16,.88,p);
      float light=.5+.5*depth;
      float size=mix(.65+light*.5,1.,p);
      gl_PointSize=diameter*size;
      vec3 teal=mix(vec3(.18,.48,.56),vec3(.59,.97,.91),light);
      ink=vec4(mix(teal,color,tint),mix(.36+.48*light,.88,p));
    }`);
  attach(gl.FRAGMENT_SHADER,`
    precision mediump float;
    varying vec4 ink;
    void main(){
      float a=ink.a*(1.-smoothstep(.23,.5,length(gl_PointCoord-.5)));
      gl_FragColor=vec4(ink.rgb*a,a);
    }`);
  gl.linkProgram(program);
  if(!gl.getProgramParameter(program,gl.LINK_STATUS))return null;
  gl.useProgram(program);
  const {w,h,sy,ratio}=box;
  gl.uniform2f(gl.getUniformLocation(program,'extent'),2*sy/w,2*sy/h);
  gl.uniform1f(gl.getUniformLocation(program,'diameter'),Math.max(2.35,sy/195)*ratio);
  const time=gl.getUniformLocation(program,'time');
  const rgb=starTypes.map(hex=>hex.slice(1).match(/../g).map(v=>parseInt(v,16)/255));
  const points=new Float32Array(ids.length*9);
  const {x,y,type,aspect}=cells;
  const along=i=>x[i]*aspect-.54*y[i];
  ids.sort((i,j)=>along(i)-along(j));
  let seed=20;
  const rand=()=>((seed=Math.imul(1664525,seed)+1013904223>>>0)/4294967296);
  for(let j=0;j<ids.length;j++){
    const i=ids[j],k=j*9;
    points[k]=(x[i]-.5)*aspect;points[k+1]=y[i]-.5;
    points.set(rgb[type[i]],k+2);
    // 两条带状链及 36 组横档共用同一批粒子。疏密、明暗只影响示意起点。
    const rung=j%5===0,u=j/(ids.length-1);
    points[k+5]=rung?(Math.floor(u*36)+.5)/36+(rand()-.5)*.003:u;
    points[k+6]=rung?rand()*2-1:(j%2?1:-1)+(rand()-.5)*.08;
    points[k+7]=rand();
    points[k+8]=(rand()+rand()+rand()-1.5)*(rung ? .003 : .016);
  }
  gl.bindBuffer(gl.ARRAY_BUFFER,gl.createBuffer());
  gl.bufferData(gl.ARRAY_BUFFER,points,gl.STATIC_DRAW);
  for(const [name,n,offset] of [['target',2,0],['color',3,2],['helix',4,5]]){
    const loc=gl.getAttribLocation(program,name);
    gl.enableVertexAttribArray(loc);
    gl.vertexAttribPointer(loc,n,gl.FLOAT,false,36,offset*4);
  }
  gl.enable(gl.BLEND);
  gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
  return seconds=>{
    gl.clear(gl.COLOR_BUFFER_BIT);
    gl.uniform1f(time,seconds);
    gl.drawArrays(gl.POINTS,0,ids.length);
  };
}

// 签名幕在与封面完全相同的画幅着陆，淡出时由全量细胞和簇引线原位接替。
export function showSignature(root){
  const field=$('#sig-field'),title=$('#sig-title span');
  const text=title.textContent, compact=mobile()||matchMedia('(pointer:coarse)').matches;
  const ids=signatureSample(compact?8000:16000);
  const weak=navigator.hardwareConcurrency<=2 || navigator.deviceMemory<=2 || navigator.connection?.saveData;
  let frame,timer,canvas;
  function stop(){
    cancelAnimationFrame(frame);
    clearTimeout(timer);
    motion.removeEventListener?.('change',still);
    window.removeEventListener('resize',still);
    document.removeEventListener('visibilitychange',background);
    title.textContent=text;
  }
  function background(){if(document.hidden)root.close()}
  root.addEventListener('close',stop,{once:true});
  function prepare(){
    const w=field.clientWidth,h=field.clientHeight,ratio=Math.min(devicePixelRatio||1,2);
    const sy=coverScale(w,h,cells.aspect);
    canvas?.remove();
    canvas=document.createElement('canvas');
    canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);
    field.prepend(canvas);
    return {w,h,sy,ratio};
  }
  function land({w,h,sy},moving){
    root.dataset.phase='umap';
    $('#sig-stage').textContent='UMAP · 抽样 '+fmt(ids.length);
    timer=setTimeout(()=>{
      if(!root.open)return;
      if(moving&&motion.matches){
        root.animate([{opacity:1},{opacity:0}],{duration:240,fill:'forwards'}).onfinish=()=>root.close();
      }else root.close();
    },moving?530:850);
  }
  function still(){
    if(!root.open)return;
    stop();
    root.dataset.mode='static';
    const box=prepare(),{w,h,sy,ratio}=box;
    const c=canvas.getContext('2d');
    if(!c){root.close();return}
    c.scale(ratio,ratio);
    c.globalAlpha=.83;
    const radius=Math.max(.77,sy/(compact?330:450));
    // 静态路径只画一次，不申请 WebGL 上下文，不启动动画循环。
    for(const i of ids){
      c.fillStyle=starTypes[cells.type[i]];
      c.beginPath();
      c.arc(w/2+(cells.x[i]-.5)*sy*cells.aspect,h/2+(cells.y[i]-.5)*sy,radius,0,Math.PI*2);
      c.fill();
    }
    land(box,false);
  }
  if(!motion.matches||compact||weak||!root.animate)return still();
  const box=prepare();
  let draw;
  try{draw=signatureFlow(canvas,ids,box)}catch{/* 驱动拒绝初始化时切到静态图。 */}
  if(!draw)return still();
  canvas.addEventListener('webglcontextlost',still,{once:true});
  motion.addEventListener?.('change',still);
  window.addEventListener('resize',still,{once:true});
  document.addEventListener('visibilitychange',background);
  root.dataset.mode='flow';
  root.dataset.phase='dna';
  const letters=Array.from(text,(_,i)=>{
    const el=document.createElement('i');
    el.className='base';
    el.textContent='ACGTA'[i];
    return el;
  });
  title.replaceChildren(...letters);
  let last=-1,start;
  function advanceSignature(now){
    if(!root.open)return;
    start??=now;
    const ms=now-start;
    if(ms>=420&&root.dataset.phase==='dna')root.dataset.phase='flow';
    const step=Math.floor(ms/68);
    if(step!==last&&last<21){
      last=step;
      letters.forEach((el,i)=>{
        const decoded=step>=7+3*i;
        el.classList.toggle('base',!decoded);
        el.textContent=decoded?text[i]:'ACGT'[(step*3+i+i*step)%4];
      });
      if(step>=21)title.textContent=text;
    }
    draw(ms/1000);
    if(ms<2420)frame=requestAnimationFrame(advanceSignature);
    else land(box,true);
  }
  // 先提交静止的第一帧，等驱动完成冷启动后，再按浏览器时间轴推进。
  draw(0);
  frame=requestAnimationFrame(()=>{if(root.open)frame=requestAnimationFrame(advanceSignature)});
}
