// 20C 签名幕验收。只在此测试进程内读取实际顶点与像素，不向页面提供回放参数。
'use strict';
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path');
const assert=require('node:assert/strict');
const root=process.argv[2]||'http://127.0.0.1:20183/lung-immune-atlas/';
const out=process.argv[3]||'tmp/task20c_acceptance';
const file=name=>path.join(__dirname,'../docs/data',name);
const atlas=JSON.parse(fs.readFileSync(file('atlas.json'))),bin=fs.readFileSync(file('cells.bin'));
const N=atlas.n,aspect=atlas.span[0]/atlas.span[1];

// 按公开二进制文件原始整数坐标反查。点相撞时按颜色和出现次数分别核销。
function verify({points,palette,covered,sy},expected){
  const rows=new Map(),counts=atlas.clusters.map(()=>0);
  const rgb=palette.map(c=>parseInt(c.slice(1),16));
  for(let i=0;i<N;i++){
    const x=bin.readUInt16LE(i*2),y=bin.readUInt16LE((N+i)*2),c=bin[N*4+i]&31;
    const t=atlas.clusters[c].type,key=x+','+y+','+rgb[t<0?16:t];
    if(!rows.has(key))rows.set(key,[]);
    rows.get(key).push(c);
  }
  let maxError=0;
  assert.equal(points.length,expected);
  for(const [x,y,color] of points){
    const a=Math.round((x/aspect+.5)*65535),b=Math.round((.5-y)*65535);
    const key=a+','+b+','+color;
    assert.ok(rows.get(key)?.length,'落点或颜色不属于公开源数据 '+key);
    counts[rows.get(key).pop()]++;
    maxError=Math.max(maxError,Math.hypot(x-(a/65535-.5)*aspect,y-(.5-b/65535))*sy);
  }
  const maxQuota=Math.max(...counts.map((n,c)=>Math.abs(n-expected*atlas.clusters[c].n/N)));
  assert.ok(counts.every(n=>n>0)&&maxQuota<1&&maxError<.001);
  assert.equal(covered,expected);
  console.log(JSON.stringify({expected,covered,counts,maxErrorPx:maxError,maxQuota}));
}

function observe(){
  const log=window.proof={static:[]};
  // 分镜可能在低速机器上跨过自动关闭时刻。仅在这里留出截图时间，自动退出由实测脚本验证。
  const nativeTimeout=window.setTimeout;
  window.setTimeout=(fn,ms,...args)=>nativeTimeout(fn,[12000,1430,1850].includes(ms)?60000:ms,...args);
  const arc=CanvasRenderingContext2D.prototype.arc;
  CanvasRenderingContext2D.prototype.arc=function(x,y,...args){
    if(this.canvas.parentElement?.id==='sig-field')log.static.push([x,y,parseInt(this.fillStyle.slice(1),16)]);
    return arc.call(this,x,y,...args);
  };
  const proto=WebGLRenderingContext.prototype,buffer=proto.bufferData,draw=proto.drawArrays;
  proto.bufferData=function(target,data,...args){
    if(this.canvas.parentElement?.id==='sig-field')log.data=data.slice();
    return buffer.call(this,target,data,...args);
  };
  proto.drawArrays=function(...args){
    draw.apply(this,args);
    if(this.canvas.parentElement?.id!=='sig-field'||!log.end)return;
    const {width:w,height:h}=this.canvas;
    log.rgba=new Uint8Array(w*h*4);
    this.readPixels(0,0,w,h,this.RGBA,this.UNSIGNED_BYTE,log.rgba);
    if(this.getError()!==this.NO_ERROR)throw Error('WebGL 像素回读失败');
  };
  // 分镜截图只控制签名幕时钟。实际帧率由 task20c_frames 独立测量。
  const raf=window.requestAnimationFrame;
  window.requestAnimationFrame=fn=>{
    if(fn.name==='advanceSignature'){
      log.next=fn;
      return -1;
    }
    return raf(fn);
  };
}
function extract(){
  const canvas=document.querySelector('#sig-field canvas');
  const {width:w,height:h,clientWidth:W,clientHeight:H}=canvas;
  const sy=Math.min(W/cells.aspect,H)*.91;
  const {data,rgba}=window.proof,points=[];
  let pixels=rgba,covered=0;
  if(data){
    for(let i=0;i<data.length;i+=9){
      const rgb=[2,3,4].reduce((v,k)=>v*256+Math.round(data[i+k]*255),0);
      points.push([data[i],data[i+1],rgb]);
    }
  }else{
    pixels=canvas.getContext('2d').getImageData(0,0,w,h).data;
    for(const [x,y,c] of window.proof.static)points.push([(x-W/2)/sy,(y-H/2)/sy,c]);
  }
  // 独立检查最终帧：按中心投影，每个终点附近必须有真实着墨，能检出轴翻转或比例偏差。
  for(const [x,y] of points){
    const px=Math.floor(w*(.5+x*sy/W)),py=Math.floor(h*(.5+(data?-y:y)*sy/H));
    let hit=false;
    for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)if(pixels[4*((py+i)*w+px+j)+3]>0)hit=true;
    if(hit)covered++;
  }
  if(covered!==points.length)throw Error(JSON.stringify({covered,w,h,W,H,sy,ink:pixels.filter((v,i)=>v>0&&i%4===3).length}));
  return {points,covered,palette:colors,sy};
}

async function run(browser,width,name,fn){
  const mobile=width<800, height=mobile?(width===320?640:844):900;
  const ctx=await browser.newContext({viewport:{width,height},isMobile:mobile,hasTouch:mobile,
    locale:'zh-CN',deviceScaleFactor:mobile?2:1,reducedMotion:name==='reduced'?'reduce':'no-preference'});
  try{
    const p=await ctx.newPage(),errors=[];
    p.setDefaultTimeout(20000);
    p.on('pageerror',e=>errors.push(e.message));
    p.on('response',r=>{if(r.status()>=400)errors.push([r.status(),r.url()])});
    await p.addInitScript(()=>{
      window.opened=0;
      const show=HTMLDialogElement.prototype.showModal;
      HTMLDialogElement.prototype.showModal=function(){
        if(this.id==='signature'){
          window.opened++;
          window.drawnOnOpen=performance.getEntriesByName('atlas-atlas-drawn').length>0;
        }
        return show.call(this);
      };
    });
    const go=async(suffix='')=>{
      const r=await p.goto(root+suffix,{waitUntil:'domcontentloaded',timeout:45000});
      assert.equal(r.status(),200);
    };
    await fn(p,go);
    assert.deepEqual(errors,[]);
    console.log(JSON.stringify({width,name,pass:true}));
  }finally{await ctx.close()}
}
async function bounds(p){
  assert.deepEqual(await p.evaluate(()=>{
    const bad=[];
    for(const el of document.querySelectorAll('html,#signature,.sig-shell,.sig-line,.sig-copy,#sig-title,#sig-field,.sig-tags span,#sig-skip')){
      const rect=el.getBoundingClientRect();
      if(rect.left<-.5||rect.right>innerWidth+.5||el.scrollWidth>el.clientWidth+1||
          (el.tagName!=='HTML'&&(rect.top<-.5||rect.bottom>innerHeight+.5)))bad.push([el.id||el.className,rect.toJSON()]);
    }
    return bad;
  }),[]);
  assert.equal(await p.locator('#sig-note').innerText(),'示意过渡，非同一细胞追踪');
  assert.equal(await p.locator('#sig-skip').innerText(),'跳过动画，直接探索');
  assert.match(await p.locator('#signature').innerText(),/pub\.kk/);
}
async function atlasReady(p){
  await p.waitForSelector('#scene canvas[data-drawn]');
  await p.waitForSelector('#signature',{state:'detached'});
  assert.equal(await p.locator('.legend.type button').count(),17);
  assert.equal(await p.locator('nav [aria-current]').getAttribute('data-page'),'atlas');
}
async function gallery(browser,width){
  await run(browser,width,'gallery',async(p,go)=>{
    await p.addInitScript(observe);
    await go();
    const shot=label=>p.screenshot({path:path.join(out,label+'-'+width+'.png')});
    if(width===1440){
      await p.waitForFunction(()=>!!window.proof.next);
      for(const ms of [0,900,1420,1940,2420]){
        await p.evaluate(ms=>{
          window.proof.end=ms===2420;
          window.proof.next(ms);
        },ms);
        if(ms===0)assert.notEqual(await p.locator('#sig-title span').textContent(),'单细胞图谱');
        if(ms<2420){
          assert.equal(await p.locator('.sig-tags span').count(),0);
          await bounds(p);
          await shot('t'+ms);
        }
      }
      await p.waitForTimeout(450);
    }else await p.waitForSelector('#signature[data-mode=static][data-phase=umap]');
    assert.equal(await p.evaluate(()=>window.drawnOnOpen),width<800);
    const results=await p.evaluate(extract);
    await shot('umap');
    assert.equal(await p.locator('#sig-title span').textContent(),'单细胞图谱');
    assert.equal(await p.locator('.sig-tags span').count(),width===1440?6:4);
    await bounds(p);
    verify(results,width===1440?16000:8000);
    await p.locator('#sig-skip').click();
    await atlasReady(p);
    await shot('explorer');
    await p.reload({waitUntil:'domcontentloaded'});
    await atlasReady(p);
    assert.equal(await p.evaluate(()=>window.opened),0);
  });
}
async function routes(browser){
  for(const [suffix,selector] of [['?view=atlas','.legend.type'],['?from=paper#compare/3','.detail h2:text-is("Treg")'],
    ['#atlas/c9','.markers'],['#gene/FOXP3','.genes canvas[data-drawn]'],['#space','.spatial canvas[data-drawn]']]){
    await run(browser,1440,suffix,async(p,go)=>{
      await go(suffix);
      await p.waitForSelector(selector);
      assert.equal(await p.evaluate(()=>window.opened),0);
      assert.equal(await p.locator('#signature').count(),0);
    });
  }
  for(const name of ['reduced','weak','noWebGL','skip','escape','switch','blocked','early','expired']){
    await run(browser,1440,name,async(p,go)=>{
      if(name==='weak'||name==='expired')await p.addInitScript(()=>Object.defineProperty(navigator,'hardwareConcurrency',{value:2}));
      if(name==='blocked')await p.addInitScript(()=>Object.defineProperty(window,'localStorage',{get(){throw Error('禁用存储')}}));
      if(name==='noWebGL')await p.addInitScript(()=>{
        const get=HTMLCanvasElement.prototype.getContext;
        HTMLCanvasElement.prototype.getContext=function(k,...args){return k==='webgl'?null:get.call(this,k,...args)};
      });
      let release;
      // 锁住数据请求，分别验证等待期跳过与延迟开幕超时。这里只提前触发兜底计时器。
      if(name==='expired')await p.addInitScript(()=>{
        const timeout=window.setTimeout;
        window.setTimeout=(fn,ms,...args)=>timeout(fn,ms===12000?50:ms,...args);
      });
      if(name==='early'||name==='expired'){
        const gate=new Promise(resolve=>{release=resolve});
        await p.route('**/cells.bin',async r=>{await gate;await r.continue()});
      }
      await go();
      if(name==='expired'){
        await p.waitForSelector('#signature',{state:'detached'});
        release();
        await atlasReady(p);
        assert.equal(await p.evaluate(()=>window.opened),0);
        return;
      }
      if(name==='blocked'){
        await atlasReady(p);
        assert.equal(await p.evaluate(()=>window.opened),0);
        return;
      }
      await p.waitForSelector('#signature[open]');
      if(name==='early'){
        await p.waitForSelector('.sig-pending svg');
        assert.equal(await p.evaluate(()=>window.drawnOnOpen),false);
        await p.locator('#sig-skip').click();
        release();
      }else if(['weak','reduced','noWebGL'].includes(name)){
        await p.waitForSelector('#signature[data-mode=static][data-phase=umap]');
        assert.equal(await p.evaluate(()=>window.drawnOnOpen),name!=='noWebGL');
        assert.equal(await p.locator('#sig-title i').count(),0);
        await p.locator('#sig-skip').click();
      }else{
        await p.waitForSelector('#signature[data-phase=flow]');
        if(name==='escape')await p.keyboard.press('Escape');
        else if(name==='switch'){
          await p.evaluate(()=>{location.hash='compare'});
          await p.waitForSelector('.comparison');
          await p.waitForSelector('#signature',{state:'detached'});
          return;
        }else await p.locator('#sig-skip').click();
      }
      await atlasReady(p);
      assert.ok(await p.evaluate(()=>performance.now()<30000));
      if(name==='skip'){
        await p.locator('nav [data-page="compare"]').click();
        await p.waitForSelector('.comparison');
        await go();
        await atlasReady(p);
        assert.equal(await p.evaluate(()=>window.opened),0);
      }
    });
  }
}
(async()=>{
  fs.mkdirSync(out,{recursive:true});
  const browser=await chromium.launch({channel:'chrome',headless:true,...(process.env.ATLAS_PROXY?{proxy:{server:process.env.ATLAS_PROXY}}:{})});
  try{
    console.log(root,browser.version(),new Date());
    for(const w of [1440,320,390])await gallery(browser,w);
    await routes(browser);
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
