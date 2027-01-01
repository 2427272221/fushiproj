// 20C 无截图测速。桌面只计 WebGL 实画帧，静态设备单报浏览器给出的刷新机会。
'use strict';
const {chromium}=require('playwright');
const assert=require('node:assert/strict');
const root=process.argv[2]||'http://127.0.0.1:20183/lung-immune-atlas/';
async function trial(browser,width,height){
  const mobile=width<800;
  const ctx=await browser.newContext({viewport:{width,height},isMobile:mobile,hasTouch:mobile,deviceScaleFactor:mobile?2:1,locale:'zh-CN'});
  try{
    const page=await ctx.newPage(),errors=[];
    page.on('pageerror',e=>errors.push(e.message));
    page.on('response',r=>{if(!r.ok()&&r.status()>=400)errors.push([r.status(),r.url()])});
    await page.addInitScript(()=>{
      const log=window.sampling={draws:[],refresh:[],phases:[]};
      const original=WebGLRenderingContext.prototype.drawArrays;
      WebGLRenderingContext.prototype.drawArrays=function(...args){
        original.apply(this,args);
        if(this.canvas.parentElement?.id==='sig-field'){
          log.draws.push([document.timeline.currentTime,document.querySelector('#signature').dataset.phase,args[2]]);
        }
      };
      const observer=new MutationObserver(changes=>{
        for(const {target,attributeName} of changes){
          if(target.id!=='signature')continue;
          if(attributeName==='open'&&!target.open){log.exit=performance.now();observer.disconnect()}
          if(attributeName!=='data-phase')continue;
          log.phases.push([target.dataset.phase,performance.now()]);
          log.mode=target.dataset.mode;
          if(log.mode==='static')requestAnimationFrame(function sample(t){
            if(!target.open)return;
            log.refresh.push(t);
            requestAnimationFrame(sample);
          });
        }
      });
      observer.observe(document,{subtree:true,attributes:true,attributeFilter:['open','data-phase']});
    });
    const response=await page.goto(root,{timeout:45000,waitUntil:'domcontentloaded'});
    assert.equal(response.status(),200);
    await page.waitForSelector('#scene canvas[data-drawn]');
    await page.waitForFunction(()=>window.sampling.exit>0,null,{timeout:18000,polling:250});
    const log=await page.evaluate(()=>{
      const data=performance.getEntriesByType('resource').filter(r=>r.name.includes('/data/'));
      return {...window.sampling,atlas:performance.getEntriesByName('atlas-atlas-drawn')[0].startTime,
        files:data.map(r=>r.name.split('/').pop()).sort(),bytes:data.reduce((s,r)=>s+r.decodedBodySize,0)};
    });
    assert.deepEqual(errors,[]);
    assert.deepEqual(log.files,['atlas.json','cells.bin']);
    assert.equal(log.bytes,487429);
    assert.equal(log.mode,mobile?'static':'flow');
    assert.deepEqual(log.phases.map(p=>p[0]),mobile?['umap']:['dna','flow','umap']);
    assert.ok(log.exit<30000);
    const moving=log.draws.filter(d=>d[1]==='flow');
    assert.ok(log.draws.every(d=>d[2]===16000));
    if(mobile)assert.equal(log.draws.length,0);
    // 浏览器时间轴逐帧相减。第一帧之前的初始化和落点之后的文字动画不算变形。
    const ts=mobile?log.refresh:moving.map(d=>d[0]);
    assert.ok(ts.length>=2);
    const dt=ts.slice(1).map((t,i)=>t-ts[i]).sort((a,b)=>a-b);
    const duration=ts.at(-1)-ts[0],round=n=>+n.toFixed(2);
    const fps=round(dt.length*1000/duration);
    const sample={width,height,mode:log.mode,atlasMs:Math.round(log.atlas),bytes:log.bytes,
      phasesMs:log.phases.map(([k,t])=>[k,Math.round(t)]),exitMs:Math.round(log.exit),
      durationMs:round(duration),frames:ts.length,[mobile?'refreshHz':'drawFps']:fps,
      p95Ms:round(dt[Math.ceil(dt.length*.95)-1]),maxMs:round(dt.at(-1)),over25:dt.filter(t=>t>25).length};
    console.log(JSON.stringify(sample));
    if(!mobile)assert.ok(duration>=1900&&duration<2130);
    return fps;
  }finally{await ctx.close()}
}
(async()=>{
  const browser=await chromium.launch({channel:'chrome',headless:true,...(process.env.ATLAS_PROXY?{proxy:{server:process.env.ATLAS_PROXY}}:{})});
  try{
    console.log(JSON.stringify({root,chrome:browser.version(),start:new Date()}));
    for(const [width,height] of [[1440,900],[320,640],[390,844]]){
      const readings=[];
      for(let i=0;i<3;i++)readings.push(await trial(browser,width,height));
      const median=[...readings].sort((a,b)=>a-b)[1];
      console.log(JSON.stringify({width,readings,median,unit:width===1440?'draw fps':'static rAF Hz'}));
    }
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
