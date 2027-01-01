// 20A 的附加检查。先用任务 18 原脚本测首次绘制和交互，再单独进行截图与动效观测。
'use strict';
const {chromium}=require('playwright');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const {gzipSync}=require('node:zlib');
const {execFileSync}=require('node:child_process');
const root=process.argv[2]||'http://127.0.0.1:20180/lung-immune-atlas/';
const out=process.argv[3]||'tmp/task20a_acceptance';
const base='e59e0381ab3c92517987cfea4ebdd3df36002aba';
const docs=path.resolve(__dirname,'../docs');
const expectedQ=JSON.parse(fs.readFileSync(path.join(docs,'data/effects.json'),'utf8')).map(d=>d.q.toFixed(5));
const views=[
  ['atlas','.legend.type','单细胞图谱',['96,699','26','16']],
  ['compare','.effectRow.chosen','配对组成变化',['10 对','77,858','7 / 16']],
  ['gene/FOXP3','.genes canvas[data-drawn]','基因查询',['29,634','2,004','26']],
  ['gene/ACTB','.fullstats','基因查询',['29,634','2,004','26']],
  ['space','.spatial canvas[data-drawn]','空间权重图',['3,858','16','142']]
];

function budget(){
  // 按 Git 中的 LF 文件分别做 gzip，避免本地换行符、HTTP 协商算法影响前后对照。
  let old=0,now=0;
  for(const file of ['style.css','app.js']){
    const read=rev=>execFileSync('git',['show',rev+':docs/'+file],{cwd:__dirname});
    const size=bytes=>gzipSync(bytes,{level:9}).length;
    const before=size(read(base)),after=size(fs.readFileSync(path.join(docs,file),'utf8').replace(/\r\n/g,'\n'));
    old+=before;now+=after;
    console.log(JSON.stringify({file,before,after,added:after-before}));
  }
  console.log(JSON.stringify({gzipBefore:old,gzipAfter:now,added:now-old}));
  assert(now-old<150000);
}

async function visit(browser,width,mode,fn){
  const mobile=width<800,height=mobile?(width===320?640:844):900;
  const ctx=await browser.newContext({viewport:{width,height},deviceScaleFactor:mobile?2:1,
    isMobile:mobile,hasTouch:mobile,locale:'zh-CN',reducedMotion:mode==='reduce'?'reduce':'no-preference'});
  try{
    const p=await ctx.newPage(),errors=[];
    p.setDefaultTimeout(24000);
    p.on('pageerror',e=>errors.push(e.message));
    p.on('response',r=>{if(r.status()>=400)errors.push([r.status(),r.url()])});
    // 记录实际出现的数字、宽度、动效和 q 值。该观察器只在测试上下文中运行。
    await p.addInitScript(mode=>{
      const log=window.check20={counts:[],beam:0,qChanged:false,transitions:0,finished:0,skipped:0};
      if(mode==='legacy')Object.defineProperty(document,'startViewTransition',{value:undefined});
      if(document.startViewTransition){
        const original=document.startViewTransition.bind(document);
        document.startViewTransition=fn=>{
          log.transitions++;
          const t=original(fn);
          t.ready.then(()=>log.finished++,()=>log.skipped++);
          return t;
        };
      }
      document.addEventListener('animationstart',e=>{if(e.animationName==='orbit')log.beam++});
      new MutationObserver(changes=>{
        for(const change of changes){
          const el=change.target;
          if(change.attributeName==='data-value'&&el.isConnected){
            const item=el.parentElement;
            log.counts.push([item.previousElementSibling.textContent,el.dataset.value,item.getBoundingClientRect().width]);
          }
          if((el.nodeType===1?el:el.parentElement)?.closest('.qval'))log.qChanged=true;
        }
      }).observe(document,{subtree:true,childList:true,characterData:true,attributes:true,attributeFilter:['data-value']});
    },mode);
    await fn(p);
    assert.deepEqual(errors,[]);
  }finally{await ctx.close()}
}
async function open(p,view){
  const [key,selector,title,metrics]=view;
  const r=await p.goto(root+'#'+key,{waitUntil:'domcontentloaded',timeout:45000});
  assert.equal(r.status(),200);
  await p.waitForSelector(selector);
  if(key==='atlas')await p.waitForSelector('canvas[data-drawn]');
  assert.equal(await p.title(),title+' · 肺腺癌图谱');
  assert.equal(await p.locator('nav [aria-current]').getAttribute('data-page'),key.split('/')[0]);
  assert.deepEqual(await p.locator('#metrics dd').allTextContents(),metrics);
  assert.equal(await p.locator('meta[name=author]').getAttribute('content'),'pub.kk');
  assert.match(await p.locator('footer').innerText(),/pub\.kk/);
  if(key==='gene/FOXP3')assert.match(await p.locator('.bars [href="#atlas/c9"]').innerText(),/25\.52%/);
  if(key==='gene/ACTB')assert.equal(await p.locator('.fullstats .bars a').count(),26);
  if(key==='compare')assert.deepEqual(await p.locator('.qval').allTextContents(),expectedQ);
  if(key==='space')assert.equal(await p.locator('select').inputValue(),'4');
}
async function bounds(p,width){
  const issues=await p.evaluate(width=>{
    const bad=[];
    if(innerWidth!==width||document.documentElement.scrollWidth!==width)bad.push('document');
    for(const e of document.querySelectorAll('.mast,nav,#metrics,#metrics div,dd,dt,.layout,.card,.toolbar,.query,.bars a,.effectRow,.markers')){
      const r=e.getBoundingClientRect();
      if(r.left<-.5||r.right>width+.5||e.scrollWidth>e.clientWidth+1)bad.push([e.tagName,e.className,e.scrollWidth,e.clientWidth]);
    }
    return bad;
  },width);
  assert.deepEqual(issues,[],p.url()+' '+JSON.stringify(issues));
}
async function mobileShots(browser){
  for(const width of [320,390]){
    for(const view of views)await visit(browser,width,'touch',async p=>{
      await open(p,view);await bounds(p,width);
      const name=view[0].replace('/','-')+'-'+width;
      await p.screenshot({path:path.join(out,name+'.png'),fullPage:true});
      await p.screenshot({path:path.join(out,name+'-viewport.png')});
      const log=await p.evaluate(()=>window.check20);
      assert.equal(log.counts.length+log.beam+log.transitions,0);
      assert.equal(log.qChanged,false);
      console.log(JSON.stringify({direct:view[0],width,shot:name,code:200}));
    });
  }
}
async function desktop(browser){
  for(const mode of ['desktop','reduce','legacy'])await visit(browser,1440,mode,async p=>{
    await open(p,views[0]);
    const enabled=mode!=='reduce',native=mode==='desktop';
    if(enabled){
      await p.waitForFunction(()=>window.check20.beam&&window.check20.counts.length>=6&&!document.querySelector('.rolling'));
      const counts=await p.evaluate(()=>window.check20.counts);
      for(const [label,end] of [['细胞',96699],['细胞簇',26],['细胞大类',16]]){
        const rows=counts.filter(r=>r[0]===label);
        assert(rows.some(r=>{const n=Number(r[1].replaceAll(',',''));return n>0&&n<end}),label+' 无中间帧');
        assert.equal(new Set(rows.map(r=>r[2])).size,1,label+' 数字宽度变化');
      }
    }
    await p.locator('.panel').hover({position:{x:7,y:25}});
    if(enabled){
      await p.waitForSelector('.panel.lit');
      assert.match(await p.locator('.panel').evaluate(el=>getComputedStyle(el,'::after').backgroundImage),/radial-gradient/);
    }
    if(native)await p.screenshot({path:path.join(out,'atlas-1440.png'),fullPage:true});
    await p.locator('.repo').hover({position:{x:8,y:10}});
    if(enabled)await p.waitForFunction(()=>parseFloat(getComputedStyle(document.querySelector('.repo')).translate)<-1);
    else assert.equal(await p.locator('.repo').evaluate(el=>getComputedStyle(el).translate),'none');
    await p.mouse.move(1,1);
    await p.waitForFunction(()=>!document.querySelector('.lit')&&!document.querySelector('.repo').style.getPropertyValue('--pull-x'));
    for(const i of [1,2,4,0]){
      const [key,selector]=views[i];
      await p.locator('nav [data-page="'+key.split('/')[0]+'"]').click();
      await p.waitForSelector(selector);
      await p.waitForFunction(()=>!document.querySelector('canvas:not([data-drawn])'));
      if(i===1){
        await p.locator('a[href="#compare/3"]').click();
        await p.waitForSelector('.detail h2:text-is("Treg")');
        assert.deepEqual(await p.locator('.qval').allTextContents(),expectedQ);
      }
      if(i===2&&enabled){
        await p.locator('#query button').hover({position:{x:8,y:8}});
        await p.waitForFunction(()=>parseFloat(getComputedStyle(document.querySelector('#query button')).translate)<-1);
      }
      await bounds(p,1440);
    }
    const {counts,...report}=await p.evaluate(()=>window.check20);
    assert.equal(report.transitions,native?4:0);
    assert.equal(report.finished,native?4:0);
    assert.equal(report.qChanged,false);
    if(!enabled)assert.equal(counts.length+report.beam,0);
    if(native){
      await p.emulateMedia({reducedMotion:'reduce'});
      await p.waitForFunction(()=>!document.querySelector('.pulse,.rolling,.lit'));
      await p.locator('nav [data-page="space"]').click();
      await p.waitForSelector('.spatial canvas[data-drawn]');
      assert.equal(await p.evaluate(()=>window.check20.transitions),4);
      await p.goBack();
      await p.waitForSelector('.legend.type');
    }
    console.log(JSON.stringify({mode,...report,countSamples:counts.length}));
  });
}

(async()=>{
  budget();fs.mkdirSync(out,{recursive:true});
  const browser=await chromium.launch({channel:'chrome',headless:true,...(process.env.ATLAS_PROXY?{proxy:{server:process.env.ATLAS_PROXY}}:{})});
  try{
    console.log(root,browser.version());
    await desktop(browser);
    await mobileShots(browser);
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
