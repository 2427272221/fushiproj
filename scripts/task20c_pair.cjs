// 20C 与 20A 首绘对照。两版使用同一地址，串行导航，每次都新建独立上下文。
'use strict';
const {chromium}=require('playwright');
const assert=require('node:assert/strict');
const {execFileSync}=require('node:child_process');
const {readFileSync}=require('node:fs');
const {createServer}=require('node:http');
const {join}=require('node:path');
const {once}=require('node:events');

const base='05030ecbdc7afb1b6be42d119a68e62f9b52e657';
const profiles=[[1440,900],[320,640],[390,844]];
const rounds=5;
const types={
  'index.html':'text/html; charset=utf-8','app.js':'text/javascript; charset=utf-8',
  'style.css':'text/css; charset=utf-8','icon.svg':'image/svg+xml',
  'data/atlas.json':'application/json','data/cells.bin':'application/octet-stream'
};
const files={before:new Map(),after:new Map()};
// 使用 Git 中的 LF 字节和本地待发文件的 LF 字节，排除换行、跨文件系统和磁盘缓存差异。
for(const file of Object.keys(types)){
  const before=execFileSync('git',['show',base+':docs/'+file],{cwd:__dirname});
  let after=readFileSync(join(__dirname,'../docs',file));
  if(!file.endsWith('.bin'))after=Buffer.from(after.toString().replace(/\r\n/g,'\n'));
  if(file.startsWith('data/')||file==='icon.svg')assert(before.equals(after),file);
  files.before.set(file,before);
  files.after.set(file,after);
}
let version;
const server=createServer((req,res)=>{
  const name=req.url.split('?')[0].replace(/^\/lung-immune-atlas\//,'')||'index.html';
  const body=files[version]?.get(name);
  if(!body){res.writeHead(404);res.end();return}
  res.writeHead(200,{'Content-Type':types[name],'Content-Length':body.length,'Cache-Control':'no-store'});
  res.end(body);
});

async function measure(browser,url,width,height){
  const mobile=width<800;
  const ctx=await browser.newContext({viewport:{width,height},locale:'zh-CN',
    isMobile:mobile,hasTouch:mobile,deviceScaleFactor:mobile?2:1});
  try{
    const page=await ctx.newPage(),errors=[];
    page.setDefaultTimeout(20000);
    page.on('pageerror',e=>errors.push(e.message));
    page.on('response',r=>{if(r.status()>=400)errors.push([r.status(),r.url()])});
    const res=await page.goto(url,{waitUntil:'domcontentloaded',timeout:45000});
    assert.equal(res.status(),200);
    await page.waitForSelector('canvas[data-drawn=true]');
    await page.waitForFunction(()=>!document.querySelector('#timing').hidden);
    const sample=await page.evaluate(()=>{
      const data=performance.getEntriesByType('resource').filter(r=>r.name.includes('/data/'));
      return {
        ms:Math.round(performance.getEntriesByName('atlas-atlas-drawn')[0].startTime),
        files:data.map(r=>r.name.split('/').pop()).sort(),
        bytes:data.reduce((n,r)=>n+r.decodedBodySize,0),
        script:document.querySelector('script[src]').getAttribute('src')
      };
    });
    assert.equal(sample.script,version==='before'?'app.js?v=20a':'app.js?v=20c');
    assert.deepEqual(sample.files,['atlas.json','cells.bin']);
    assert.equal(sample.bytes,487429);
    assert.deepEqual(errors,[]);
    return sample.ms;
  }finally{await ctx.close()}
}

async function run(){
  const browser=await chromium.launch({channel:'chrome',headless:true});
  try{
    server.listen(0,'127.0.0.1');
    await once(server,'listening');
    const url='http://127.0.0.1:'+server.address().port+'/lung-immune-atlas/';
    console.log(JSON.stringify({start:new Date(),base,chrome:browser.version(),url,rounds}));
    const results=[];
    let pair=0;
    for(const [width,height] of profiles){
      const ms={before:[],after:[]};
      for(let i=0;i<rounds;i++){
        // 每一对交换先后次序，避免把时段变化全部算给某一版。
        const order=pair++%2?['after','before']:['before','after'];
        for(version of order){
          const value=await measure(browser,url,width,height);
          ms[version].push(value);
          console.log(JSON.stringify({width,round:i+1,version,ms:value}));
        }
      }
      const median=values=>[...values].sort((a,b)=>a-b)[Math.floor(values.length/2)];
      const before=median(ms.before),after=median(ms.after);
      const row={width,height,ms,medianMs:{before,after},deltaMs:after-before,pass:after<=before};
      console.log(JSON.stringify(row));
      results.push(row);
    }
    const pass=results.every(row=>row.pass);
    console.log(JSON.stringify({end:new Date(),pass}));
    if(!pass)process.exitCode=2;
  }finally{server.close();await browser.close()}
}
run().catch(e=>{console.error(e);process.exitCode=1});
