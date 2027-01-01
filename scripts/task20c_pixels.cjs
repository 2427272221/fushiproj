// 20C 对照 20A。两个参数分别为旧版与候选版 docs 的本地服务根地址。
'use strict';
const {chromium}=require('playwright');
const {readFileSync}=require('node:fs');
const {execFileSync}=require('node:child_process');
const {gzipSync}=require('node:zlib');
const assert=require('node:assert/strict');
const base='05030ecbdc7afb1b6be42d119a68e62f9b52e657';
const versions=['before','lung-immune-atlas'];
const roots=[process.argv[2]||'http://127.0.0.1:20183/before/',process.argv[3]||'http://127.0.0.1:20183/lung-immune-atlas/'];
const url=v=>roots[versions.indexOf(v)].replace(/\/?$/,'/');
async function compareSources(){
  const totals=[0,0];
  for(const [i,v] of versions.entries()){
    for(const file of ['index.html','app.js','style.css','data/atlas.json','data/cells.bin']){
      const expected=i?readFileSync('docs/'+file):execFileSync('git',['show',base+':docs/'+file]);
      const actual=Buffer.from(await (await fetch(url(v)+file)).arrayBuffer());
      const lf=b=>file.endsWith('.bin')?b:Buffer.from(b.toString().replace(/\r\n/g,'\n'));
      assert.ok(lf(actual).equals(lf(expected)),v+'/'+file);
      if(['app.js','style.css'].includes(file))totals[i]+=gzipSync(lf(actual),{level:9}).length;
    }
  }
  console.log(JSON.stringify({base,totals,added:totals[1]-totals[0]}));
}
async function capture(b,v,width,height){
  const mobile=width<800,ctx=await b.newContext({viewport:{width,height},locale:'zh-CN',
    isMobile:mobile,hasTouch:mobile,deviceScaleFactor:mobile?2:1});
  try{
    const page=await ctx.newPage(),errors=[],states={};
    page.on('pageerror',e=>errors.push(e.message));
    page.on('response',r=>{if(r.status()>=400)errors.push([r.status(),r.url()])});
    // 两版都直达图谱，避免片头计时干扰稳定画布的比较。
    await page.goto(url(v)+'#atlas');
    await page.waitForSelector('canvas[data-drawn=true]');
    states.data=await page.evaluate(async()=>{
      const hash=async buf=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',buf)),x=>x.toString(16).padStart(2,'0')).join('');
      const data=await Promise.all(['x','y','cluster','origin','type'].map(k=>hash(cells[k])));
      return [...data,await hash(new TextEncoder().encode(JSON.stringify([anchors('type'),anchors('cluster')])))];
    });
    async function get(name,action){
      if(action)await page.locator(action).first().click();
      states[name]=await page.evaluate(async()=>{
        // 切换高亮会改变画布高度，等 ResizeObserver 重设尺寸后再等实际重绘完成。
        let stable=0;
        for(let i=0;i<30&&stable<3;i++){
          await new Promise(ok=>requestAnimationFrame(ok));
          stable=!graph.frame&&graph.el.clientWidth===graph.w&&graph.el.clientHeight===graph.h?stable+1:0;
        }
        if(stable!==3)throw Error('画布尺寸或重绘尚未稳定');
        const el=document.querySelector('canvas'),w=el.width,h=el.height;
        const bytes=el.getContext('2d').getImageData(0,0,w,h).data;
        if(bytes[3]!==255||!bytes.some((v,i)=>i%4===0&&v<200))throw Error('空白画布');
        const hash=await crypto.subtle.digest('SHA-256',bytes);
        return [w,h,Array.from(new Uint8Array(hash),x=>x.toString(16).padStart(2,'0')).join('')];
      });
    }
    await get('atlas');
    await get('zoom','[data-act=plus]');
    await get('reset','[data-act=reset]');
    assert.deepEqual(states.atlas,states.reset);
    await get('highlight','.legend button:first-child');
    await get('origin','.segment button:nth-child(3)');
    await get('clusters','.segment button:nth-child(2)');
    await get('cluster9','.legend button:nth-child(10)');
    await page.locator('.markers a:first-child').click();
    await page.waitForSelector('.genes canvas[data-drawn=true]');
    await get('FOXP3');
    await page.locator('nav [data-page=space]').click();
    await page.waitForSelector('.spatial canvas[data-drawn=true]');
    await get('space');
    assert.deepEqual(errors,[]);
    console.log(JSON.stringify({v,width,states}));
    return states;
  }finally{await ctx.close()}
}
(async()=>{
  await compareSources();
  const b=await chromium.launch({channel:'chrome',headless:true});
  try{
    for(const [w,h] of [[1440,900],[320,640],[390,844]]){

      const old=await capture(b,versions[0],w,h);
      const now=await capture(b,versions[1],w,h);
      assert.deepEqual(now,old);
      console.log(JSON.stringify({width:w,identical:true,states:Object.keys(old).length-1}));
    }
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
