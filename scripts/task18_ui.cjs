// 任务 18。用 Chrome 逐个检查本地预览或 Pages，每次首屏测试都使用全新的浏览器上下文。
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const root = process.argv[2] || 'http://127.0.0.1:18187/lung-immune-atlas/';
const profiles = [[1440, 900], [320, 640], [390, 844]];
const rounds = 3;

async function checkLayout(page, width) {
  const issues = await page.evaluate(expected => {
    const bad = [];
    const doc = document.documentElement;
    if (innerWidth !== expected || doc.scrollWidth > expected) bad.push(['页面', innerWidth, doc.scrollWidth]);
    const box = e => e.getBoundingClientRect();
    const bounds = box(document.querySelector('main'));
    for (const e of document.querySelectorAll('header .mast, nav, #metrics, #metrics *, .toolbar, .effectRow, .bars a, .presets, .markers, .query')) {
      const r = box(e);
      if (e.scrollWidth > e.clientWidth + 1 || r.left < bounds.left - 1 || r.right > bounds.right + 1)
        bad.push([e.id || e.className || e.tagName, e.scrollWidth, e.clientWidth, r.left, r.right]);
      if (e.matches('dd') && r.height > 1.5 * parseFloat(getComputedStyle(e).lineHeight)) bad.push(['数字折行', e.innerText]);
    }
    return bad;
  }, width);
  assert.deepEqual(issues, [], page.url() + ' ' + width + 'px ' + JSON.stringify(issues));
}

async function interact(page, width) {
  const mobile = width < 800;
  const at = s => page.locator(s);
  const press = s => mobile ? at(s).tap() : at(s).click();
  const wait = s => at(s).first().waitFor({state:'visible'});
  const drawn = 'canvas[data-drawn="true"]';
  const layout = async () => {
    await checkLayout(page, width);
    if (mobile) {
      // 复现系统较大字号，数值与单位仍需同排显示。
      const style = await page.addStyleTag({content:'#metrics dd{font-size:22px} #metrics dt{font-size:15px}'});
      await checkLayout(page, width);
      await style.evaluate(e => e.remove());
    }
  };
  // 从实际渲染的图里取一个数据点，核实点击、触控及缩放会产生可见变化。
  async function image() {
    return at(drawn).evaluate(async el => {
      await new Promise(done => requestAnimationFrame(() => requestAnimationFrame(done)));
      const {width:w, height:h} = el;
      const data = el.getContext('2d').getImageData(0,0,w,h).data;
      let ink = 0, point;
      for (let y=0; y<h; y+=2) for (let x=0; x<w; x+=2) {
        const k=4*(y*w+x);
        if (data[k+1]-data[k] > 40) {
          ink++;
          if (!point && x>w*.25 && x<w*.75 && y>h*.25 && y<h*.75)
            point={x:x*el.clientWidth/w, y:y*el.clientHeight/h};
        }
      }
      return {ink, point};
    });
  }
  await layout();
  await press('#about');
  await wait('dialog[open]');
  assert.match(await at('#timing').innerText(), /首屏 UMAP/);
  await press('#close');
  const base=await image();
  assert(base.ink>100 && base.point);
  await press('[data-act=plus]');
  assert.notEqual((await image()).ink,base.ink);
  await press('[data-act=reset]');
  assert.equal((await image()).ink,base.ink);
  if (mobile) await at(drawn).tap({position:base.point});
  else await at(drawn).click({position:base.point});
  await wait('#return');
  assert.equal(await at('.markers a').count(),8);
  await press('#return');
  await press('.segment button:nth-child(3)');
  assert.deepEqual(await at('.origin .count').allTextContents(), ['41,988','54,711']);
  await press('.legend button:first-child');
  await press('.clear');
  await press('.segment button:nth-child(2)');
  assert.equal(await at('.legend button').count(),26);
  await press('.legend button:nth-child(10)');
  await layout();
  assert.equal(await at('.markers a:first-child').getAttribute('href'),'#gene/FOXP3');
  await press('.markers a:first-child');
  await wait('.genes '+drawn);
  assert.match(await at('.bars a[href="#atlas/c9"]').innerText(), /25\.52%/);
  await layout();
  for (const gene of ['NKG7','CD79A','EPCAM','FOXP3']) {
    await press('.presets a[href="#gene/'+gene+'"]');
    await wait('.geneTitle h2:text-is("'+gene+'")');
    await wait('.genes '+drawn);
    assert.equal(await at('.bars a').count(),26);
    assert((await image()).ink>0);
  }
  await at('#symbol').fill('actb');
  await wait('#matches a[href="#gene/ACTB"]');
  await at('#symbol').press('Enter');
  await wait('.fullstats');
  assert.equal(await at('canvas').count(),0);
  assert.equal(await at('.fullstats .bars a').count(),26);
  assert.equal(await at('.badge').innerText(),'仅簇级统计');
  await layout();
  await press('.bars a[href="#atlas/c9"]');
  await wait('.markers');
  assert.match(await at('.inside h2').innerText(),/Treg/);
  await press('nav [data-page=compare]');
  await wait('.comparison');
  assert.equal(await at('a.effectRow').count(),7);
  await layout();
  await press('a[href="#compare/3"]');
  await wait('.detail h2:text-is("Treg")');
  assert.match(await at('.effectBig').innerText(),/\+3\.58/);
  await press('.detail .link');
  await wait('.legend.type [aria-pressed=true]');
  assert.equal(await at('.legend [aria-pressed=true] .lname').innerText(),'Treg');
  await press('nav [data-page=space]');
  await wait('.spatial '+drawn);
  await layout();
  assert.equal(await at('.pick option').count(),16);
  assert.deepEqual(await at('.summary strong').allTextContents(),['142','100']);
  assert((await image()).ink>100);
  await press('.switch');
  assert.equal(await at('#tlsKey').isVisible(),false);
  await at('select').selectOption('3');
  await wait('.explore h3:has-text("Treg")');
  await wait('.spatial '+drawn);
  await press('nav [data-page=atlas]');
  await wait('.legend.type');
  await wait(drawn);
  if (!mobile) {
    const pending=page.waitForEvent('download');
    await press('[data-act=save]');
    const download=await pending;
    assert.equal(download.suggestedFilename(),'LUAD-atlas.png');
    assert.equal(await download.failure(),null);
  }
}

async function main() {
  const browser=await chromium.launch({
    channel:'chrome', headless:true,
    ...(process.env.ATLAS_PROXY ? {proxy:{server:process.env.ATLAS_PROXY}} : {})
  });
  try {
    console.log(root, 'Chrome', browser.version());
    for (const [width,height] of profiles) {
      const mobile=width<800, times=[];
      for (let i=0;i<rounds;i++) {
        const ctx=await browser.newContext({viewport:{width,height},locale:'zh-CN',
          isMobile:mobile,hasTouch:mobile,deviceScaleFactor:mobile?2:1});
        try {
          const page=await ctx.newPage(), errors=[];
          page.setDefaultTimeout(20000);
          page.on('pageerror',e=>errors.push(e.message));
          page.on('response',r=>{if(r.status()>=400)errors.push([r.status(),r.url()])});
          const response=await page.goto(root,{waitUntil:'domcontentloaded',timeout:45000});
          assert.equal(response.status(),200);
          await page.waitForSelector('canvas[data-drawn=true]');
          await page.waitForFunction(()=>!document.querySelector('#timing').hidden);
          const first=await page.evaluate(()=>{
            const data=performance.getEntriesByType('resource').filter(r=>r.name.includes('/data/'));
            return {
              ms:Math.round(performance.getEntriesByName('atlas-atlas-drawn')[0].startTime),
              files:data.map(r=>r.name.split('/').pop()).sort(),
              bytes:data.reduce((n,r)=>n+r.decodedBodySize,0)
            };
          });
          assert.deepEqual(first.files,['atlas.json','cells.bin']);
          assert.equal(first.bytes,487429);
          times.push(first.ms);
          if (i===rounds-1) await interact(page,width);
          assert.deepEqual(errors,[]);
        } finally { await ctx.close() }
      }
      console.log(JSON.stringify({width,height,ms:times,medianMs:[...times].sort((a,b)=>a-b)[1],views:4}));
    }
  } finally {await browser.close()}
}
main().catch(e=>{console.error(e);process.exitCode=1});
