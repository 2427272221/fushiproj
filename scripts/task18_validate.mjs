// 任务 18。用独立的读取器检查公开目录、全部稀疏分片和量化误差，无需私有分析数据。
import assert from 'node:assert/strict';
import {readFileSync, readdirSync, statSync} from 'node:fs';
import {fileURLToPath} from 'node:url';
import {join, relative} from 'node:path';

const root = fileURLToPath(new URL('../docs/', import.meta.url));
const paths = new Set();
function read(path) {
  paths.add('data/' + path);
  return readFileSync(join(root, 'data', path));
}
function json(path) { return JSON.parse(read(path)); }
const a = json('atlas.json'), g = json('genes.json'), effects = json('effects.json');
assert.equal(a.n, 96699);
assert.equal(a.types.length, 16);
assert.equal(a.clusters.length, 26);
assert.equal(a.clusters.slice(23).reduce((s,c)=>s+c.n,0), 104);
assert.equal(g.symbols.length, 29634);
assert.equal(new Set(g.symbols.map(s=>s.toUpperCase())).size, 29634);
assert.equal(g.hvg, 2000);
assert.equal(g.single, 2004);
assert.deepEqual(g.symbols.slice(g.hvg,g.single), ['FOXP3','CTLA4','CD3D','CD8A']);
assert.deepEqual(g.added,g.symbols.slice(g.hvg,g.single));
assert.deepEqual(g.reused,['IL2RA','MS4A1','MARCO','SFTPC']);
assert.deepEqual(g.presets,['FOXP3','NKG7','CD79A','EPCAM']);
for(const s of g.presets.concat(g.reused)) assert(g.symbols.slice(0,g.single).includes(s));
for(const c of a.clusters) {
  assert.deepEqual(Object.keys(c).sort(),['label','markers','n','type']);
  assert.equal(c.markers.length,8);
  assert(c.markers.every(s=>g.symbols.includes(s)));
}
const cells = read('cells.bin');
assert.equal(cells.length,5*a.n);
const labels = cells.subarray(4*a.n), sizes = Array(26).fill(0);
let tumor=0;
for(const b of labels){
  assert(b < 64 && (b&31)<26);
  sizes[b&31]++;
  tumor+=b>>5;
}
assert.equal(tumor,54711);
assert.equal(tumor,a.tumor);
assert.deepEqual(sizes,a.clusters.map(c=>c.n));
assert.equal(effects.length,7);
assert.deepEqual(effects.map(d=>d.type),[9,4,3,6,5,2,11]);
for(const r of effects){
  assert.deepEqual(Object.keys(r).sort(),['ci','clr','delta','down','normal','q','tumor','type','up']);
  assert(r.q>0 && r.q<.05 && r.up+r.down===10 && r.delta*r.clr>0);
  for (const f of [r.normal,r.tumor]) assert(f.length===3 && f[0]<=f[1] && f[1]<=f[2]);
  assert(r.ci.length===2 && r.ci[0]<=r.delta && r.delta<=r.ci[1]);
}
const sp = read('spots.bin'), n = 3858;
assert.equal(sp.length,n*69);
let tls=0;
const coords = new Set();
for(let j=0;j<n;j++){
  coords.add(sp.readUInt16LE(j*2)+','+sp.readUInt16LE((n+j)*2));
  let total=0;
  for(let t=0;t<16;t++){
    const w=sp.readFloatLE(4*(n+t*n+j));
    assert(w>0 && w<1);
    total+=w;
  }
  assert(Math.abs(total-1)<1e-6);
  const v=sp[n*68+j];
  assert(v<2);
  tls+=v;
}
assert.equal(coords.size,n);
assert.equal(tls,142);
let detected=0, nonzero=0, maxError=0, maxFile=0, stats, rows;
for(let i=0;i<g.symbols.length;i++){
  if(i%g.block===0){
    stats=read('stats/'+Math.floor(i/g.block)+'.bin');
    rows=Math.min(g.block,g.symbols.length-i);
    assert.equal(stats.length,rows*26*6);
  }
  const counts=Array(26).fill(0), sums=Array(26).fill(0);
  if(i<g.single){
    const b=read('expr/'+Math.floor(i/100)+'/'+i+'.bin');
    maxFile=Math.max(maxFile,b.length);
    const m=b.readUInt32LE(), end=b.length-2*m;
    nonzero+=m;
    let k=0;
    function accept(j){
      assert(j>=0 && j<a.n && k<m);
      const c=labels[j]&31, v=b.readUInt16LE(end+2*k++);
      assert(v>0 && v<40960);
      counts[c]++;
      sums[c]+=v/4096;
    }
    if(b[4]===1){
      assert.equal(end,5+Math.ceil(a.n/8));
      for(let j=0;j<a.n;j++) if(b[5+(j>>3)]&(1<<(j&7))) accept(j);
    }else{
      assert.equal(b[4],0);
      let j=-1, p=5;
      while(p<end){
        let d=0, shift=0, u;
        do {
          assert(p<end && shift<=14);
          u=b[p++]; d+=(u&127)<<shift; shift+=7;
        } while(u&128);
        assert(d>0); j+=d; accept(j);
      }
    }
    assert.equal(k,m);
  }
  for(let c=0;c<26;c++){
    const q=i%g.block*26+c;
    const hits=stats.readUInt16LE(q*2), mu=stats.readFloatLE(rows*52+q*4);
    assert(hits<=sizes[c] && mu>=0 && mu<10 && (hits>0)===(mu>0));
    detected+=hits;
    if(i<g.single){
      assert.equal(counts[c],hits);
      const err=Math.abs(mu-sums[c]/sizes[c]);
      assert(err<=1/8192+1e-6);
      maxError=Math.max(maxError,err);
    }
  }
}
assert.equal(nonzero,13163566);
assert.equal(detected,161362702);
let bytes=0;
function check(dir) {
  for(const item of readdirSync(dir,{withFileTypes:true})){
    const path=join(dir,item.name), name=relative(root,path).replaceAll('\\','/');
    assert(!item.isSymbolicLink());
    if(item.isDirectory()) {check(path);continue;}
    if (name.startsWith('data/')) {
      assert(paths.has(name),name);
      bytes+=statSync(path).size;
    } else {
      assert(['.nojekyll','index.html','style.css','app.js','icon.svg'].includes(name),name);
    }
    if(!name.endsWith('.bin')){
      const text=readFileSync(path,'utf8');
      assert(!/GSM\d{5}|LUNG_[NT]\d|EBUS_\d|BRONCH_\d|[ACGT]{16}-\d|TCGA-\w\w-\w{4}|[\\/](?:Users|home)[\\/]|@.*\.com\b|"(?:sample|patient|barcode|spot_id|cell_id)"\s*:/i.test(text),name);
    }
  }
}
check(root);
console.log({cells:a.n,tumor,normal:a.n-tumor,genes:g.symbols.length,detected,nonzero,maxError,maxFile,
  spots:n,tls,files:paths.size,bytes,initial:cells.length+read('atlas.json').length});
