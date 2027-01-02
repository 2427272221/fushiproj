// 共享的纯函数。上传表格只存在于本页内存，不使用网络、持久化或用户列名生成 HTML。
export const limit=5_000_000;
export function parseTable(text,genes){
  const names=new Map(genes.map((g,i)=>[g.toUpperCase(),i]));
  const seen=new Set(),use=[];
  let n,rows,totals;
  function line(s,index){
    const fields=[];
    let quoted=false,closed=false,field='';
    for(let i=0;i<=s.length;i++){
      const ch=i===s.length?',':s[i];
      if(quoted){
        if(ch==='"'){
          if(s[i+1]==='"'){field+='"';i++}
          else{quoted=false;closed=true}
        }else field+=ch;
      }else if(ch===','){
        fields.push(field.trim());field='';closed=false;
        if(fields.length>2001)throw Error('超过 2,000 个细胞，请拆分 CSV 后再试。');
      }else if(!field&&!closed&&ch==='"')quoted=true;
      else if(ch==='"'||(closed&&ch.trim()))throw Error('第 '+index+' 行引号格式错误。');
      else if(!closed)field+=ch;
    }
    if(quoted)throw Error('第 '+index+' 行引号未闭合，请勿在单元格内换行。');
    if(index===1){
      n=fields.length-1;
      if(!n)throw Error('请使用逗号分隔的基因 × 细胞 CSV，首行是细胞名。');
      if(fields.slice(1).some(s=>!s)||new Set(fields.slice(1)).size!==n)throw Error('首行细胞名有空值或重复。');
      rows=Array.from({length:n},()=>[]);
      totals=new Float64Array(n);
      return;
    }
    if(fields.length!==n+1)throw Error('第 '+index+' 行列数与表头不一致。');
    const gene=fields[0].toUpperCase();
    if(!gene||seen.has(gene))throw Error('第 '+index+' 行基因名为空或重复，请合并重复基因。');
    seen.add(gene);
    const k=names.get(gene);
    if(k!==undefined)use.push(k);
    for(let j=0;j<n;j++){
      const raw=fields[j+1],x=Number(raw);
      if(!raw)throw Error('第 '+index+' 行第 '+(j+2)+' 列有空值，请核实表达量。');
      if(!/^(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(raw)||!Number.isFinite(x)||x<0||!Number.isFinite(totals[j]+x))throw Error('第 '+index+' 行含非法数值，请提供非负且有限的原始表达量。');
      totals[j]+=x;
      if(x&&k!==undefined)rows[j].push(k,x);
    }
  }
  text=text.replace(/^\uFEFF/,'').trimEnd();
  if(!text)throw Error('CSV 为空。');
  let start=0,index=0;
  for(let i=0;i<=text.length;i++){
    if(i!==text.length&&text[i]!=='\n'&&text[i]!=='\r')continue;
    line(text.slice(start,i),++index);
    if(text[i]==='\r'&&text[i+1]==='\n')i++;
    start=i+1;
  }
  if(use.length<5)throw Error('基因名不匹配。仅命中 '+use.length+' 个标记，至少需要 5 个。请使用人类基因符号，基因按行排列。');
  const empty=totals.findIndex(x=>!x);
  if(empty>=0)throw Error('第 '+(empty+2)+' 列总表达量为零。');
  if(!rows.some(r=>r.length))throw Error('匹配的标记基因表达量全部为零。');
  return {rows:rows.map((r,i)=>[totals[i],...r]),use,all:seen.size};
}

// 在实际提供的标记交集上求余弦相似度，缺失基因不作为零表达处理。
export function classify(ref,clusters,rows,use=ref.genes.map((_,i)=>i)){
  const norm=ref.centers.map(c=>Math.sqrt(use.reduce((s,k)=>s+c[k]**2,0)));
  const types=clusters.map(c=>c.type<0?16:c.type);
  return rows.map(row=>{
    const sim=new Float64Array(42);
    let ss=0;
    for(let i=1;i<row.length;i+=2){
      const k=row[i],v=Math.log1p(row[i+1]/row[0]*1e4);
      ss+=v*v;
      for(let j=0;j<42;j++)sim[j]+=ref.centers[j][k]*v;
    }
    if(!ss)return {cluster:-1,type:17,confidence:0};
    const scores=Array(17).fill(0);
    let best=-1,cluster=-1;
    for(let j=0;j<42;j++)sim[j]=norm[j]?sim[j]/(norm[j]*Math.sqrt(ss)):0;
    for(let j=0;j<26;j++){
      const k=types[j];
      const s=k===16?sim[j]:.8*sim[j]+.2*sim[26+k];
      scores[k]=Math.max(scores[k],s);
      if(s>best){best=s;cluster=j}
    }
    const type=types[cluster];
    const runner=Math.max(...scores.filter((_,i)=>i!==type));
    if(best-runner<=1e-10)return {cluster:-1,type:17,confidence:0};
    return {cluster,type,confidence:Math.max(0,Math.min(1,(best-runner)/best))};
  });
}
