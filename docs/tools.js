// 专用数据只在进入章节时读取。兼容静态服务器已解开传输压缩的情况。
let styled;
export function styles(){
  return styled??=new Promise((resolve,reject)=>{
    const link=document.createElement('link');
    link.rel='stylesheet';
    link.href=new URL('tools.css?v=43',import.meta.url);
    link.onload=resolve;
    link.onerror=()=>{link.remove();styled=null;reject(Error('图版样式加载失败'))};
    document.head.append(link);
  });
}
export async function packed(name){
  const res=await fetch(new URL(name+'.json.gz?v=43',import.meta.url));
  if(!res.ok)throw Error('数据读取失败');
  const b=new Uint8Array(await res.arrayBuffer());
  if(b[0]===31&&b[1]===139){
    const stream=new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'));
    return new Response(stream).json();
  }
  return JSON.parse(new TextDecoder().decode(b));
}
export const pp=(x,n=2)=>(x>0?'+':'')+x.toFixed(n).replace('-','−');
export const percent=(n,total)=>(100*n/total).toFixed(1)+'%';
