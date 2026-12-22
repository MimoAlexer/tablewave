// Offline payload and control checks for a locally generated Tablewave viewer.
import assert from "node:assert/strict";
import fs from "node:fs";
import vm from "node:vm";
import {inflateSync} from "node:zlib";

const html=fs.readFileSync(process.argv[2] || "Tablewave-lab.html","utf8");
const json=html.match(/<script id="data" type="application\/json">(.+?)<\/script>/s)[1];
const data=JSON.parse(json), n=data.size, count=data.count;
assert.ok(n>=2 && count>=2);
assert.deepEqual(Object.keys(data.scenes),["ripple","dam","dry"]);
assert(!/<(?:img|script|link)\s[^>]*(?:src|href)="(?:http|\/\/)/.test(html));
const crcTable=Uint32Array.from({length:256},(_,i)=>{
  let c=i;
  for(let j=0;j<8;j++)c=c&1?0xedb88320^(c>>>1):c>>>1;
  return c;
});
function crc32(bytes){
  let c=0xffffffff;
  for(const b of bytes)c=crcTable[(c^b)&255]^(c>>>8);
  return (c^0xffffffff)>>>0;
}
function pixels(image){
  const b=Buffer.from(image,"base64");
  assert.equal(b.subarray(0,8).toString("hex"),"89504e470d0a1a0a");
  let p=8, idat;
  for(const kind of ["IHDR","IDAT","IEND"]){
    const size=b.readUInt32BE(p), end=p+8+size;
    assert.equal(b.toString("ascii",p+4,p+8),kind);
    assert.equal(crc32(b.subarray(p+4,end)),b.readUInt32BE(end));
    if(kind==="IHDR"){
      assert.equal(b.readUInt32BE(p+8),n);
      assert.equal(b.readUInt32BE(p+12),n);
      assert.deepEqual([...b.subarray(p+16,end)],[8,2,0,0,0]);
    }
    if(kind==="IDAT")idat=b.subarray(p+8,end);
    p=end+4;
  }
  assert.equal(p,b.length);
  const rgb=inflateSync(idat);
  assert.equal(rgb.length,(1+3*n)*n);
  for(let j=0;j<n;j++)assert.equal(rgb[j*(1+3*n)],0);
  return rgb;
}
const stops=[[10,21,56],[26,70,113],[20,131,148],[96,203,175],[255,241,165]];
let checks=0;
for(const [key,frames] of Object.entries(data.scenes)){
  assert.equal(frames.length,count);
  const [lo,hi]=key==="ripple"?[37,43]:[0,80];
  for(const [i,f] of frames.entries()){
    assert.equal(f.time,0.8*(i/(count-1)));
    assert(f.min>=0 && f.max>=f.min && f.cfl>=0 && f.cfl<=0.8 && Math.abs(f.drift)<1e-11);
    assert.equal(f.h.length,n);
    const exact=key==="dam"?f.time<=0.5/Math.sqrt(9.81*.08):key==="dry"&&f.time<=0.25/Math.sqrt(9.81*.08);
    assert.equal(Boolean(f.exact),exact);
    if(exact)assert.equal(f.exact.length,n);
    const rgb=pixels(f.image), offset=(n-1-Math.floor(n/2))*(3*n+1)+1;
    for(const [x,h] of f.h.entries()){
      assert(Number.isFinite(h) && h>=0);
      const v=Math.max(0,Math.min(4,4*(h-lo)/(hi-lo))), k=Math.min(3,Math.floor(v));
      for(let j=0;j<3;j++){
        const predicted=stops[k][j]+(v-k)*(stops[k+1][j]-stops[k][j]);
        assert(Math.abs(rgb[offset+3*x+j]-predicted)<0.501);
      }
    }
    checks++;
  }
}
const element=()=>({
  style:{}, events:{}, attrs:{}, textContent:"",
  setAttribute(k,v){this.attrs[k]=String(v)},
  addEventListener(k,fn){this.events[k]=fn},
  getBoundingClientRect(){return {left:0,width:600}},
  fire(k,extra={}){this.events[k]({target:this,...extra})}
});
const ids=Object.fromEntries([...html.matchAll(/\bid="([^"]+)"/g)].map(m=>[m[1],element()]));
ids.data.textContent=json;
const tabs=Object.keys(data.scenes).map(scene=>Object.assign(element(),{dataset:{scene}}));
let now=1000, tick, token=0;
const environment={
  document:{getElementById:k=>ids[k],querySelectorAll:s=>s==="[data-scene]"?tabs:[]},
  performance:{now:()=>now},
  requestAnimationFrame:fn=>{tick=fn;return ++token},
  cancelAnimationFrame:id=>{if(id===token)tick=null}
};
vm.runInNewContext(html.match(/<script>(.+?)<\/script>/s)[1], environment,{timeout:2000});
for(const tab of tabs){
  tab.fire("click");
  assert.equal(tab.attrs["aria-pressed"],"true");
  for(const [i,f] of data.scenes[tab.dataset.scene].entries()){
    ids.time.value=i;
    ids.time.fire("input");
    assert.equal(ids.map.src,"data:image/png;base64,"+f.image);
    assert.equal(ids["ideal-key"].hidden,!f.exact);
    assert.equal(ids.clock.textContent,f.time.toFixed(3)+" s");
    assert(!/NaN|Infinity|undefined/.test(ids.profile.innerHTML));
    assert.equal(ids.profile.innerHTML.includes("stroke-dasharray=\"6 4\""),Boolean(f.exact));
  }
}
ids.play.fire("click");
assert.equal(ids.time.value,0);
now+=1160;tick(now);
const mid=ids.time.value;
ids.play.fire("click");
assert.equal(ids.play.textContent,"Play");
ids.play.fire("click");
tick(now-1);
assert(ids.time.value>=mid);
now+=4100;tick(now);
assert.equal(ids.time.value,count-1);
assert.equal(ids.play.textContent,"Play");
ids.reset.fire("click");
ids.forward.fire("click");
assert.equal(ids.time.value,1);
ids.back.fire("click");
assert.equal(ids.time.value,0);
ids.field.fire("pointerdown",{clientX:-2});
assert.equal(ids.probe.value,0);
ids.profile.fire("pointerdown",{clientX:611});
assert.equal(ids.probe.value,n-1);
ids.probe.value="0";
ids.probe.fire("input");
assert.equal(ids.probe.value,0);
assert.match(ids.sample.textContent,/mm/);
console.log("Verified "+checks+" PNGs, their depth profiles, exact windows, and simulated controls.");
