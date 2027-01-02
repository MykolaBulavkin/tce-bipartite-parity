// Independent GF(2) reconstruction of the schedules of Sections 5 and 6 of papers/complete_bipartite/paper.tex, not imported from verify.py.
function pipeline(controls,leaves){
  if(!leaves.length)return [];
  const L=Array.from({length:controls.length+leaves.length-1},()=>[]);
  for(let i=0;i<leaves.length;i++)for(let j=0;j<controls.length;j++)L[i+j].push([controls[j],leaves[i]]);
  return L;
}
function parallel(...seqs){
  return Array.from({length:Math.max(0,...seqs.map(x=>x.length))},(_,i)=>seqs.flatMap(x=>x[i]||[]));
}
function serial(gs){return gs.map(g=>[g]);}
function split(xs,k){const out=Array.from({length:k},()=>[]);xs.forEach((x,i)=>out[i%k].push(x));return out;}
function minSchedule(p,r){
  const s=p+r-2,t=s+1,leaves=Array.from({length:r-2},(_,i)=>p+i);
  const X=leaves.slice(0,Math.floor((r-2)/2)),Y=leaves.slice(X.length);
  const enc=serial(Array.from({length:p-1},(_,i)=>[p-2-i,p-1-i]));
  const d=Array.from({length:p-1},(_,i)=>i+1);
  function wave(G,b,ds){
    const normal=pipeline([0,...ds],G);
    const bridge=Array.from({length:G.length},()=>[]).concat(serial([[b,0],...ds.map(c=>[c,0]),[b,0]]));
    return parallel(normal,bridge);
  }
  return [...enc,...wave(X,s,d),...wave(Y,t,d.slice().reverse()),...enc.slice().reverse(),...parallel(pipeline([p-1],X),pipeline([0],Y))];
}
function cutSchedule(p,r){
  const m=Math.floor(p/2),z=p+r,leaves=Array.from({length:r},(_,i)=>p+i);
  const enc=[...serial([[m-1,z],[m,z]]),...parallel(serial(Array.from({length:m-1},(_,i)=>[m-2-i,m-1-i])),serial(Array.from({length:p-m-1},(_,i)=>[m+i+1,m+i])))];
  const d=Array.from({length:p-1},(_,i)=>i<m-1?i+1:i===m-1?z:i);
  return [...enc,...pipeline([0,...d,p-1],leaves),...enc.slice().reverse()];
}
function noAncSchedule(p,r){
  const [s,x,xp,y,z]=Array.from({length:5},(_,i)=>p+r-5+i);
  const [F,G,H]=split(Array.from({length:r-5},(_,i)=>p+i),3);
  const up=Array.from({length:p-1},(_,i)=>i),down=up.slice().reverse();
  const short=down.filter(i=>i!==0);
  const L=[];
  function add(...gs){L.push(...serial(gs));}
  function pipe(...args){L.push(...parallel(...args.map(([c,g])=>pipeline(c,g))));}
  function bus(w,b,ds){add([b,w],...ds.map(c=>[c,w]),[b,w]);}
  // Exactly the thirteen stages printed in the table of the proof of Theorem 4(d).
  add(...Array.from({length:p-2},(_,i)=>[i+2,i+1])); // 1
  pipe([[0],F],[[p-1,...short],G]); // 2
  add([s,0],...[p-1,...short].map(c=>[c,s]),[s,0]); // 3
  pipe([[0],G],[[p-1,...short],H]); // 4
  bus(p-1,x,down); // 5
  pipe([up,F],[[p-1],G]); // 6 (physical p-1 carries a1)
  bus(p-1,xp,up); // 7
  add([p-1,p-2]); // 8
  bus(p-2,y,down.slice(1)); // 9
  pipe([[0,p-2],H],[[p-1],F]); // 10
  bus(p-2,z,up.slice(0,-1)); // 11
  add([p-1,y],[p-1,y],[p-1,z],[p-1,z]); // 12
  add(...Array.from({length:p-2},(_,i)=>[p-2-i,p-3-i]),[1,s]); // 13
  return L;
}
function audit(p,r,a,L,cap,depthCap){
 const n=p+r,N=n+a,A=(1n<<BigInt(p))-1n;
 const init=Array.from({length:N},(_,i)=>i<n?1n<<BigInt(i):0n),w=init.slice();
 const P=new Set();for(let i=0;i<p;i++)for(let j=p;j<n;j++)P.add(init[i]|init[j]);
 const seen=new Set(),extra=new Map(),births=[],odd=x=>{let par=0;while(x){par^=1;x&=x-1n}return par};
 let C=0;
 for(let i=0;i<L.length;i++){
   const busy=new Set();
   for(const [c,t] of L[i]){
     if(!(c>=0&&c<N&&t>=0&&t<N&&c!==t)||busy.has(c)||busy.has(t))throw Error(`matching ${p},${r},${i}`);
     busy.add(c);busy.add(t);
     const old=w[t],ctl=w[c],v=old^ctl;
     if(extra.has(old)&&extra.get(old).end===null)extra.get(old).end=i+1;
     if(P.has(v)){seen.add(v);if(odd(old)&&odd(ctl))births.push(i+1);}
     if(v!==0n&&(v&A)===v&&!odd(v))extra.set(v,{start:i+1,end:null});
     w[t]=v;C++;
   }
 }
 if(w.some((x,i)=>x!==init[i])||seen.size!==P.size||C!==cap||L.length>depthCap)throw Error(`audit ${p},${r},${a}: C=${C}/${cap} D=${L.length}/${depthCap} seen=${seen.size}/${P.size} restore=${w.every((x,i)=>x===init[i])}`);
 const intervals=[...extra.values()].filter(x=>x.end!==null);
 const beta=intervals.length?Math.max(...intervals.map(x=>x.start)):null;
 const eta=intervals.length?Math.min(...intervals.map(x=>x.end)):null;
 return {C,D:L.length,beta,eta,interiorBirths:births.filter(t=>beta<t&&t<eta)};
}
function run(){
 let count={min:0,cut:0,noAnc:0,large:0},reverse=0,rows=[],badThreshold=[],literalCounterexample=null;
 const cases=[];
 for(let p=2;p<=12;p++)for(let r=Math.max(p,4);r<=80;r++)cases.push([p,r]);
 for(const p of [2,3,4,8,12,16])for(const r of [120,256,1024])cases.push([p,r]);
 for(const [p,r] of cases){
  const C=p*r+r+2*p-2, list=[["min",0,minSchedule(p,r),C,Math.ceil(3*r/2)+4*p-3],["cut",1,cutSchedule(p,r),C+2,r+p+2*Math.ceil(p/2)+2]];
  if(p>=3&&r>=5)list.push(["noAnc",0,noAncSchedule(p,r),C+2,4*Math.ceil((r-5)/3)+10*p]);
  for(const [kind,a,L,cap,dc] of list){
    const v=audit(p,r,a,L,cap,dc);
    count[kind]++;if(r>=120)count.large++;
    audit(p,r,a,L.slice().reverse(),cap,dc);reverse++;
    if(p===3&&r===7&&kind==="min")literalCounterexample=v;
    if([[2,256],[3,120],[3,193],[4,120],[8,256],[16,1024]].some(x=>x[0]===p&&x[1]===r))rows.push({p,r,kind,C:v.C,D:v.D,cap:dc});
  }
 }
 for(let r=193;r<=10000;r++)if(4*Math.ceil((r-5)/3)+30>=Math.ceil(3*(r-4)/2))badThreshold.push(r);
 if(badThreshold.length)throw Error("separation arithmetic");
 if(!literalCounterexample||!literalCounterexample.interiorBirths.length)throw Error("expected counterexample to wording");
 return {count,reverse,cases:cases.length,total:reverse*2,literalCounterexample,rows,strictSeparationR193Through10000:true};
}
console.log(JSON.stringify(run(),null,2));
