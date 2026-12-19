// AI vocal/instrument separation (MDX-Net, UVR-MDX-NET-Inst_HQ_3). Runs in a Web Worker.
// Input: stereo Float32 at 44100 Hz. Output: instrumental stereo Float32 at 44100 Hz.
const NF=6144,HOP=1024,DF=3072,DT=256,TRIM=NF/2,CH=HOP*(DT-1),GEN=CH-2*TRIM,NB=NF/2+1,COMP=1.02;
const WIN=new Float32Array(NF);for(let i=0;i<NF;i++)WIN[i]=.5-.5*Math.cos(2*Math.PI*i/NF);
// complex FFT of size 6144 = 3 * 2048 (radix-2 inside, radix-3 combine)
const M=2048,REV=new Uint16Array(M);for(let i=0,j=0;i<M;i++){REV[i]=j;let b=M>>1;while(j&b){j^=b;b>>=1}j|=b}
const TW=new Float64Array(M);for(let k=0;k<M/2;k++){TW[2*k]=Math.cos(-2*Math.PI*k/M);TW[2*k+1]=Math.sin(-2*Math.PI*k/M)}
const C3=new Float64Array(2*NF);for(let k=0;k<NF;k++){C3[2*k]=Math.cos(-2*Math.PI*k/NF);C3[2*k+1]=Math.sin(-2*Math.PI*k/NF)}
const sr=[0,1,2].map(()=>new Float64Array(M)),si=[0,1,2].map(()=>new Float64Array(M));
function fft2048(re,im){for(let s=2;s<=M;s<<=1){const h=s>>1,st=M/s;for(let k=0;k<h;k++){const wr=TW[2*k*st],wi=TW[2*k*st+1];for(let a=k;a<M;a+=s){const b=a+h,tr=wr*re[b]-wi*im[b],ti=wr*im[b]+wi*re[b];re[b]=re[a]-tr;im[b]=im[a]-ti;re[a]+=tr;im[a]+=ti}}}}
// forward FFT of complex input (xr,xi length NF) into (Xr,Xi). inv: inverse (unscaled)
function fft6144(xr,xi,Xr,Xi,inv){const sg=inv?-1:1;
 for(let r=0;r<3;r++){const R=sr[r],I=si[r];for(let n=0;n<M;n++){const p=REV[n];R[p]=xr[3*n+r];I[p]=sg*xi[3*n+r]}fft2048(R,I)}
 for(let k=0;k<NF;k++){const q=k&(M-1);let ar=sr[0][q],ai=si[0][q];
  for(let r=1;r<3;r++){const t=(r*k)%NF,wr=C3[2*t],wi=C3[2*t+1],br=sr[r][q],bi=si[r][q];ar+=wr*br-wi*bi;ai+=wr*bi+wi*br}
  Xr[k]=ar;Xi[k]=sg*ai}}
const fr=new Float64Array(NF),fi=new Float64Array(NF),Fr=new Float64Array(NF),Fi=new Float64Array(NF);
// seg: [L,R] Float32 length CH. returns Float32Array(4*DF*DT) model input
function specIn(L,R){const out=new Float32Array(4*DF*DT),P=NF/2,refl=(x,i)=>{if(i<0)i=-i;if(i>=CH)i=2*CH-2-i;return x[i]};
 for(let t=0;t<DT;t++){const o=t*HOP-P;for(let n=0;n<NF;n++){const w=WIN[n];fr[n]=refl(L,o+n)*w;fi[n]=refl(R,o+n)*w}fft6144(fr,fi,Fr,Fi,false);
  for(let k=0;k<DF;k++){const j=(NF-k)%NF,zr=Fr[k],zi=Fi[k],cr=Fr[j],ci=-Fi[j];// conj Z[N-k]
   const lr=(zr+cr)/2,li=(zi+ci)/2,rr=(zi-ci)/2,ri=-(zr-cr)/2;const b=k*DT+t;out[b]=lr;out[DF*DT+b]=li;out[2*DF*DT+b]=rr;out[3*DF*DT+b]=ri}}
 return out}
// y: Float32Array(4*DF*DT) model output -> [L,R] Float32 length GEN (trimmed)
function specOut(y){const L=new Float64Array(NF+HOP*(DT-1)),R=new Float64Array(L.length),W=new Float64Array(L.length);
 for(let t=0;t<DT;t++){fr.fill(0);fi.fill(0);
  for(let k=0;k<DF;k++){const b=k*DT+t,lr=y[b],li=y[DF*DT+b],rr=y[2*DF*DT+b],ri=y[3*DF*DT+b];
   // Z = XL + i XR ; Z[N-k] = conj(XL) + i conj(XR)
   fr[k]=lr-ri;fi[k]=li+rr;if(k){const j=NF-k;fr[j]=lr+ri;fi[j]=-li+rr}}
  fft6144(fr,fi,Fr,Fi,true);const o=t*HOP;for(let n=0;n<NF;n++){const w=WIN[n];L[o+n]+=Fr[n]/NF*w;R[o+n]+=Fi[n]/NF*w;W[o+n]+=w*w}}
 const oL=new Float32Array(GEN),oR=new Float32Array(GEN),s=NF/2+TRIM;for(let i=0;i<GEN;i++){const w=Math.max(W[s+i],1e-8);oL[i]=L[s+i]/w*COMP;oR[i]=R[s+i]/w*COMP}return[oL,oR]}
async function separate(L,R,run,prog,wait){const n=L.length,K=Math.ceil(n/GEN),len=K*GEN+2*TRIM,pL=new Float32Array(len),pR=new Float32Array(len);pL.set(L,TRIM);pR.set(R,TRIM);
 const oL=new Float32Array(n),oR=new Float32Array(n);
 for(let c=0;c<K;c++){if(wait)await wait();const a=c*GEN,inp=specIn(pL.subarray(a,a+CH),pR.subarray(a,a+CH)),y=await run(inp),[l,r]=specOut(y),m=Math.min(GEN,n-a);oL.set(l.subarray(0,m),a);oR.set(r.subarray(0,m),a);prog&&prog((c+1)/K)}
 return[oL,oR]}
if(typeof module!=='undefined')module.exports={separate,specIn,specOut,CH,GEN,TRIM,DF,DT};
if(typeof WorkerGlobalScope!=='undefined'&&self instanceof WorkerGlobalScope){
 let sess=null,ep='';
 async function model(url){const cs=await caches.open('kb-models');let r=await cs.match(url);if(!r){postMessage({type:'dl',p:0});const res=await fetch(url);if(!res.ok)throw new Error('모델 파일을 받지 못했어요 ('+res.status+')');
   const tot=+res.headers.get('content-length')||67e6,rd=res.body.getReader(),parts=[];let got=0,lastP=0;for(;;){const{done,value}=await rd.read();if(done)break;parts.push(value);got+=value.length;if(got-lastP>2e6){lastP=got;postMessage({type:'dl',p:Math.min(1,got/tot)})}}
   const bl=new Blob(parts);await cs.put(url,new Response(bl));return new Uint8Array(await bl.arrayBuffer())}
  return new Uint8Array(await r.arrayBuffer())}
 async function init(url,base){if(sess)return;importScripts(base+'ort.webgpu.min.js');ort.env.wasm.wasmPaths=base;ort.env.wasm.numThreads=self.crossOriginIsolated?Math.min(4,navigator.hardwareConcurrency||2):1;
  const buf=await model(url);
  if(self.navigator&&navigator.gpu){try{sess=await ort.InferenceSession.create(buf,{executionProviders:['webgpu']});ep='webgpu';
    // quick self-test: one chunk-sized zero tensor must run
    await sess.run({input:new ort.Tensor('float32',new Float32Array(4*DF*DT),[1,4,DF,DT])})}catch(e){sess=null}}
  if(!sess){sess=await ort.InferenceSession.create(buf,{executionProviders:['wasm']});ep='wasm'}}
 let paused=false,wake=null;const wait=()=>paused?new Promise(r=>wake=r):null;
 onmessage=async e=>{const d=e.data;if(d.type==='pause'){paused=true;return}if(d.type==='resume'){paused=false;if(wake){wake();wake=null}return}try{await init(d.url,d.base);postMessage({type:'ep',ep});const t0=Date.now();let pz=0;
   const run=async inp=>{const o=await sess.run({input:new ort.Tensor('float32',inp,[1,4,DF,DT])});const t=o[Object.keys(o)[0]];return t.getData?await t.getData():t.data};
   const[l,r]=await separate(d.L,d.R,run,p=>postMessage({type:'p',p,el:(Date.now()-t0-pz)/1000}),async()=>{if(paused){const a=Date.now();await wait();pz+=Date.now()-a}});postMessage({type:'done',L:l,R:r,ep},[l.buffer,r.buffer])}
  catch(er){postMessage({type:'err',msg:String(er&&er.message||er)})}}}
