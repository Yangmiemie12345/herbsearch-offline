/* HerbSearch 2.0 — local, scale-pyramid binary features + geometric and photometric verification.
   RGB image format {w,h,data:Uint8Array}; image dimensions normalized to <=384 externally. */
(function(root){
'use strict';
const MAX=384, LEVELS=[1,.80,.64,.512,.4096,.32768,.262144,.2097152,.16777216], R=10, BANDS=8, BUCKET=4096;
let seed=0x1234abcd;function rand(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)/4294967296;}
const pairs=[];while(pairs.length<128){let a=[Math.round((rand()*2-1)*9),Math.round((rand()*2-1)*9)],b=[Math.round((rand()*2-1)*9),Math.round((rand()*2-1)*9)];if((a[0]-b[0])**2+(a[1]-b[1])**2>=12)pairs.push([...a,...b]);}
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
function sample(data,w,h,x,y,k=0,n=3){x=Math.max(0,Math.min(w-1,x));y=Math.max(0,Math.min(h-1,y));let ix=x|0,iy=y|0,dx=x-ix,dy=y-iy;let i=(iy*w+ix)*n+k,j=(iy*w+Math.min(ix+1,w-1))*n+k,l=(Math.min(iy+1,h-1)*w+ix)*n+k,m=(Math.min(iy+1,h-1)*w+Math.min(ix+1,w-1))*n+k;return (data[i]*(1-dx)+data[j]*dx)*(1-dy)+(data[l]*(1-dx)+data[m]*dx)*dy;}
function gray(im){const {w,h,data}=im,g=new Uint8Array(w*h);for(let i=0,j=0;i<g.length;i++,j+=3)g[i]=(77*data[j]+150*data[j+1]+29*data[j+2])>>8;return g;}
function reduce(g,w,h,W,H){const out=new Uint8Array(W*H),sx=w/W,sy=h/H;for(let y=0;y<H;y++)for(let x=0;x<W;x++)out[y*W+x]=sample(g,w,h,(x+.5)*sx-.5,(y+.5)*sy-.5,0,1);return out;}
function smooth(g,w,h){const b=new Uint8Array(g.length);for(let y=1;y<h-1;y++)for(let x=1;x<w-1;x++){let i=y*w+x;b[i]=(g[i]*4+(g[i-1]+g[i+1]+g[i-w]+g[i+w])*2+g[i-w-1]+g[i-w+1]+g[i+w-1]+g[i+w+1])>>4;}return b;}
function features(im){const g=gray(im), out=[];for(const scale of LEVELS){const w=Math.round(im.w*scale),h=Math.round(im.h*scale);if(Math.min(w,h)<36)break;const b=smooth(reduce(g,im.w,im.h,w,h),w,h),pts=[];
 let step=18;
 for(let gy=R+2;gy<h-R-2;gy+=step)for(let gx=R+2;gx<w-R-2;gx+=step){let best=0,bx=0,by=0;for(let y=gy;y<Math.min(gy+step,h-R-2);y+=2)for(let x=gx;x<Math.min(gx+step,w-R-2);x+=2){let a=0,c=0,d=0;for(let j=-2;j<=2;j+=2)for(let i=-2;i<=2;i+=2){let p=(y+j)*w+x+i,dx=b[p+1]-b[p-1],dy=b[p+w]-b[p-w];a+=dx*dx;c+=dy*dy;d+=dx*dy;}let score=(a*c-d*d)/(a+c+1);if(score>best){best=score;bx=x;by=y;}}if(best>55)pts.push([best,bx,by]);}
 pts.sort((a,b)=>b[0]-a[0]);for(const p of pts.slice(0,140)){let [_,x,y]=p,bits=[0,0,0,0];for(let k=0;k<128;k++){let [ax,ay,bx,by]=pairs[k];if(b[(y+ay)*w+x+ax]>b[(y+by)*w+x+bx])bits[k>>>5]|=1<<(k&31);}out.push({x:(x+.5)*im.w/w-.5,y:(y+.5)*im.h/h-.5,s:im.w/w,b:bits});}}
 return out;}
function hash(b,k){const word=k>>1,sh=k%2?16:0;return (b[word]>>>sh)&4095;}
function build(images,prepared){let pts=[], buckets=Array.from({length:BANDS},()=>Array.from({length:BUCKET},()=>[]));for(let i=0;i<images.length;i++){let fs=prepared?prepared[i]:features(images[i]);for(let f of fs){const j=pts.length;pts.push({...f,i});for(let k=0;k<BANDS;k++)buckets[k][hash(f.b,k)].push(j);}}return {images,pts,buckets};}
function matches(index,qf){let lists=Array.from({length:index.images.length},()=>[]),seen=new Int32Array(index.pts.length),stamp=0;
 for(let qi=0;qi<qf.length;qi++){let q=qf[qi],b=q.b,best=[];stamp++;
 for(let k=0;k<BANDS;k++){const ids=index.buckets[k][hash(b,k)];for(let j of ids){if(seen[j]===stamp)continue;seen[j]=stamp;const p=index.pts[j],d=pc(p.b[0]^b[0])+pc(p.b[1]^b[1])+pc(p.b[2]^b[2])+pc(p.b[3]^b[3]);if(d>34)continue;let a=best.findIndex(t=>t.p.i===p.i);if(a!==-1){if(best[a].d>d)best[a]={p,d};}else if(best.length<5)best.push({p,d});else {let w=0;for(let i=1;i<best.length;i++)if(best[i].d>best[w].d)w=i;if(d<best[w].d)best[w]={p,d};}}}
 for(let z of best)lists[z.p.i].push({q,p:z.p,d:z.d,qi});
 }
 return lists;}
function signature(im,n=18){let out=[];for(let y=0;y<n;y++)for(let x=0;x<n;x++){const xx=(x+.5)*im.w/n-.5,yy=(y+.5)*im.h/n-.5;out.push(sample(im.data,im.w,im.h,xx,yy,0),sample(im.data,im.w,im.h,xx,yy,1),sample(im.data,im.w,im.h,xx,yy,2));}return out;}
function makeSamples(q,n=15){const pts=[];for(let y=0;y<n;y++)for(let x=0;x<n;x++){const xx=(x+.5)*q.w/n-.5,yy=(y+.5)*q.h/n-.5;pts.push([xx,yy,sample(q.data,q.w,q.h,xx,yy,0),sample(q.data,q.w,q.h,xx,yy,1),sample(q.data,q.w,q.h,xx,yy,2)]);}return pts;}
function photometric(ref,pts,sx,sy,tx,ty,skip=1){let sum=0,count=0;for(let i=0;i<pts.length;i+=skip){let [x,y,r,g,b]=pts[i],u=sx*x+tx,v=sy*y+ty;if(u<-.5||v<-.5||u>ref.w-.5||v>ref.h-.5){sum+=150;count++;continue;}sum+=(Math.abs(sample(ref.data,ref.w,ref.h,u,v,0)-r)+Math.abs(sample(ref.data,ref.w,ref.h,u,v,1)-g)+Math.abs(sample(ref.data,ref.w,ref.h,u,v,2)-b))/3;count++;}return sum/count;}
function refine(ref,q,pts,t){let [sx,sy,tx,ty]=t;let cur=photometric(ref,pts,sx,sy,tx,ty);for(let step of [.08,.035,.015,.006]){let delta=Math.max(.6,step*Math.max(q.w*sx,q.h*sy));for(let rep=0;rep<2;rep++){let best=[sx,sy,tx,ty],score=cur;for(let a of [[sx,sy,tx+delta,ty],[sx,sy,tx-delta,ty],[sx,sy,tx,ty+delta],[sx,sy,tx,ty-delta],[sx*(1+step),sy*(1+step),tx-q.w*sx*step/2,ty-q.h*sy*step/2],[sx*(1-step),sy*(1-step),tx+q.w*sx*step/2,ty+q.h*sy*step/2]]){let z=photometric(ref,pts,...a,2);if(z<score-0.05){score=z;best=a;}}[sx,sy,tx,ty]=best;cur=photometric(ref,pts,sx,sy,tx,ty);}}return {score:cur,transform:[sx,sy,tx,ty]};}
function geometryRank(index,q){const qf=features(q), lists=matches(index,qf), pts=makeSamples(q), full=[];
 for(let i=0;i<index.images.length;i++){let im=index.images[i];full.push({i,score:photometric(im,pts,im.w/q.w,im.h/q.h,0,0),transform:[im.w/q.w,im.h/q.h,0,0],votes:0});}
 const order=lists.map((a,i)=>({i,n:a.reduce((s,m)=>s+Math.max(0,35-m.d),0)})).sort((a,b)=>b.n-a.n);
 // Only geometry-consistent hypotheses may override the full-image baseline. 
 for(const {i} of order.slice(0,20)){const ms=lists[i].sort((a,b)=>a.d-b.d).slice(0,85);if(ms.length<2)continue;const ref=index.images[i], hypotheses=[];
  function add(s,tx,ty){if(s<.05||s>6||tx<-10||ty<-10||tx+s*q.w>ref.w+10||ty+s*q.h>ref.h+10)return;let votes=0;for(let m of ms){let error=Math.hypot(m.p.x-(s*m.q.x+tx),m.p.y-(s*m.q.y+ty));if(error<Math.max(4,s*4))votes+=1+(34-m.d)/34;}if(votes>=2.0)hypotheses.push({s,tx,ty,votes});}
  for(let j=0;j<Math.min(ms.length,28);j++){let a=ms[j],s=a.p.s/a.q.s;add(s,a.p.x-s*a.q.x,a.p.y-s*a.q.y);for(let k=j+1;k<Math.min(ms.length,45);k++){let b=ms[k],dx=b.q.x-a.q.x,dy=b.q.y-a.q.y,dd=dx*dx+dy*dy;if(dd<225)continue;let rx=b.p.x-a.p.x,ry=b.p.y-a.p.y,sc=(dx*rx+dy*ry)/dd;if(sc<=0||Math.abs(dx*ry-dy*rx)/Math.sqrt(dd)>Math.max(5,sc*5)||sc/s<.65||sc/s>1.55)continue;add(sc,(a.p.x+b.p.x-sc*(a.q.x+b.q.x))/2,(a.p.y+b.p.y-sc*(a.q.y+b.q.y))/2);}}
  hypotheses.sort((a,b)=>b.votes-a.votes);let unique=[];for(let h of hypotheses){if(unique.some(a=>Math.abs(a.s-h.s)<.025&&Math.hypot(a.tx-h.tx,a.ty-h.ty)<4))continue;unique.push(h);if(unique.length>=6)break;}
  let candidates=unique.map(h=>({...h,err:photometric(ref,pts,h.s,h.s,h.tx,h.ty,3)})).sort((a,b)=>a.err-b.err);
  for(let h of candidates.slice(0,2)){let v=refine(ref,q,pts,[h.s,h.s,h.tx,h.ty]);if(v.score<full[i].score)full[i]={i,...v,votes:h.votes};}
 }
 return full.sort((a,b)=>a.score-b.score);
}
// Low-texture rescue: multiscale integral-image color template scan, then pixel verification.
// Uses coarse block averages rather than individual pixels to tolerate resampling.
function integral(im){const scale=90/Math.max(im.w,im.h),w=Math.max(1,Math.round(im.w*scale)),h=Math.max(1,Math.round(im.h*scale)),stride=w+1,arr=new Float32Array((w+1)*(h+1)*3);
 for(let y=0;y<h;y++){let row=[0,0,0];for(let x=0;x<w;x++){let xx=(x+.5)*im.w/w-.5,yy=(y+.5)*im.h/h-.5,p=((y+1)*stride+x+1)*3,prev=p-stride*3;
 for(let k=0;k<3;k++){// Average four subpixel samples for the coarse image.
 let dx=im.w/w*.25,dy=im.h/h*.25,v=(sample(im.data,im.w,im.h,xx-dx,yy-dy,k)+sample(im.data,im.w,im.h,xx+dx,yy-dy,k)+sample(im.data,im.w,im.h,xx-dx,yy+dy,k)+sample(im.data,im.w,im.h,xx+dx,yy+dy,k))*.25;
 row[k]+=v;arr[p+k]=arr[prev+k]+row[k];}}}
 return {w,h,stride,arr};}
function cellSum(v,x,y,x2,y2,k){const a=v.arr,s=v.stride,p=(y*s+x)*3+k,b=(y2*s+x2)*3+k,c=(y*s+x2)*3+k,d=(y2*s+x)*3+k;return (a[b]-a[c]-a[d]+a[p])/((x2-x)*(y2-y));}
function grid(v,x,y,w,h,n){let vec=[];for(let j=0;j<n;j++)for(let i=0;i<n;i++){let x1=x+Math.floor(i*w/n),x2=x+Math.floor((i+1)*w/n),y1=y+Math.floor(j*h/n),y2=y+Math.floor((j+1)*h/n);for(let k=0;k<3;k++)vec.push(cellSum(v,x1,y1,x2,y2,k));}return vec;}
function rescue(index,q,ranked){if(!index.integrals)index.integrals=index.images.map(integral);const Q=integral(q),target=grid(Q,0,0,Q.w,Q.h,4),mean=grid(Q,0,0,Q.w,Q.h,1),cands=[];
 for(let i=0;i<index.images.length;i++){let v=index.integrals[i],fit=Math.min(v.w/Q.w,v.h/Q.h),best={err:Infinity},prev='';
  for(let f=.16;f<=1.02;f*=1.13){let w=Math.max(4,Math.min(v.w,Math.round(Q.w*fit*Math.min(1,f)))),h=Math.max(4,Math.min(v.h,Math.round(Q.h*fit*Math.min(1,f))));if(w+','+h===prev||w<8||h<8)continue;prev=w+','+h;const step=Math.max(1,Math.floor(Math.min(w,h)/9));
   const xo=Array.from({length:Math.floor((v.w-w)/step)+1},(_,i)=>i*step),yo=Array.from({length:Math.floor((v.h-h)/step)+1},(_,i)=>i*step);if(xo[xo.length-1]!==v.w-w)xo.push(v.w-w);if(yo[yo.length-1]!==v.h-h)yo.push(v.h-h);
   const gx=[0,Math.floor(w/4),Math.floor(w/2),Math.floor(w*3/4),w],gy=[0,Math.floor(h/4),Math.floor(h/2),Math.floor(h*3/4),h];
   for(let y of yo)for(let x of xo){let m=0;for(let k=0;k<3;k++)m+=Math.abs(cellSum(v,x,y,x+w,y+h,k)-mean[k]);if(m*16>=best.err)continue;
    let err=0,idx=0;outer:for(let j=0;j<4;j++)for(let a=0;a<4;a++){let x1=x+gx[a],x2=x+gx[a+1],y1=y+gy[j],y2=y+gy[j+1];for(let k=0;k<3;k++)err+=Math.abs(cellSum(v,x1,y1,x2,y2,k)-target[idx++]);if(err>=best.err)break outer;}
    if(idx===48&&err<best.err)best={i,x,y,w,h,err,step};}
  }
  if(best.err<Infinity)cands.push(best);
 }
 cands.sort((a,b)=>a.err-b.err);const pts=makeSamples(q),out=ranked.slice(),byId=new Map(out.map((x,i)=>[x.i,i]));
 for(const c of cands.slice(0,24)){const ref=index.images[c.i],v=index.integrals[c.i],sx=c.w*ref.w/v.w/q.w,sy=c.h*ref.h/v.h/q.h,tx=c.x*ref.w/v.w,ty=c.y*ref.h/v.h;let best=Infinity,transform=null;
  const deltaX=Math.max(2,c.step*ref.w/v.w),deltaY=Math.max(2,c.step*ref.h/v.h);
  for(const f of [.91,.96,1,1.04,1.09])for(const dx of [-1,0,1])for(const dy of [-1,0,1]){let a=[sx*f,sy*f,tx+dx*deltaX-(f-1)*sx*q.w/2,ty+dy*deltaY-(f-1)*sy*q.h/2],d=photometric(ref,pts,...a,3);if(d<best){best=d;transform=a;}}
  if(!transform)continue;let v2=refine(ref,q,pts,transform),at=byId.get(c.i);
  if(v2.score<out[at].score)out[at]={i:c.i,...v2,votes:0,template:true};
 }
 return out.sort((a,b)=>a.score-b.score);
}
function rank(index,q){let r=geometryRank(index,q);if(Math.min(q.w,q.h)>=18&&(r[0].score>19||(r.length>1&&r[1].score-r[0].score<3))){return rescue(index,q,r);}return r;}
const api={MAX,features,build,rank,geometryRank,rescue,signature,photometric,makeSamples};if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.HerbMatcher=api;
})(typeof self!=='undefined'?self:globalThis);
