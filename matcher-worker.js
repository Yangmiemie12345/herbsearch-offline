'use strict';
importScripts('./matcher.js');
let images=[],index=null;
self.onmessage=e=>{
 const m=e.data;
 try{
  if(m.type==='reset'){images=[];index=null;self.postMessage({type:'reset',id:m.id});}
  else if(m.type==='add'){images.push({w:m.w,h:m.h,data:new Uint8Array(m.buffer)});self.postMessage({type:'added',id:m.id});}
  else if(m.type==='build'){index=HerbMatcher.build(images);self.postMessage({type:'ready',id:m.id,features:index.pts.length});}
  else if(m.type==='query'){if(!index)throw Error('索引尚未完成');const q={w:m.w,h:m.h,data:new Uint8Array(m.buffer)},rank=HerbMatcher.rank(index,q);self.postMessage({type:'result',id:m.id,matches:rank.slice(0,3).map(r=>{const im=images[r.i],[sx,sy,x,y]=r.transform;return {...r,bounds:[x/im.w,y/im.h,sx*q.w/im.w,sy*q.h/im.h]};}),features:0});}
 }catch(err){self.postMessage({type:'error',id:m.id,message:err.message||'匹配失败'});}
};
