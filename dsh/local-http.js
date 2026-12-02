import {request} from 'node:http';
import {Readable} from 'node:stream';

/** Local Python sidecars only: avoid the Electron Node/Undici paused-parser FIN crash. */
export async function requestLocal(input,options={}){
 const url=new URL(input);
 if(url.protocol!=='http:'||!['127.0.0.1','localhost','[::1]'].includes(url.hostname)||url.username||url.password)throw Error('RNA requests require a loopback HTTP target');
 const body=options.body;
 if(body!==undefined&&body!==null&&typeof body!=='string'&&!ArrayBuffer.isView(body))throw TypeError('Local request body must be a string or byte buffer');
 const headers=new Headers(options.headers);
 if(body!==undefined&&body!==null&&!headers.has('content-length'))headers.set('content-length',String(Buffer.byteLength(body)));
 return new Promise((resolve,reject)=>{
  let incoming;
  const req=request(url,{method:options.method??'GET',headers:Object.fromEntries(headers),signal:options.signal},res=>{
   incoming=res;
   try{
    const responseHeaders=new Headers();for(let i=0;i<res.rawHeaders.length;i+=2)responseHeaders.append(res.rawHeaders[i],res.rawHeaders[i+1]);
    const status=res.statusCode??502,noBody=options.method==='HEAD'||[204,205,304].includes(status);
    if(noBody)res.resume();
    resolve(new Response(noBody?null:Readable.toWeb(res),{status,statusText:res.statusMessage??'',headers:responseHeaders}));
   }catch(error){res.destroy();reject(error);}
  });
  req.on('error',error=>{if(incoming&&!incoming.destroyed)incoming.destroy(error);reject(error);});
  req.end(body??undefined);
 });
}
