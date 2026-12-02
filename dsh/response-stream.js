/** Keep upstream cancellation inside the awaited request, including closed views. */
export async function streamResponse(response,destination){
 if(!response.body){destination.end();return;}
 const reader=response.body.getReader(),closed=()=>{reader.cancel().catch(()=>{});};
 destination.once('close',closed);
 try{
  while(!destination.destroyed){const {done,value}=await reader.read();if(done||destination.destroyed)break;
   if(!destination.write(value))await new Promise(resolve=>{const finish=()=>{destination.off('drain',finish);destination.off('close',finish);resolve();};destination.once('drain',finish);destination.once('close',finish);});
  }
  if(!destination.destroyed)destination.end();
 }finally{destination.off('close',closed);try{await reader.cancel();}catch{}reader.releaseLock();}
}
