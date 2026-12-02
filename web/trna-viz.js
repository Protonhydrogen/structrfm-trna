/* Data-grounded RNA views. Layout is display geometry, never a 3D prediction. */
export const BASE_COLORS={A:'#e6b44a',C:'#70a4dc',G:'#aa88cf',U:'#52b7a4'};
export const REGION_COLORS={acceptor_stem:'#4f9dba',d_stem:'#a887cc',d_loop:'#c4a9df',anticodon_stem:'#e5a34e',anticodon_loop:'#f2c673',variable_region:'#8caa77',t_stem:'#55b3a3',t_loop:'#8dcebf',discriminator:'#7e93ab',cca:'#c8ced2',linker:'#b4c0c5',unassigned:'#d8e1e3'};
export const REGION_NAMES={acceptor_stem:'接受臂',d_stem:'D 茎',d_loop:'D 环',anticodon_stem:'反密码子茎',anticodon_loop:'反密码子环',variable_region:'可变区',t_stem:'T 茎',t_loop:'T 环',discriminator:'判别碱基',cca:'展示 CCA',linker:'连接区',unassigned:'区域未指定'};
export function sprinzlRegion(label){if(/^e\d/.test(label||''))return 'variable_region';const n=Number(String(label||'').match(/^\d+/)?.[0]);if(!Number.isFinite(n))return 'unassigned';if(n<=7||n>=66&&n<=72)return 'acceptor_stem';if(n>=10&&n<=13||n>=22&&n<=25)return 'd_stem';if(n>=14&&n<=21)return 'd_loop';if(n>=27&&n<=31||n>=39&&n<=43)return 'anticodon_stem';if(n>=32&&n<=38)return 'anticodon_loop';if(n>=44&&n<=48)return 'variable_region';if(n>=49&&n<=53||n>=61&&n<=65)return 't_stem';if(n>=54&&n<=60)return 't_loop';return n===73?'discriminator':n>=74&&n<=76?'cca':'linker';}
const NS='http://www.w3.org/2000/svg';
const pairKey=p=>[...p].sort((a,b)=>a-b).join(':');
function cleanPairs(pairs){const seen=new Set();return (pairs||[]).filter(p=>Array.isArray(p)&&p.length===2&&p.every(v=>Number.isInteger(v)&&v>0)&&p[0]!==p[1]).map(p=>[Math.min(...p),Math.max(...p)]).filter(p=>{const k=pairKey(p);if(seen.has(k))return false;seen.add(k);return true})}
export function layoutFromSvg(svg,length){
 const outline=String(svg||'').match(/<polyline\b(?=[^>]*\bid\s*=\s*["']outline["'])[^>]*>/i)?.[0];
 const attribute=outline?.match(/\bpoints\s*=\s*(["'])([\s\S]*?)\1/i)?.[2];
 if(attribute){const values=attribute.trim().split(/[\s,]+/).map(Number);if(values.length===length*2&&values.every(Number.isFinite))return {kind:'vienna',points:Array.from({length},(_,i)=>({x:values[i*2],y:values[i*2+1]}))}}
 const radius=Math.max(60,length*2.5);return {kind:'circular',points:Array.from({length},(_,i)=>({x:Math.cos(i/length*Math.PI*2-Math.PI/2)*radius,y:Math.sin(i/length*Math.PI*2-Math.PI/2)*radius}))};
}
export function fitViewBox(points,padding=25){if(!points.length)return [0,0,400,400];const xs=points.map(p=>p.x),ys=points.map(p=>p.y),x=Math.min(...xs),y=Math.min(...ys);return [x-padding,y-padding,Math.max(1,Math.max(...xs)-x)+2*padding,Math.max(1,Math.max(...ys)-y)+2*padding]}
export function orientAnticodonDown(points,positions=[]){
 if(positions.length!==3||new Set(positions).size!==3||positions.some(i=>!Number.isInteger(i)||!points[i-1]))return points.map(p=>({...p}));
 const center=points.reduce((a,p)=>({x:a.x+p.x/points.length,y:a.y+p.y/points.length}),{x:0,y:0}),anti=positions.reduce((a,i)=>({x:a.x+points[i-1].x/3,y:a.y+points[i-1].y/3}),{x:0,y:0});
 const dx=anti.x-center.x,dy=anti.y-center.y;if(Math.hypot(dx,dy)<1e-8)return points.map(p=>({...p}));const angle=Math.PI/2-Math.atan2(dy,dx),c=Math.cos(angle),s=Math.sin(angle);
 return points.map(p=>({x:center.x+(p.x-center.x)*c-(p.y-center.y)*s,y:center.y+(p.x-center.x)*s+(p.y-center.y)*c}));
}
export function classifyPairs(pairs,referencePairs,mapping=null,ambiguous=false){
 const current=cleanPairs(pairs),reference=cleanPairs(referencePairs);
 if(referencePairs===undefined||referencePairs===null||ambiguous)return {comparable:false,current:current.map(pair=>({pair,kind:'predicted'})),lost:[],unmappedLost:[]};
 const map=mapping===null?Object.fromEntries([...new Set([...current,...reference].flat())].map(i=>[i,i])):mapping;
 const inverse=Object.fromEntries(Object.entries(map).map(([j,i])=>[i,Number(j)])),refKeys=new Set(reference.map(pairKey));
 const mappedKeys=new Set(current.filter(p=>map[p[0]]!==undefined&&map[p[1]]!==undefined).map(p=>pairKey([map[p[0]],map[p[1]]])));
 const lost=reference.filter(p=>!mappedKeys.has(pairKey(p))),visible=[],unmappedLost=[];
 for(const p of lost){if(inverse[p[0]]!==undefined&&inverse[p[1]]!==undefined)visible.push({pair:[inverse[p[0]],inverse[p[1]]],referencePair:p,kind:'lost'});else unmappedLost.push(p)}
 return {comparable:true,current:current.map(pair=>({pair,kind:map[pair[0]]!==undefined&&map[pair[1]]!==undefined&&refKeys.has(pairKey([map[pair[0]],map[pair[1]]]))?'retained':'gained'})),lost:visible,unmappedLost};
}
export function pairAgreement(structures){const sets=Object.values(structures||{}).map(s=>new Set(cleanPairs(s.pairs).map(pairKey)));const union=new Set(sets.flatMap(s=>[...s]));const common=[...union].filter(k=>sets.every(s=>s.has(k))).length;return {methods:sets.length,common,union:union.size,fraction:union.size?common/union.size:null}}
export function sequenceComposition(sequence){return Object.fromEntries([...('ACGU')].map(base=>[base,[...sequence].filter(b=>b===base).length]))}
export function impactProfile(result){
 const comparison=result.reference_comparison,values=new Map((comparison?.alignment_ambiguous?[]:comparison?.embedding_difference?.per_nucleotide||[]).map(v=>[v.variant_index,v.embedding_l2]));
 const mutations=new Set((comparison?.mutations||[]).map(m=>m.variant_index).filter(Boolean));
 return [...result.sequence].slice(0,result.length_nt).map((base,i)=>{const p=result.record?.position_map?.[i];const value=values.get(i+1);return {index:i+1,base,label:p?.position_label??null,region:p?.region||'unassigned',delta:Number.isFinite(value)?value:null,mutation:mutations.has(i+1)}});
}
function svgNode(tag,attrs={},text){const node=document.createElementNS(NS,tag);for(const [k,v] of Object.entries(attrs))node.setAttribute(k,String(v));if(text!==undefined)node.textContent=text;return node}
function node(tag,text,cls){const n=document.createElement(tag);if(text!==undefined)n.textContent=text;if(cls)n.className=cls;return n}
function tipFor(result,index){const p=result.record?.position_map?.[index-1],mutation=result.reference_comparison?.mutations?.find(m=>m.variant_index===index);return '序列 '+index+(p?.position_label?' · Sprinzl '+p.position_label+(p.numbering_uncertain?'（编号待核对）':''):'')+' · '+result.sequence[index-1]+(mutation?' · '+(mutation.reference_base||'−')+' → '+(mutation.variant_base||'−'):'')+(p?.region&&p.region!=='unassigned'?' · '+REGION_NAMES[p.region]:'')}
function pairData(result,structure,referenceStructure){return classifyPairs(structure?.pairs,referenceStructure?.pairs,result.reference_comparison?.variant_to_reference??null,result.reference_comparison?.alignment_ambiguous||false)}
export function structureView(container,{result,backend,reference=null,colorMode='base',onSelect=()=>{},compact=false,anticodonPositions=[]}){
 container.replaceChildren();const structure=result.structures[backend];if(!structure){container.append(node('p','本次未请求结构预测。','hint'));return {select(){},zoom(){},reset(){},destroy(){}}}
 const sequence=structure.display_sequence||result.record.display_sequence||result.sequence,layout=layoutFromSvg(structure.svg,sequence.length);layout.points=orientAnticodonDown(layout.points,anticodonPositions);const box=fitViewBox(layout.points,26);
 const shell=node('div',undefined,'structure-canvas'+(compact?' compact':'')),svg=svgNode('svg',{viewBox:box.join(' '),class:'rna-diagram',role:'img','aria-label':result.id+' · '+backend+' 交互二级结构',tabindex:0});shell.append(svg);container.append(shell);
 const classified=pairData(result,structure,reference?.structures?.[backend]),mutations=new Set((result.reference_comparison?.mutations||[]).map(m=>m.variant_index).filter(Boolean)),delta=new Map(impactProfile(result).map(p=>[p.index,p.delta])),maxDelta=Math.max(0,...[...delta.values()].filter(Number.isFinite));
 const edgeLayer=svgNode('g',{class:'rna-edges'});svg.append(edgeLayer);
 const points=layout.points;
 function edge({pair,kind}){const [i,j]=pair,a=points[i-1],b=points[j-1];if(!a||!b)return;const line=svgNode('line',{x1:a.x,y1:a.y,x2:b.x,y2:b.y,class:'rna-pair '+kind,'data-pair':i+':'+j});line.append(svgNode('title',{},(kind==='lost'?'参考中丢失的配对':kind==='gained'?'新增配对':'配对')+' '+i+'–'+j));edgeLayer.append(line)}
 classified.lost.forEach(edge);classified.current.forEach(edge);
 svg.append(svgNode('polyline',{points:points.map(p=>p.x+','+p.y).join(' '),class:'rna-backbone'}));
 const bases=svgNode('g');svg.append(bases);const tooltip=node('div',undefined,'viz-tooltip');tooltip.hidden=true;shell.append(tooltip);
 const groups=[];
 points.forEach((point,i)=>{
  const index=i+1,displayOnly=index>result.length_nt,p=result.record.position_map?.[i],changed=mutations.has(index),anticodon=anticodonPositions.includes(index);
  const group=svgNode('g',{class:'rna-base'+(changed?' mutated':'')+(anticodon?' anticodon':'')+(displayOnly?' display-only':''),transform:`translate(${point.x} ${point.y})`,'data-index':index,role:displayOnly?'img':'button','aria-label':displayOnly?'展示 CCA '+sequence[i]:tipFor(result,index),...(displayOnly?{}:{tabindex:0})});
  let fill=BASE_COLORS[sequence[i]]||'#ced9df';if(colorMode==='region')fill=REGION_COLORS[p?.region||'unassigned'];if(colorMode==='impact'){const amount=delta.get(index);fill=Number.isFinite(amount)?`hsl(${175-155*(amount/(maxDelta||1))} 50% ${88-33*(amount/(maxDelta||1))}%)`:'#e2e8eb'}
  if(displayOnly)fill='#e2e7e9';
  if(changed&&!anticodon)group.append(svgNode('circle',{r:8.2,class:'mutation-ring'}));
  if(anticodon)group.append(svgNode('line',{x1:-4,y1:7.5,x2:4,y2:7.5,class:'anticodon-underline'}));
  group.append(svgNode('circle',{r:5.9,fill,class:'base-circle'}),svgNode('text',{'text-anchor':'middle','dominant-baseline':'central',class:'base-letter'},sequence[i]));
  group.append(svgNode('title',{},displayOnly?'成熟 CCA，仅用于展示':tipFor(result,index)));
  if(!compact&&(index===1||anticodon||displayOnly&&p?.position_label||(p?.position_label?Number(p.position_label)%10===0:index%10===0)))group.append(svgNode('text',{x:9,y:-8,class:'base-number'},p?.position_label||index));
  function choose(){if(!displayOnly)onSelect(index)}
  group.addEventListener('click',choose);group.addEventListener('keydown',event=>{if(event.key==='Enter'||event.key===' '){event.preventDefault();choose()}});
  group.addEventListener('pointerenter',event=>{tooltip.textContent=displayOnly?'成熟 CCA · 不属于模型表征坐标':tipFor(result,index);tooltip.hidden=false;const bounds=shell.getBoundingClientRect();tooltip.style.left=Math.max(8,Math.min(bounds.width-235,event.clientX-bounds.left+12))+'px';tooltip.style.top=Math.max(6,event.clientY-bounds.top-38)+'px'});group.addEventListener('pointerleave',()=>{tooltip.hidden=true});
  bases.append(group);groups.push(group);
 });
 const label=node('span',layout.kind==='vienna'?'二级结构布局':'环形配对图 · 无折叠坐标','layout-label');shell.append(label);
 let view=[...box],scale=1,drag=null;
 function apply(){svg.setAttribute('viewBox',view.join(' '))}
 function zoom(factor){const next=Math.min(8,Math.max(.5,scale*factor)),ratio=scale/next,cx=view[0]+view[2]/2,cy=view[1]+view[3]/2;view=[cx-view[2]*ratio/2,cy-view[3]*ratio/2,view[2]*ratio,view[3]*ratio];scale=next;apply()}
 svg.addEventListener('wheel',event=>{if(!event.ctrlKey&&!event.metaKey)return;event.preventDefault();zoom(event.deltaY<0?1.18:1/1.18)},{passive:false});
 svg.addEventListener('pointerdown',event=>{if(event.target.closest('.rna-base'))return;drag={x:event.clientX,y:event.clientY,view:[...view]};svg.setPointerCapture(event.pointerId)});
 svg.addEventListener('pointermove',event=>{if(!drag)return;const rect=svg.getBoundingClientRect(),units=Math.max(view[2]/rect.width,view[3]/rect.height);view=[drag.view[0]-(event.clientX-drag.x)*units,drag.view[1]-(event.clientY-drag.y)*units,view[2],view[3]];apply()});
 function end(){drag=null}svg.addEventListener('pointerup',end);svg.addEventListener('pointercancel',end);
 svg.addEventListener('keydown',event=>{if(event.target!==svg)return;if(event.key==='+'||event.key==='='){event.preventDefault();zoom(1.25)}if(event.key==='-'){event.preventDefault();zoom(.8)}if(event.key==='0'){event.preventDefault();view=[...box];scale=1;apply()}});
 return {select(index,partner){groups.forEach((g,i)=>{g.classList.toggle('selected',i+1===index);g.classList.toggle('partner',i+1===partner)});edgeLayer.querySelectorAll('.rna-pair').forEach(edge=>edge.classList.toggle('pair-selected',edge.getAttribute('data-pair').split(':').map(Number).includes(index)))},zoom,reset(){view=[...box];scale=1;apply()},destroy(){container.replaceChildren()},kind:layout.kind};
}
export function contactView(container,{result,backend,reference=null,onSelect=()=>{}}){
 container.replaceChildren();const structure=result.structures[backend];if(!structure){container.append(node('p','选择一种结构预测后显示配对接触图。','hint'));return {select(){}}}
 const n=result.length_nt,pad=Math.max(8,n*.14),classified=pairData(result,structure,reference?.structures?.[backend]);
 const svg=svgNode('svg',{viewBox:[-pad,-pad,n+2*pad,n+2*pad].join(' '),class:'contact-map',role:'img','aria-label':'配对接触图，横纵轴均为当前序列坐标'});container.append(svg);
 svg.append(svgNode('rect',{x:0,y:0,width:n,height:n,class:'contact-background'}),svgNode('line',{x1:0,y1:0,x2:n,y2:n,class:'contact-diagonal'}));
 for(const i of [1,Math.ceil(n/2),n]){svg.append(svgNode('text',{x:i-.5,y:n+pad*.5,'text-anchor':'middle',class:'contact-label'},i),svgNode('text',{x:-pad*.35,y:i-.5,'text-anchor':'end','dominant-baseline':'central',class:'contact-label'},i))}
 const items=[];
 for(const {pair,kind} of [...classified.current,...classified.lost])for(const [i,j] of [pair,[pair[1],pair[0]]]){if(i>n||j>n)continue;const cell=svgNode('circle',{cx:i-.5,cy:j-.5,r:Math.max(.65,n/190),class:'contact-point '+kind,role:'button',tabindex:0,'aria-label':`${kind==='lost'?'丢失':kind==='gained'?'新增':'配对'} ${i}–${j}`});cell.append(svgNode('title',{},i+' ↔ '+j));const choose=()=>onSelect(i,j);cell.addEventListener('click',choose);cell.addEventListener('keydown',event=>{if(event.key==='Enter'||event.key===' '){event.preventDefault();choose()}});svg.append(cell);items.push({cell,i,j})}
 const markerX=svgNode('line',{x1:-10,y1:0,x2:-10,y2:n,class:'contact-marker'}),markerY=svgNode('line',{x1:0,y1:-10,x2:n,y2:-10,class:'contact-marker'});svg.append(markerX,markerY);
 return {select(index){markerX.setAttribute('x1',index-.5);markerX.setAttribute('x2',index-.5);markerY.setAttribute('y1',index-.5);markerY.setAttribute('y2',index-.5);items.forEach(({cell,i,j})=>cell.classList.toggle('selected',i===index||j===index))},classified};
}
export function impactView(container,{result,onSelect=()=>{}}){
 container.replaceChildren();const profile=impactProfile(result),n=profile.length,available=profile.some(p=>p.delta!==null),max=Math.max(0,...profile.map(p=>p.delta??0)),width=620,height=155,left=34,right=15,top=22,bottom=32,x=i=>left+(i-1)/Math.max(1,n-1)*(width-left-right),y=v=>height-bottom-(v/(max||1))*(height-top-bottom);
 const svg=svgNode('svg',{viewBox:`0 0 ${width} ${height}`,class:'impact-chart',role:'img','aria-label':available?'逐核苷酸表征变化曲线':'序列突变位置图'});container.append(svg);
 svg.append(svgNode('line',{x1:left,y1:height-bottom,x2:width-right,y2:height-bottom,class:'impact-axis'}));
 if(available){for(const v of [0,max/2,max]){svg.append(svgNode('line',{x1:left,y1:y(v),x2:width-right,y2:y(v),class:'impact-grid'}),svgNode('text',{x:left-6,y:y(v)+3,'text-anchor':'end',class:'chart-label'},v.toFixed(1)))}let segment=[];function flush(){if(!segment.length)return;svg.append(svgNode('path',{d:'M'+segment.map(p=>x(p.index)+','+y(p.delta)).join(' L'),class:'impact-line'}));segment=[]}for(const p of profile){if(p.delta===null)flush();else segment.push(p)}flush()}
 const dots=[];
 for(const p of profile){if(p.mutation)svg.append(svgNode('line',{x1:x(p.index),x2:x(p.index),y1:top-8,y2:height-bottom,class:'impact-mutation'}));const point=svgNode('circle',{cx:x(p.index),cy:p.delta!==null?y(p.delta):height-bottom+18,r:p.mutation?4:2.3,class:'impact-dot'+(p.mutation?' mutation':'')+(p.delta===null?' missing':''),role:'button',tabindex:p.mutation?0:-1,'aria-label':tipFor(result,p.index)+(p.delta!==null?' · 表征变化 '+p.delta.toFixed(3):' · 逐位点差异缺失')});point.append(svgNode('title',{},tipFor(result,p.index)+(p.delta!==null?' · ΔL2 '+p.delta.toFixed(3):' · 逐位点差异缺失')));point.addEventListener('click',()=>onSelect(p.index));point.addEventListener('keydown',e=>{if(e.key==='Enter')onSelect(p.index)});svg.append(point);dots.push(point);svg.append(svgNode('rect',{x:x(p.index)-((width-left-right)/Math.max(1,n))/2,y:height-bottom+6,width:Math.max(1,(width-left-right)/Math.max(1,n)),height:5,fill:REGION_COLORS[p.region]}))}
 for(const i of [1,Math.ceil(n/2),n])svg.append(svgNode('text',{x:x(i),y:height-4,'text-anchor':'middle',class:'chart-label'},profile[i-1]?.label||i));
 const marker=svgNode('line',{x1:-1,x2:-1,y1:top,y2:height-bottom,class:'impact-selection'});svg.append(marker);
 const caption=available?'曲线是模型表征的 ΔL2；轴下空心点表示逐位点差异缺失，粉色虚线标记突变，不能直接解释为活性或功能变化。':result.reference_comparison?.alignment_ambiguous?'比对存在歧义，仅标记一种比对中的序列差异；不显示逐位点表征变化。':'未提供逐位点参考差异；当前仅标记序列突变位置。';container.append(node('p',caption,'chart-caption'));
 return {select(index){marker.setAttribute('x1',x(index));marker.setAttribute('x2',x(index));dots.forEach((dot,i)=>dot.classList.toggle('selected',i+1===index))}};
}
export function compositionView(container,sequence){
 const counts=sequenceComposition(sequence),total=sequence.length||1,svg=svgNode('svg',{viewBox:'0 0 90 90',class:'composition-donut',role:'img','aria-label':'序列碱基组成'});let offset=0;const perimeter=2*Math.PI*31;
 for(const base of 'ACGU'){const portion=counts[base]/total;const arc=svgNode('circle',{cx:45,cy:45,r:31,fill:'none',stroke:BASE_COLORS[base],'stroke-width':11,'stroke-dasharray':`${portion*perimeter} ${perimeter}`,'stroke-dashoffset':-offset*perimeter,transform:'rotate(-90 45 45)'});arc.append(svgNode('title',{},base+'：'+counts[base]+' nt'));svg.append(arc);offset+=portion}
 svg.append(svgNode('text',{x:45,y:43,'text-anchor':'middle',class:'donut-number'},sequence.length),svgNode('text',{x:45,y:57,'text-anchor':'middle',class:'donut-unit'},'nt'));container.append(svg);return counts;
}
