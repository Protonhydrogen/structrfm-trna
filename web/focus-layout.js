// Structure-first presentation. Original controls and scientific state stay intact.
const make=(tag,text,cls)=>{const n=document.createElement(tag);if(text!==undefined)n.textContent=text;if(cls)n.className=cls;return n;};
const button=(text,id)=>{const b=make('button',text);b.type='button';if(id)b.id=id;return b;};

export function installFocusLayout({state}){
 const app=document.querySelector('.app'),$=id=>document.getElementById(id);app.dataset.focusLayout='true';
 for(const key of ['projects','library','settings','navigation'])app.dataset[key+'Open']='false';
 const bar=make('header',undefined,'focus-bar'),projects=button('项目','focus-projects'),library=button('序列','focus-library'),views=make('nav',undefined,'focus-views');views.setAttribute('aria-label','结构视图');
 for(const key of ['structure','tertiary'])views.append(document.querySelector('[data-tab="'+key+'"]'));
 const backend=$('backend'),settings=button('设置','focus-settings'),navigation=button('序列','focus-navigation'),more=make('details',undefined,'focus-more'),summary=make('summary','更多'),options=make('div');more.append(summary,options);
 const input=$('toggle-input');input.textContent='编辑输入';options.append(input);
 const modes=document.querySelector('.mode-nav');for(const b of modes.querySelectorAll('button'))b.type='button';modes.classList.add('focus-input-modes');$('analysis-form').prepend(modes);
 for(const key of ['comparison','features','provenance'])options.append(document.querySelector('[data-tab="'+key+'"]'));
 options.append(document.querySelector('.job-actions'));
 bar.append(projects,library,views,backend,settings,navigation,more);app.prepend(bar);
 const rails={projects:document.querySelector('.project-sidebar'),library:document.querySelector('.studio-library')};
 for(const [key,rail]of Object.entries(rails)){rail.id='focus-'+key+'-drawer';rail.setAttribute('aria-label',key==='projects'?'项目与分析记录':'序列与模型列表');const close=button('关闭');close.className='focus-drawer-close';rail.prepend(close);close.onclick=()=>setPanel(key,false);}
 projects.setAttribute('aria-controls',rails.projects.id);library.setAttribute('aria-controls',rails.library.id);
 const toggles={projects,library,settings,navigation};
 function setPanel(key,open){if(open&&['projects','library'].includes(key))for(const other of ['projects','library'])if(other!==key)app.dataset[other+'Open']='false';app.dataset[key+'Open']=String(open);for(const [name,b]of Object.entries(toggles))b.setAttribute('aria-expanded',app.dataset[name+'Open']);if(open&&key==='library')requestAnimationFrame(()=>rails.library.querySelector('button[aria-selected=true]')?.scrollIntoView({block:'nearest'}));}
 for(const [key,b]of Object.entries(toggles))b.onclick=()=>setPanel(key,app.dataset[key+'Open']!=='true');
 const impact=$('impact-section'),changes=make('details',undefined,'focus-change-details');changes.append(make('summary','沿序列的变化分布'),impact);document.querySelector('.studio-visual-controls').append(changes);
 document.querySelector('.studio-layout-menu').hidden=true;
 const params=document.querySelector('.phenotype-details');params.querySelector('summary').textContent='参数';params.classList.add('focus-parameters');
 let lastRecord='';
 function sync(){
  projects.textContent='项目 '+(state.project||'test')+' ▾';projects.title=state.project||'test';projects.setAttribute('aria-label','选择项目：'+(state.project||'test'));library.textContent=(state.result?.id||'选择序列')+' ▾';library.title='选择 tRNA';library.setAttribute('aria-label','选择 tRNA：'+(state.result?.id||''));library.disabled=!state.result;
  const secondary=state.tab==='structure'&&!!state.result;backend.hidden=!secondary;settings.hidden=!secondary;navigation.hidden=!secondary;views.hidden=!state.result;document.querySelector('.job-actions').hidden=!state.job;if(!state.job&&!app.dataset.inputs)app.dataset.inputs='open';
  document.querySelector('.studio-layout-menu').hidden=true;
  const record=state.job?.id+':'+state.result?.id;if(lastRecord&&record!==lastRecord)setPanel('library',false);lastRecord=record;
  const panel=$('phenotype-panel');if(!panel)return;
  const metrics=[...panel.querySelectorAll('.phenotype-metric')];for(const m of metrics){const title=m.querySelector(':scope>span');if(m.dataset.metric==='current-energy')title.textContent='二级 E';if(m.dataset.metric==='mfe')title.textContent='MFE';if(m.dataset.metric==='energy-gap')title.textContent='ΔE';m.title=[...m.children].map(n=>n.textContent).join(' · ');m.dataset.unavailable=String(m.querySelector('strong')?.textContent.startsWith('—'));}panel.querySelector('.phenotype-heading').dataset.unmeasured=metrics[0]?.dataset.unavailable||'false';
  const detailBody=params.querySelector('div');if(detailBody){let full=detailBody.querySelector('.focus-all-metrics');if(!full){full=make('div',undefined,'focus-all-metrics');detailBody.prepend(full)}full.replaceChildren(...metrics.map(m=>{const row=make('p');row.textContent=m.title;return row}));}
 }
 document.addEventListener('click',e=>{if(e.target.closest('.project-item,.project-task'))setPanel('projects',false);if(e.target.closest('#items button'))setPanel('library',false);for(const key of ['projects','library'])if(app.dataset[key+'Open']==='true'&&!rails[key].contains(e.target)&&!toggles[key].contains(e.target))setPanel(key,false);if(!params.contains(e.target))params.open=false;if(!more.contains(e.target))more.open=false;});
 document.addEventListener('keydown',e=>{if(e.key==='Escape'){for(const key of Object.keys(toggles))setPanel(key,false);params.open=false;more.open=false;}});
 sync();return {sync,setPanel};
}

export function installTertiaryFocusLayout(){
 const root=document.querySelector('.tertiary-workspace');root.dataset.focusLayout='true';root.dataset.settingsOpen='false';root.dataset.navigationOpen='true';
 const bar=make('div',undefined,'focus-tertiary-bar'),settings=button('设置','focus-tertiary-settings'),navigation=button('序列','focus-tertiary-navigation');
 const set=(key,b)=>{root.dataset[key+'Open']=String(root.dataset[key+'Open']!=='true');b.setAttribute('aria-expanded',root.dataset[key+'Open']);};
 settings.setAttribute('aria-expanded','false');navigation.setAttribute('aria-expanded','false');settings.onclick=()=>set('settings',settings);navigation.onclick=()=>set('navigation',navigation);
 bar.append(settings,navigation,document.getElementById('reset'),document.getElementById('expand'));root.append(bar);
 const legend=make('div',undefined,'focus-model-legend');legend.id='focus-model-legend';legend.setAttribute('aria-label','当前显示的三维模型');root.append(legend);
 const quality=make('div',undefined,'focus-backbone-quality');quality.id='focus-backbone-quality';quality.setAttribute('role','status');root.append(quality);
 const controls=document.querySelector('.structure-controls'),close=button('关闭设置');close.className='focus-drawer-close';controls.prepend(close);close.onclick=()=>{root.dataset.settingsOpen='false';settings.setAttribute('aria-expanded','false');};
 document.addEventListener('keydown',e=>{if(e.key==='Escape'){root.dataset.settingsOpen='false';root.dataset.navigationOpen='true';settings.setAttribute('aria-expanded','false');navigation.setAttribute('aria-expanded','false');}});
}
