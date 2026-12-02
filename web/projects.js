// Project names persist on the local backend; legacy jobs belong to test.
export function createProjects(adapter){
 const {state,api,notice,openJob,clearJob}=adapter,$=id=>document.getElementById(id),make=(tag,text,cls)=>{const n=document.createElement(tag);if(text!==undefined)n.textContent=text;if(cls)n.className=cls;return n;};
 let projects=[],jobs=[],revision=0;state.project='test';try{state.project=localStorage.getItem('rna-project')||'test'}catch{}
 const rail=make('aside',undefined,'project-sidebar');rail.setAttribute('aria-label','tRNA 项目');const head=make('div',undefined,'project-heading'),title=make('strong','项目'),add=make('button','＋');add.type='button';add.title='新建项目';add.setAttribute('aria-label','新建项目');head.append(title,add);
 const list=make('div',undefined,'project-list'),form=make('form',undefined,'project-create'),input=make('input'),save=make('button','创建');input.maxLength=80;input.required=true;input.placeholder='项目名称';input.setAttribute('aria-label','新项目名称');form.hidden=true;form.append(input,save);
 const taskTitle=make('div','分析记录','project-task-title'),tasks=make('div',undefined,'project-tasks');rail.append(head,list,form,taskTitle,tasks);document.querySelector('.workspace').prepend(rail);
 add.onclick=()=>{form.hidden=!form.hidden;add.setAttribute('aria-expanded',String(!form.hidden));if(!form.hidden)input.focus()};
 form.onsubmit=async e=>{e.preventDefault();save.disabled=true;try{const p=await api('api/projects',{name:input.value.trim()});form.hidden=true;input.value='';await refresh();await select(p.name)}catch(error){notice(error.message)}finally{save.disabled=false}};
 function setCurrent(name){state.project=name||'test';try{localStorage.setItem('rna-project',state.project)}catch{}render()}
 function render(){
  list.replaceChildren();tasks.replaceChildren();
  for(const p of projects){const b=make('button',undefined,'project-item');b.type='button';b.setAttribute('aria-current',String(p.name===state.project));b.append(make('span',p.name),make('small',String(p.task_count)));b.title=p.name;b.onclick=()=>select(p.name).catch(e=>notice(e.message));list.append(b)}
  const history=jobs.filter(j=>(j.project||'test')===state.project);
  for(const job of history){const b=make('button',undefined,'project-task');b.type='button';b.setAttribute('aria-current',String(job.id===state.job?.id));const date=new Date(job.created_at*1000).toLocaleString('zh-CN',{month:'2-digit',day:'2-digit',hour:'2-digit',minute:'2-digit'});b.append(make('span',date),make('small',job.completed+'/'+job.total+' 条 '+({completed:'已完成',running:'分析中',queued:'排队',partial:'部分完成',failed:'失败',interrupted:'可恢复'}[job.status]||job.status)));b.title='任务 '+job.id;b.onclick=()=>openJob(job.id).catch(e=>notice(e.message));tasks.append(b)}
  if(!history.length)tasks.append(make('p','尚无分析记录','hint'));
  globalThis.rnaFocus?.sync();
 }
 async function refresh(){const own=++revision;const [p,j]=await Promise.all([api('api/projects'),api('api/jobs')]);if(own===revision){projects=p.projects;jobs=j.jobs;render()}return {projects:p.projects,jobs:j.jobs}}
 async function select(name){setCurrent(name);const wanted=state.project;const current=++state.navGeneration;clearJob();const loaded=await refresh();if(current!==state.navGeneration||state.project!==wanted)return;const job=loaded.jobs.find(j=>(j.project||'test')===name);if(job)await openJob(job.id);else adapter.showInput()}
 async function restore(){const generation=state.navGeneration,loaded=await refresh();if(generation!==state.navGeneration)return;let id;try{id=localStorage.getItem('structrfm-last-job')}catch{}const previous=loaded.jobs.find(j=>j.id===id&&(j.project||'test')===state.project)||loaded.jobs.find(j=>(j.project||'test')===state.project);if(previous)await openJob(previous.id)}
 return {refresh,select,setCurrent,restore,render,get jobs(){return jobs}};
}
