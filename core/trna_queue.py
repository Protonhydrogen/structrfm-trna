"""One durable queue coordinator; GPU geometry and CPU folds have separate admission."""
from __future__ import annotations
import os,subprocess,threading,time
from pathlib import Path

def resource_snapshot():
    result={'cpu_count':os.cpu_count() or 1}
    try:
        lines=Path('/proc/meminfo').read_text().splitlines()
        result['available_memory_mib']=int(next(x for x in lines if x.startswith('MemAvailable:')).split()[1])/1024
    except (OSError,StopIteration,ValueError):pass
    try:
        raw=subprocess.check_output([os.environ.get('TRNA_NVIDIA_SMI') or 'nvidia-smi','--query-gpu=memory.free','--format=csv,noheader,nounits'],text=True,timeout=3,stderr=subprocess.DEVNULL)
        result['gpu_free_mib']=float(raw.splitlines()[0])
    except (OSError,ValueError,IndexError,subprocess.SubprocessError):pass
    return result

def admission(stage,active,resources):
    if active and any(k not in resources for k in ['cpu_count','available_memory_mib','gpu_free_mib']):return False
    if stage=='geometry' and 'geometry' in active:return False
    cpu=resources.get('cpu_count',1);memory=resources.get('available_memory_mib')
    if stage=='fold' and active.count('fold')>=min(2,max(1,cpu//4)):return False
    if stage=='geometry' and resources.get('gpu_free_mib',4096)<4096:return False
    # Unknown resources permit one worker only. Reserve memory for the OS and the
    # next process's load spike, including workers admitted before the probe.
    if memory is None:return not active
    if memory<3000+2500*(len(active)+1):return False
    if active and cpu<4:return False
    return True

class TertiaryQueue:
    def __init__(self,store):
        self.store=store;self.workers={};self.stop=threading.Event();self.wake=threading.Event()
        self.resources={};self.error=None;self.stream=(store.state_root/'scheduler.lock').open('a+b');self.owner=False
        self.thread=None;self.standby=None

    def start(self):
        if self.acquire():return
        self.standby=threading.Thread(target=self._standby,name='trna-queue-standby',daemon=True);self.standby.start()

    def _standby(self):
        while not self.stop.wait(1):
            with self.store.lock:
                if self.store.closed:return
                if self.acquire():return

    def acquire(self):
        if self.owner:return True
        try:
            if os.name=='posix':
                import fcntl
                fcntl.flock(self.stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
            else:
                import msvcrt
                self.stream.seek(0);self.stream.write(b'0');self.stream.flush();self.stream.seek(0)
                msvcrt.locking(self.stream.fileno(),msvcrt.LK_NBLCK,1)
        except (BlockingIOError,OSError):return False
        self.owner=True;self.store._load_dynamic();self.store._reload_status();self.store._recover_queue()
        self.thread=threading.Thread(target=self._loop,name='trna-tertiary-queue',daemon=True);self.thread.start()
        return True

    def require_owner(self):
        if self.store.closed:raise RuntimeError('三维队列服务已关闭。')
        if not self.acquire():raise RuntimeError('另一个后台服务正在管理三维队列，请使用已连接的工作台。')

    def _loop(self):
        while not self.stop.is_set():
            try:
                resources=resource_snapshot()
                with self.store.lock:
                    self.resources=resources
                    self._tick()
                    self.error=None
            except Exception as e:self.error=str(e)
            self.wake.wait(1);self.wake.clear()

    def _tick(self):
        if self.store.closed:return
        s=self.store;s._recover_stale_lock()
        live=s._live_stage_names()
        for name,value in s.status.items():
            if name in s.records and name not in self.workers and name not in live and value.get('status') in ['running','cancelling']:
                s._recover_queue();break
        external=live-set(self.workers)
        if external or ((s.root/'pilot.lock').exists() and not any(v['stage']=='geometry' for v in self.workers.values())):return
        candidates=sorted(s.status,key=lambda n:s.status[n].get('queued_at',0))
        # Fold ready geometries first; one geometry process can overlap CPU folds.
        for stage in ['fold','geometry']:
            for name in candidates:
                value=s.status[name]
                if name not in s.records or name in self.workers or value.get('status')!='queued' or value.get('paused'):continue
                ready=(s._folder(name)/'geometry-audit.json').exists()
                if stage!=('fold' if ready else 'geometry'):continue
                active=[w['stage'] for w in self.workers.values()]
                if not admission(stage,active,self.resources):continue
                worker={'stage':stage,'process':None}
                self.workers[name]=worker
                value.update(status='running',phase=stage,started_at=value.get('started_at') or time.time(),stage_started_at=time.time(),error=None)
                s._save()
                thread=threading.Thread(target=self._run,args=(name,stage),daemon=True);worker['thread']=thread;thread.start()

    def _run(self,name,stage):
        error=None
        try:
            self.store._execute_stage(name,stage)
            if stage=='fold':self.store._pdb(name)
            else:self.store._geometry(name)
        except Exception as e:error=str(e)
        finally:
            with self.store.lock:
                value=self.store.status[name];cancelled=value.get('cancel_requested',False)
                if self.store.closed:
                    value.update(status='queued',error='服务重载后将自动继续。')
                elif cancelled:value.update(status='cancelled',ended_at=time.time(),error=None)
                elif error:value.update(status='failed',ended_at=time.time(),error=error)
                elif stage=='geometry':value.update(status='queued',phase='fold',error=None)
                else:value.update(status='completed',ended_at=time.time(),error=None)
                self.workers.pop(name,None);self.store._save();self.wake.set()

    def summary(self):
        values=self.store.status
        pending=[n for n,v in values.items() if v.get('status')=='queued']
        running=[n for n,v in values.items() if v.get('status') in ['running','cancelling']]
        return {'coordinator':self.owner,'pending':len(pending),'running':len(running),
            'paused':sum(bool(values[n].get('paused')) for n in pending),'active_ids':running,
            'completed':sum(v.get('status')=='completed' for v in values.values()),
            'failed':sum(v.get('status')=='failed' for v in values.values()),
            'resources':self.resources,'policy':{'gpu_geometry':1,'cpu_folding_max':2,'mode':'auto'},'error':self.error,
            'items':[{'id':n,**v} for n,v in sorted(values.items(),key=lambda pair:pair[1].get('queued_at',0))]}

    def close(self):
        self.stop.set();self.wake.set()
        if self.standby:self.standby.join(5)
        if self.thread:self.thread.join(5)
        # Stop only children owned by this coordinator. Queued state is preserved.
        workers=list(self.workers.values())
        for worker in workers:self.store._terminate_process(worker.get('process'))
        for worker in workers:
            if worker.get('thread'):worker['thread'].join(25)
        if any(worker.get('thread') and worker['thread'].is_alive() for worker in workers):
            raise RuntimeError('三维子进程尚未退出，保留队列所有权。')
        self.stream.close();self.owner=False
