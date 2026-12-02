import {spawn, execFileSync} from 'node:child_process';
import {randomBytes} from 'node:crypto';
import {access} from 'node:fs/promises';
import {fileURLToPath} from 'node:url';
import {setTimeout as delay} from 'node:timers/promises';
import {requestLocal} from './local-http.js';

const HANDSHAKE_KIND = 'dsh-structrfm-trna';

// The Python service is launched exactly like a user would launch it standalone;
// interpreter and config path come from the plugin config or the environment.
export function createTrnaBackend(config = {}) {
  let child = null, info = null, pending = null, disposed = false;
  const runtime = config.trna?.runtimeConfig || process.env.TRNA_CONFIG;
  const python = config.trna?.python || process.env.PYTHON || 'python3';
  const script = fileURLToPath(new URL('../server/app.py', import.meta.url));

  async function launch() {
    if (!runtime) throw Error('trna.runtimeConfig is not configured');
    try {await access(runtime);} catch {throw Error('structRFM runtime config not found: ' + runtime);}
    if (disposed) throw Error('tRNA service disposed');
    return new Promise((resolve, reject) => {
      const token = randomBytes(32).toString('hex');
      let command = python;
      let args = ['-B', script, '--config', runtime, '--handshake'];
      if (config.trna?.distribution) {
        command = 'wsl.exe';
        const options = ['-d', config.trna.distribution];
        if (config.trna.user) options.push('-u', config.trna.user);
        options.push('--exec');
        const guestPath = path => execFileSync(command, [...options, 'wslpath', '-a', path], {encoding: 'utf8', windowsHide: true}).trim();
        args = [...options, python, '-B', guestPath(script), '--config', guestPath(runtime), '--handshake'];
      }
      const proc = spawn(command, args,
        {windowsHide: true, stdio: ['pipe', 'pipe', 'pipe']});
      child = proc;
      let buffer = '', settled = false, handshake = false;
      const finish = (error, value) => {
        if (settled) return;
        settled = true; clearTimeout(timer);
        if (error) {proc.kill(); reject(error);} else resolve(value);
      };
      const timer = setTimeout(() => finish(Error('tRNA service startup timed out')), 60000);
      proc.stdout.setEncoding('utf8'); proc.stderr.resume(); proc.stdin.on('error', () => {});
      proc.stdout.on('data', chunk => {
        if (settled || handshake) return;
        buffer += chunk;
        if (buffer.length > 8192) {finish(Error('Invalid tRNA startup response')); return;}
        const end = buffer.indexOf('\n');
        if (end < 0) return;
        try {
          const value = JSON.parse(buffer.slice(0, end));
          if (value.kind !== HANDSHAKE_KIND || !Number.isInteger(value.port) || value.port < 1 || value.port > 65535) throw Error();
          handshake = true;
          const candidate = {origin: 'http://127.0.0.1:' + value.port, token};
          (async () => {
            for (let attempt = 0; attempt < 60; attempt++) {
              if (settled) return;
              try {
                const response = await requestLocal(candidate.origin + '/health', {headers: {'X-RNA-Token': token}, signal: AbortSignal.timeout(1000)});
                await response.arrayBuffer();
                if (response.ok) {info = candidate; finish(null, info); return;}
              } catch {}
              await delay(250);
            }
            finish(Error('tRNA localhost forwarding did not become ready'));
          })().catch(() => finish(Error('tRNA readiness probe failed')));
        } catch {finish(Error('Invalid tRNA startup response'));}
      });
      proc.on('error', () => finish(Error('Unable to launch the structRFM interpreter: ' + python)));
      proc.on('exit', () => {if (child === proc) {child = null; info = null;} finish(Error('tRNA service exited; verify trna.runtimeConfig'));});
      proc.stdin.write(JSON.stringify({token}) + '\n');
    });
  }

  return {
    get running() {return Boolean(child) && Boolean(info);},
    async ensure() {
      if (disposed) throw Error('tRNA service disposed');
      if (info) return info;
      if (!pending) pending = launch().finally(() => {pending = null;});
      return pending;
    },
    async request(path, options = {}) {
      const current = await this.ensure();
      for (let attempt = 0; attempt < 5; attempt++) {
        try {
          return await requestLocal(current.origin + path, {...options,
            headers: {...options.headers, 'X-RNA-Token': current.token}, signal: AbortSignal.timeout(120000)});
        } catch (error) {
          if (attempt === 4 || options.method === 'POST') throw error;
          await delay(200);
        }
      }
    },
    async dispose() {
      disposed = true;
      const proc = child;
      if (!proc) return;
      await new Promise(resolve => {
        let ended = false;
        const finish = () => {if (ended) return; ended = true; clearTimeout(timer); resolve();};
        const timer = setTimeout(() => {proc.kill(); finish();}, 20000);
        proc.once('exit', finish);
        proc.stdin.end('shutdown\n');
        if (proc.exitCode !== null) finish();
      });
      child = null; info = null;
    }
  };
}
