import {isAbsolute, join} from 'node:path';
import {tmpdir} from 'node:os';
import {readFile} from 'node:fs/promises';
import {createHash} from 'node:crypto';
import {streamResponse} from './response-stream.js';
import {createTrnaBackend} from './trna-service.js';
import {createNativeStudio} from './studio.js';
import {createBackgroundStudio} from './studio-background.js';

export const name = 'dsh-structrfm-trna';
export const inject = ['webServer', 'connection', 'tools', 'sessionController', 'permissionPresets'];

export const Config = {'~standard': {version: 1, vendor: name, validate(raw) {
  const value = {...raw};
  const issues = [];
  if (value.stateDir !== undefined && (typeof value.stateDir !== 'string' || !isAbsolute(value.stateDir))) issues.push({message: 'stateDir must be an absolute path'});
  if (value.trna?.runtimeConfig && !isAbsolute(value.trna.runtimeConfig)) issues.push({message: 'trna.runtimeConfig must be an absolute path'});
  if (value.trna?.python && !isAbsolute(value.trna.python)) issues.push({message: 'trna.python must be an absolute path'});
  if (value.molstarDir && !isAbsolute(value.molstarDir)) issues.push({message: 'molstarDir must be an absolute path or omitted'});
  return issues.length ? {issues} : {value};
}}};

const PREFIX = '/trna-api', TRNA = PREFIX + '/trna', VERSION = '0.1.0';
const WEB_ASSETS = ['queue-view.js', 'focus-layout.js', 'focus-layout.css', 'phenotype-core.js', 'phenotype-view.js',
  'projects.js', 'phenotype.css', 'studio.js', 'studio-core.js', 'studio.css',
  'interaction-layer.js'];

function mime(name) {
  return name.endsWith('.css') ? 'text/css; charset=utf-8'
    : name.endsWith('.json') ? 'application/json; charset=utf-8'
    : 'text/javascript; charset=utf-8';
}

function send(res, status, data, type = 'application/json; charset=utf-8', headers = {}) {
  const body = Buffer.isBuffer(data) ? data : Buffer.from(typeof data === 'string' ? data : JSON.stringify(data));
  res.writeHead(status, {'Content-Type': type, 'Content-Length': body.length, 'Cache-Control': 'no-store',
    'X-Content-Type-Options': 'nosniff', 'X-Frame-Options': 'SAMEORIGIN', ...headers});
  res.end(body);
}

async function readBody(req) {
  const length = Number(req.headers['content-length'] || 0);
  if (!Number.isFinite(length) || length > 2000000 || length < 0) throw Error('Request exceeds 2 MB');
  const chunks = []; let size = 0;
  for await (const chunk of req) {size += chunk.length; if (size > 2000000) throw Error('Request exceeds 2 MB'); chunks.push(chunk);}
  return Buffer.concat(chunks);
}

export async function apply(ctx, config) {
  const settings = {...config, stateDir: config?.stateDir || join(tmpdir(), 'dsh-structrfm-trna')};
  const vendorCache = new Map();
  const molstarDir = settings.molstarDir || '';
  const trna = createTrnaBackend(settings);
  const studio = ctx.tools && ctx.sessionController && ctx.permissionPresets
    ? createNativeStudio(ctx, {stateDir: settings.stateDir, background: createBackgroundStudio(trna), verifyJob: async data => {
        if (!/^[0-9a-f]{32}$/.test(data.job_id || '')) throw Error('Invalid job');
        const response = await trna.request('/api/jobs/' + data.job_id);
        if (!response.ok) throw Error('任务不存在');
        const job = await response.json();
        if (job.input_sha256 !== data.context_sha256) throw Error('任务上下文已变化');
      }}) : null;
  if (studio) ctx.effect(() => () => studio.dispose(), 'structrfm-trna: native studio lifecycle');
  ctx.effect(() => () => trna.dispose(), 'structrfm-trna: owned tRNA lifecycle');

  const assets = {
    ...Object.fromEntries(WEB_ASSETS.map(file => ['/' + file, [file, mime(file)]])),
    '/': ['trna.html', 'text/html; charset=utf-8'],
    '/trna.js': ['trna.js', 'text/javascript; charset=utf-8'],
    '/trna.css': ['trna.css', 'text/css; charset=utf-8'],
    '/trna-viz.js': ['trna-viz.js', 'text/javascript; charset=utf-8'],
    '/tertiary.html': ['tertiary.html', 'text/html; charset=utf-8'],
    '/tertiary.js': ['tertiary.js', 'text/javascript; charset=utf-8'],
    '/tertiary-core.js': ['tertiary-core.js', 'text/javascript; charset=utf-8'],
    '/tertiary-compare.js': ['tertiary-compare.js', 'text/javascript; charset=utf-8'],
    '/tertiary.css': ['tertiary.css', 'text/css; charset=utf-8'],
  };
  const vendor = {
    '/vendor/molstar.js': ['molstar-csp.js', 'text/javascript; charset=utf-8'],
    '/vendor/molstar.css': ['molstar.css', 'text/css; charset=utf-8'],
  };

  const handler = async (req, res) => {
    const rejection = ctx.connection.requestRejection(req);
    if (rejection) {req.resume(); send(res, rejection, {error: 'Unauthorized RNA request'}); return;}
    try {
      const pathname = new URL(req.url, 'http://localhost').pathname;
      if (req.method === 'GET' && pathname === PREFIX + '/health') {
        send(res, 200, {ok: true, plugin: name, version: VERSION, modules: ['trna'], molstar: Boolean(molstarDir)});
        return;
      }
      if (!pathname.startsWith(TRNA + '/') && pathname !== TRNA) {req.resume(); send(res, 404, {error: 'RNA route not found'}); return;}
      const path = pathname.slice(TRNA.length);
      if (req.method === 'POST' && ['/studio/bind', '/studio/state', '/studio/poll', '/studio/ack', '/studio/close'].includes(path)) {
        if (!studio) {req.resume(); send(res, 503, {error: '当前 DSH 原生会话接口未就绪'}); return;}
        send(res, 200, await studio.route(path, JSON.parse((await readBody(req)).toString('utf8'))));
        return;
      }
      if (req.method === 'GET' && vendor[path]) {
        const [file, type] = vendor[path];
        if (!molstarDir) {
          send(res, 503, {error: 'Mol* assets are not configured', detail: 'set molstarDir in the plugin config'});
          return;
        }
        if (!vendorCache.has(file)) {
          const data = await readFile(molstarDir + '/' + file);
          vendorCache.set(file, {data, etag: '"' + createHash('sha256').update(data).digest('hex') + '"'});
        }
        const {data, etag} = vendorCache.get(file), headers = {'Cache-Control': 'private, max-age=86400', ETag: etag};
        if (req.headers['if-none-match'] === etag) {res.writeHead(304, headers); res.end(); return;}
        send(res, 200, data, type, headers);
        return;
      }
      if (req.method === 'GET' && assets[path]) {
        const [file, type] = assets[path];
        const content = await readFile(new URL('../web/' + file, import.meta.url));
        const scripts = molstarDir && file === 'tertiary.html' ? "'self' 'wasm-unsafe-eval'" : "'self'";
        send(res, 200, content, type, {'Content-Security-Policy': "default-src 'self'; script-src " + scripts +
          "; style-src 'self' 'unsafe-inline'; img-src 'self' blob: data:; connect-src 'self'; frame-ancestors 'self'; object-src 'none'; base-uri 'none'"});
        return;
      }
      const get = req.method === 'GET' && (path === '/health' || path === '/api/projects' || path === '/api/jobs' || path === '/api/tertiary'
        || /^\/api\/tertiary\/[A-Za-z0-9_-]+\/(pdb|geometry|qc)$/.test(path)
        || /^\/api\/jobs\/[0-9a-f]{32}(?:\/(?:items\/\d+|reference|export))?$/.test(path));
      const post = req.method === 'POST' && (path === '/api/jobs' || path === '/api/projects'
        || ['/api/numbering/export', '/api/numbering', '/api/tertiary/generate', '/api/tertiary/batch', '/api/tertiary/queue',
            '/api/tertiary/compare', '/api/tertiary/mutation-reference', '/api/tertiary/annotation'].includes(path)
        || /^\/api\/tertiary\/[A-Za-z0-9_-]+\/(start|cancel)$/.test(path)
        || /^\/api\/jobs\/[0-9a-f]{32}\/(cancel|retry)$/.test(path));
      if (!get && !post) {req.resume(); send(res, 404, {error: 'tRNA route not found'}); return;}
      const body = post ? await readBody(req) : undefined;
      let response;
      try {
        response = await trna.request(path, {method: req.method, body, headers: body ? {'Content-Type': 'application/json'} : {}});
      } catch (error) {send(res, 503, {error: error.message || 'tRNA service unavailable'}); return;}
      const headers = {'Content-Type': response.headers.get('content-type') || 'application/json; charset=utf-8',
        'Cache-Control': 'no-store', 'X-Content-Type-Options': 'nosniff', 'X-Frame-Options': 'SAMEORIGIN'};
      const disposition = response.headers.get('content-disposition');
      if (disposition) headers['Content-Disposition'] = disposition;
      res.writeHead(response.status, headers);
      await streamResponse(response, res);
    } catch (error) {
      if (!res.headersSent && !res.destroyed) send(res, 400, {error: error.message || 'RNA service request failed'});
      else if (!res.destroyed) res.destroy();
    }
  };
  ctx.effect(() => ctx.webServer.register({kind: 'prefix', path: PREFIX, handler}), 'structrfm-trna: authenticated routes');
}
