"""structRFM-tRNA HTTP service.

Runs in two modes:
  * standalone  - "python server/app.py" (or --config config.json); token optional.
  * DSH plugin  - --handshake reads a private token from stdin, prints one JSON
                  handshake line and exits on a 'shutdown' line.

The service always starts. When the external structRFM checkpoints are missing it
reports status: degraded on /health and keeps serving the user interface.
"""
from __future__ import annotations
import argparse
import contextlib
import hmac
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import signal
import sys
import threading
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / 'web'
if str(ROOT / 'core') not in sys.path:
    sys.path.insert(0, str(ROOT / 'core'))

from trna_core import normalize_record, parse_records, MAX_LENGTH  # noqa: E402
from trna_jobs import JobStore  # noqa: E402
from trna_tertiary import TertiaryStore  # noqa: E402
from trna_compare import ComparisonStore  # noqa: E402
from trna_numbering import NumberingStore  # noqa: E402
from trna_batch import TertiaryBatch  # noqa: E402

VERSION = '0.1.0'
HANDSHAKE_KIND = 'dsh-structrfm-trna'

ASSETS = {
    '/': ('trna.html', 'text/html; charset=utf-8'),
    '/trna.js': ('trna.js', 'text/javascript; charset=utf-8'),
    '/trna.css': ('trna.css', 'text/css; charset=utf-8'),
    '/trna-viz.js': ('trna-viz.js', 'text/javascript; charset=utf-8'),
    '/studio.js': ('studio.js', 'text/javascript; charset=utf-8'),
    '/studio-core.js': ('studio-core.js', 'text/javascript; charset=utf-8'),
    '/studio.css': ('studio.css', 'text/css; charset=utf-8'),
    '/phenotype-core.js': ('phenotype-core.js', 'text/javascript; charset=utf-8'),
    '/phenotype-view.js': ('phenotype-view.js', 'text/javascript; charset=utf-8'),
    '/phenotype.css': ('phenotype.css', 'text/css; charset=utf-8'),
    '/queue-view.js': ('queue-view.js', 'text/javascript; charset=utf-8'),
    '/projects.js': ('projects.js', 'text/javascript; charset=utf-8'),
    '/focus-layout.js': ('focus-layout.js', 'text/javascript; charset=utf-8'),
    '/focus-layout.css': ('focus-layout.css', 'text/css; charset=utf-8'),
    '/tertiary.html': ('tertiary.html', 'text/html; charset=utf-8'),
    '/tertiary.js': ('tertiary.js', 'text/javascript; charset=utf-8'),
    '/tertiary.css': ('tertiary.css', 'text/css; charset=utf-8'),
    '/tertiary-core.js': ('tertiary-core.js', 'text/javascript; charset=utf-8'),
    '/tertiary-compare.js': ('tertiary-compare.js', 'text/javascript; charset=utf-8'),
    '/interaction-layer.js': ('interaction-layer.js', 'text/javascript; charset=utf-8'),
}
VENDOR = {
    '/vendor/molstar.js': ('molstar-csp.js', 'text/javascript; charset=utf-8'),
    '/vendor/molstar.css': ('molstar.css', 'text/css; charset=utf-8'),
}


class UnavailableEngine:
    """Explicit placeholder used when the external structRFM stack is absent."""

    def __init__(self, reason):
        self.reason = reason

    def health(self):
        return {'status': 'degraded', 'model_files_present': False, 'loaded_models': [],
                'device': None, 'reasons': [self.reason],
                'note': 'structRFM, torch, BPfold, ViennaRNA and sprinx are optional dependencies; see requirements.txt'}

    def analyze(self, record, options):
        raise RuntimeError('structRFM model files are not configured: ' + self.reason)


def load_config(path=None):
    """Config file (optional) plus environment overrides; no path is baked into the code."""
    data_root = os.environ.get('TRNA_DATA_DIR') or str(ROOT / '.trna-data')
    config = {
        'data_root': data_root,
        'jobs_root': os.path.join(data_root, 'jobs'),
        'cache_root': os.path.join(data_root, 'cache'),
        'temp_root': os.path.join(data_root, 'tmp'),
        'tertiary': {},
        'molstarDir': '',
        'host': '127.0.0.1',
        'port': 8765,
        'token': '',
    }
    candidate = path or os.environ.get('TRNA_CONFIG')
    if candidate:
        file_config = json.loads(Path(candidate).read_text(encoding='utf-8-sig'))
        if not isinstance(file_config, dict):
            raise ValueError('config file must contain a JSON object')
        config.update(file_config)
    config['host'] = os.environ.get('TRNA_HOST', config.get('host') or '127.0.0.1')
    config['port'] = int(os.environ.get('TRNA_PORT', config.get('port') or 8765))
    config['token'] = os.environ.get('TRNA_TOKEN', config.get('token') or '')
    molstar = os.environ.get('TRNA_MOLSTAR_DIR', config.get('molstarDir') or '')
    if molstar and not Path(molstar).is_absolute():
        raise ValueError('molstarDir must be an absolute path or empty (viewer disabled)')
    config['molstarDir'] = molstar
    return config


def make_server(config, engine, token=''):
    store = JobStore(Path(config['jobs_root']), engine)
    tertiary = TertiaryStore(config.get('tertiary'))
    store.tertiary = tertiary
    comparison = ComparisonStore(tertiary, store)
    numbering = NumberingStore(comparison, config.get('toolsDir') or None)
    batch = TertiaryBatch(store, tertiary)
    molstar_dir = config.get('molstarDir') or ''
    vendor_cache = {}
    auth_required = bool(token)

    class Handler(BaseHTTPRequestHandler):
        server_version = 'structrfm-trna/' + VERSION
        protocol_version = 'HTTP/1.1'

        def log_message(self, *args):
            pass

        def send(self, status, value, mime='application/json; charset=utf-8', download=None, headers=None):
            raw = value if isinstance(value, bytes) else json.dumps(value, ensure_ascii=False, allow_nan=False).encode('utf8')
            self.send_response(status)
            self.send_header('Content-Type', mime)
            self.send_header('Content-Length', str(len(raw)))
            self.send_header('Cache-Control', 'no-store')
            self.send_header('X-Content-Type-Options', 'nosniff')
            self.send_header('X-Frame-Options', 'SAMEORIGIN')
            if download:
                self.send_header('Content-Disposition', 'attachment; filename="' + download + '"')
            for key, val in (headers or {}).items():
                self.send_header(key, val)
            self.end_headers()
            if self.command != 'HEAD':
                try:
                    self.wfile.write(raw)
                except (BrokenPipeError, ConnectionResetError):
                    pass

        def authorized(self):
            if not auth_required or hmac.compare_digest(self.headers.get('X-RNA-Token', ''), token):
                return True
            self.send(401, {'error': 'Unauthorized tRNA request'})
            return False

        def body(self):
            length = int(self.headers.get('Content-Length', '0'))
            if not 0 < length <= 2_000_000:
                raise ValueError('JSON request must be 1-2,000,000 bytes')
            if self.headers.get_content_type() != 'application/json':
                raise ValueError('Content-Type must be application/json')

            def reject_constant(value):
                raise ValueError('Non-finite JSON input')

            value = json.loads(self.rfile.read(length), parse_constant=reject_constant)
            if not isinstance(value, dict):
                raise ValueError('JSON object required')
            return value

        def static(self, path):
            if path in ASSETS:
                filename, mime = ASSETS[path]
                data = (WEB / filename).read_bytes()
                scripts = "'self'"
                if molstar_dir and filename == 'tertiary.html':
                    scripts += " 'wasm-unsafe-eval'"
                csp = ("default-src 'self'; script-src " + scripts +
                       "; style-src 'self' 'unsafe-inline'; img-src 'self' blob: data:; "
                       "connect-src 'self'; frame-ancestors 'self'; object-src 'none'; base-uri 'none'")
                self.send(200, data, mime, headers={'Content-Security-Policy': csp})
                return True
            if path in VENDOR:
                if not molstar_dir:
                    self.send(503, {'error': 'Mol* assets are not configured',
                                    'detail': 'set molstarDir in the config file or TRNA_MOLSTAR_DIR'})
                    return True
                filename, mime = VENDOR[path]
                if filename not in vendor_cache:
                    vendor_cache[filename] = (Path(molstar_dir) / filename).read_bytes()
                self.send(200, vendor_cache[filename], mime, headers={'Cache-Control': 'private, max-age=86400'})
                return True
            return False

        def do_GET(self):
            path = urlsplit(self.path).path
            try:
                if self.static(path):
                    return
                if not self.authorized():
                    return
                if path == '/health':
                    health = engine.health() if hasattr(engine, 'health') else {'model_files_present': False}
                    ok = bool(health.get('model_files_present')) and health.get('status') != 'degraded'
                    payload = {'ok': ok, 'status': 'ok' if ok else 'degraded', 'module': 'structrfm-trna',
                               'version': VERSION, 'max_length_nt': MAX_LENGTH,
                               'auth_required': auth_required, 'molstar_configured': bool(molstar_dir)}
                    payload.update(health)
                    payload['ok'] = ok
                    payload['status'] = 'ok' if ok else 'degraded'
                    self.send(200, payload)
                    return
                if path == '/api/jobs':
                    self.send(200, {'jobs': store.list()}); return
                if path == '/api/projects':
                    self.send(200, {'projects': store.list_projects()}); return
                if path == '/api/tertiary':
                    self.send(200, tertiary.catalog()); return
                tertiary_match = re.fullmatch(r'/api/tertiary/([A-Za-z0-9_-]+)/(pdb|geometry|qc)', path)
                if tertiary_match:
                    sample, kind = tertiary_match.groups()
                    raw = tertiary.pdb(sample) if kind == 'pdb' else tertiary.quality(sample) if kind == 'qc' else tertiary.geometry(sample)
                    self.send(200, raw, 'chemical/x-pdb' if kind == 'pdb' else 'application/json' if kind == 'qc' else 'application/octet-stream',
                              sample + ('.pdb' if kind == 'pdb' else '-qc.json' if kind == 'qc' else '-geometry.npz'))
                    return
                match = re.fullmatch(r'/api/jobs/([0-9a-f]{32})(?:/(items/(\d+)|reference|export))?', path)
                if not match:
                    self.send(404, {'error': 'tRNA route not found'}); return
                name, operation, index = match.groups()
                if not operation:
                    self.send(200, store.get(name))
                elif operation.startswith('items/'):
                    self.send(200, store.item(name, int(index)))
                elif operation == 'reference':
                    self.send(200, store.item(name, 'reference'))
                elif operation == 'export':
                    self.send(200, store.export(name).read_bytes(), 'application/zip', 'structrfm-' + name[:8] + '.zip')
            except KeyError:
                self.send(404, {'error': 'Job not found'})
            except (ValueError, FileNotFoundError) as e:
                self.send(400, {'error': str(e)})
            except Exception as e:
                self.send(500, {'error': str(e)})

        def do_POST(self):
            path = urlsplit(self.path).path
            try:
                if not self.authorized():
                    return
                body = self.body()
                if path == '/api/projects':
                    if set(body) != {'name'}:
                        raise ValueError('Project request requires name')
                    self.send(201, store.create_project(body['name'])); return
                if path == '/api/tertiary/compare':
                    self.send(200, comparison.compare(body)); return
                if path == '/api/tertiary/mutation-reference':
                    self.send(200, comparison.references(body)); return
                if path == '/api/tertiary/annotation':
                    self.send(200, comparison.annotation(body)); return
                if path == '/api/numbering':
                    self.send(200, numbering.handle(body)); return
                if path == '/api/numbering/export':
                    self.send(200, numbering.export(body)); return
                if path == '/api/tertiary/generate':
                    self.send(202, tertiary.generate(body)); return
                if path == '/api/tertiary/batch':
                    self.send(202, batch.generate(body)); return
                if path == '/api/tertiary/queue':
                    self.send(200, batch.control(body)); return
                tertiary_match = re.fullmatch(r'/api/tertiary/([A-Za-z0-9_-]+)/(start|cancel)', path)
                if tertiary_match:
                    if body:
                        raise ValueError('Tertiary operation takes an empty object')
                    sample, operation = tertiary_match.groups()
                    self.send(202, tertiary.start(sample) if operation == 'start' else tertiary.cancel(sample)); return
                if path == '/api/jobs':
                    if set(body) - {'text', 'format', 'input_options', 'options', 'reference', 'project'}:
                        raise ValueError('Unknown job request field')
                    input_options = body.get('input_options', {})
                    if not isinstance(input_options, dict):
                        raise ValueError('input_options must be an object')
                    records = parse_records(body.get('text', ''), body.get('format', 'auto'), input_options)
                    reference = normalize_record(body['reference'], {'cca_mode': input_options.get('cca_mode', 'feature')}) if body.get('reference') else None
                    self.send(202, store.submit(records, body.get('options', {}), reference, body.get('project', 'test'))); return
                match = re.fullmatch(r'/api/jobs/([0-9a-f]{32})/(cancel|retry)', path)
                if not match:
                    self.send(404, {'error': 'tRNA route not found'}); return
                name, operation = match.groups()
                self.send(200, store.cancel(name) if operation == 'cancel' else store.retry(name))
            except KeyError:
                self.send(404, {'error': 'Job not found'})
            except RuntimeError as e:
                self.send(409, {'error': str(e)})
            except (ValueError, TypeError) as e:
                self.send(400, {'error': str(e)})
            except Exception as e:
                self.send(500, {'error': str(e)})

    server = ThreadingHTTPServer((config['host'], int(config['port'])), Handler)
    server.daemon_threads = True
    server.structrfm = {'store': store, 'tertiary': tertiary, 'engine': engine}
    return server, store


def build_engine(config):
    """Return the real engine when its optional dependencies resolve, else a stub."""
    try:
        from trna_infer import InferenceEngine
        return InferenceEngine(config), ''
    except Exception as error:  # missing torch/structRFM/BPfold/numpy or unset config keys
        return UnavailableEngine(str(error)), str(error)


def main(argv=None):
    parser = argparse.ArgumentParser(description='structRFM-tRNA local service')
    parser.add_argument('--config', help='path to a JSON config file (default: $TRNA_CONFIG)')
    parser.add_argument('--handshake', action='store_true', help='print a DSH handshake line and read a token from stdin')
    args = parser.parse_args(argv)

    config = load_config(args.config)
    for key in ('cache_root', 'temp_root', 'jobs_root'):
        Path(config[key]).mkdir(parents=True, exist_ok=True)
    os.environ.setdefault('HF_HOME', config['cache_root'] + '/huggingface')
    os.environ.setdefault('TORCH_HOME', config['cache_root'] + '/torch')
    os.environ.setdefault('PYTHONDONTWRITEBYTECODE', '1')

    token = config.get('token') or ''
    if args.handshake:
        config['host'] = '127.0.0.1'
        config['port'] = 0
        first = json.loads(sys.stdin.readline() or '{}')
        token = first.get('token', '')
        if not isinstance(token, str) or len(token) < 32:
            raise RuntimeError('A private startup token is required')

    engine, reason = build_engine(config)
    server, store = make_server(config, engine, token)

    if args.handshake:
        def control():
            for line in sys.stdin:
                if line.strip() == 'shutdown':
                    break
            server.shutdown()
        threading.Thread(target=control, daemon=True).start()
        print(json.dumps({'kind': HANDSHAKE_KIND, 'port': server.server_port}), flush=True)
    else:
        state = 'degraded' if reason else 'ready'
        print('structRFM-tRNA {} listening on http://{}:{} (engine: {})'.format(
            VERSION, config['host'], server.server_port, state), flush=True)
        if reason:
            print('  model stack unavailable: ' + reason, flush=True)
        if not token:
            print('  authentication disabled (set TRNA_TOKEN to require X-RNA-Token on /api/*)', flush=True)
        if not config.get('molstarDir'):
            print('  Mol* viewer disabled (set molstarDir or TRNA_MOLSTAR_DIR to serve /vendor/*)', flush=True)

        def stop(signum, frame):
            threading.Thread(target=server.shutdown, daemon=True).start()
        with contextlib.suppress(ValueError):
            signal.signal(signal.SIGINT, stop)
    try:
        with contextlib.redirect_stdout(sys.stderr):
            server.serve_forever(poll_interval=0.15)
    finally:
        store.tertiary.close()
        store.close()
        server.server_close()


if __name__ == '__main__':
    main()
