"""Read-only startup configuration; fail closed on invalid active settings."""
import argparse
from dataclasses import dataclass
import ipaddress
from pathlib import Path
import re
import tomllib

@dataclass(frozen=True)
class Settings:
    mode: str
    bind: str
    port: int
    domain: str
    https_port: int
    open_browser: bool

    @property
    def public(self):
        return self.mode == 'server'

    @property
    def authority(self):
        return self.domain + (f':{self.https_port}' if self.https_port != 443 else '')

    @property
    def url(self):
        return f'https://{self.authority}/' if self.public else f'http://127.0.0.1:{self.port}/'


def valid_port(value):
    if type(value) is not int or not 1 <= value <= 65535:
        raise ValueError('Ports must be integers from 1 to 65535')
    return value


def valid_domain(value):
    if not isinstance(value, str):
        raise ValueError('server.domain must be a DNS hostname')
    value = value.lower()
    labels = value.split('.')
    if len(value) > 253 or len(labels) < 2 or not all(re.fullmatch(r'[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?', x) for x in labels) or not re.search(r'[a-z]', labels[-1]):
        raise ValueError('server.domain must be a DNS hostname, without scheme, path or port')
    return value


def read_settings(argv=None, *, default_path=None):
    p = argparse.ArgumentParser(description='VascuMorph local/server configuration')
    p.add_argument('--config', type=Path, default=default_path or Path(__file__).with_name('config.toml'))
    p.add_argument('--mode', choices=('local', 'server'))
    p.add_argument('--port', type=int, help='Override active mode listener port')
    p.add_argument('--bind', help='Override server bind IP (server mode only)')
    p.add_argument('--domain', help='Override server DNS hostname')
    p.add_argument('--https-port', type=int, help='Override external HTTPS proxy port')
    p.add_argument('--no-browser', action='store_true')
    p.add_argument('--public-host', help='Legacy server mode override: domain[:HTTPS port]')
    a = p.parse_args(argv)
    try:
        with a.config.open('rb') as f:
            cfg = tomllib.load(f)
        if set(cfg) - {'mode', 'local', 'server'}:
            raise ValueError('Unknown top-level configuration key')
        local, server = cfg.get('local', {}), cfg.get('server', {})
        if not isinstance(local, dict) or not isinstance(server, dict):
            raise ValueError('local and server must be TOML tables')
        if set(local) - {'port', 'open_browser'} or set(server) - {'bind', 'port', 'domain', 'https_port'}:
            raise ValueError('Unknown configuration setting (local bind is fixed)')
        mode = a.mode or ('server' if a.public_host is not None else cfg.get('mode', 'local'))
        if mode not in ('local', 'server'):
            raise ValueError('mode must be local or server')
        if mode == 'local':
            if any(x is not None for x in (a.bind, a.domain, a.https_port, a.public_host)):
                raise ValueError('Server address/domain options are forbidden in local mode')
            port = valid_port(a.port if a.port is not None else local.get('port', 8765))
            launch = local.get('open_browser', True)
            if type(launch) is not bool:
                raise ValueError('local.open_browser must be true or false')
            return Settings(mode, '127.0.0.1', port, '', 443, launch and not a.no_browser)
        port = valid_port(a.port if a.port is not None else server.get('port', 8765))
        bind = a.bind if a.bind is not None else server.get('bind', '127.0.0.1')
        if not isinstance(bind, str) or '%' in bind:
            raise ValueError('server.bind must be an IPv4 or IPv6 address')
        bind = str(ipaddress.ip_address(bind))
        domain = a.domain if a.domain is not None else server.get('domain', '')
        https_port = a.https_port if a.https_port is not None else server.get('https_port', 443)
        if a.public_host is not None:
            if a.domain is not None or a.https_port is not None:
                raise ValueError('Do not combine --public-host with --domain or --https-port')
            domain, sep, suffix = a.public_host.partition(':')
            if sep:
                https_port = int(suffix)
        domain = valid_domain(domain)
        https_port = valid_port(https_port)
        return Settings(mode, bind, port, domain, https_port, False)
    except (OSError, ValueError, TypeError) as e:
        p.error(str(e))
