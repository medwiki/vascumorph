# Security and deployment notes — v0.8.0

## Trust boundary

The server exposes an exact allowlist of static application and runtime files only. It does not accept POST/PUT/PATCH/DELETE/OPTIONS, request bodies, arbitrary filenames, query strings, folder paths, DICOM, meshes or measurements. No API tokens, server-side session objects, upload queues, DICOM parsers or numerical allocations exist on the server. The Python HTTP service uses bounded request threads and streams assets in 128 KiB chunks; no request data logging. Host validation, Origin / Fetch Metadata checks, no-store, anti-framing, referrer policy and CSP are retained. No telemetry. The page CSP forbids network connections; the dedicated worker needs same-origin connections to bootstrap the self-hosted runtime, and disables common network primitives after loading all code. The worker message transport uses local structured clone and transferable ArrayBuffers. There are no patient data URLs or server fallback.

The browser application holds DICOM file handles, decoded HU, masks, mesh, route and measurements in volatile memory. It writes no patient data to browser storage APIs, virtual filesystem or server storage. Application code and Python packages are installed in Pyodide's in-memory filesystem. The client filesystem is only read after explicit file selection. Export is an intentional browser download. The OS, browser, GPU driver, extensions, swap, hibernation, crash reporting or backups can persist memory outside application control. Closing a tab or clearing a session is not a guaranteed forensic wipe. Avoid identifying clinical data on unmanaged devices. Browser code necessarily trusts the web server that supplied it; compromise of that server or its runtime dependencies could compromise patient data. Serve the installed assets read-only, audit dependencies, keep browser updated, and use a dedicated origin without other applications, injected scripts or old service workers.

## Reverse proxy example (Nginx)

Use your own TLS certificate paths and actual domain. Run Python on 127.0.0.1:8765. Configure a valid TLS certificate first. The application rejects all data uploads, so no large body allowance is needed. Preserve the original Host header. Application authentication is disabled: anyone who can reach the public HTTPS origin can download the software assets. Add reverse-proxy access controls only if desired. Preserve the versioned runtime cache headers and prevent caching of other responses and disable access logging for this virtual host. Do not apply a second conflicting CSP to worker.js or block WebAssembly. Serve through HTTPS; do not expose raw Python HTTP externally. Apply connection/rate limits appropriate to traffic.

```nginx
server {
    listen 443 ssl;
    server_name angio.example.com;
    ssl_certificate /path/to/fullchain.pem;
    ssl_certificate_key /path/to/privkey.pem;
    access_log off;
    client_max_body_size 1k;
    location / {
        limit_except GET HEAD { deny all; }
        proxy_pass http://127.0.0.1:8765;
        proxy_set_header Host $http_host;
        proxy_set_header Authorization "";
        proxy_set_header X-Forwarded-Proto https;
        proxy_buffering off;
        proxy_request_buffering off;
        proxy_read_timeout 120s;
    }
}
```

Use an unprivileged service account, firewall backend listener, and read-only static assets. Runtime installation fetches from pinned Pyodide release CDN and pinned PyPI metadata with HTTPS; wheel hashes are validated, but no independent dependency audit or provenance verification was performed. A 2 GB server is adequate in principle because it does no image processing; high traffic still consumes bandwidth and HTTP connection slots. For high concurrency, use a production static web server with equivalent allowlists, headers and resource limits.

## Verification limits

Native numeric tests, mocked worker protocol and actual static HTTP tests passed in the consolidated release. Full real WASM and real WebGL integration, independent penetration test, dependency vulnerability scan, actual 2 GB limit load test, and native Windows launch remain unverified. The full actual CTA strong-smoothing rerun timed out; the unchanged tiled filter passed synthetic tests. This is a research preview; do not deploy with identifiable patient data until actual client-side network and security tests pass.
