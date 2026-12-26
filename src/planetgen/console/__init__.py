# planetgen/console/__init__.py

"""
The engine console (OPS.437, engine service plan stage 3): a small web app of its own that shows the job engine live and streams the engine's events to the browser. It runs as `planetgen-console.service` (`examples/systemd`) under gunicorn
with many threads, and Apache only proxies `/engine/` to it, so the page that explains why the engine is stuck does not die with the site, and its long streams do not use up mod_wsgi's five threads or its 60 second request limit.
`planetgen.console.app.create_app` builds it; `planetgen.console.wsgi` is what gunicorn loads.
"""
