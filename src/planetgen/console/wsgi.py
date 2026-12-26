# planetgen/console/wsgi.py

"""The engine console's WSGI entry (OPS.437): `planetgen-console.service` runs `gunicorn planetgen.console.wsgi:application`."""

from planetgen.console.app import create_app
from planetgen.util import log

log.set_component("console")
log.configure(log.NORMAL, console=False)

application = create_app()
