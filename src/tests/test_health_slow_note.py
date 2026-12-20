"""OPS.299: a site that does not answer /api/health for a while makes the update say what it can see (the site's processes, Apache's error log)."""

import os
import subprocess

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def _wait(tmp_path, curl_body, wait="4"):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    curl = bin_dir / "curl"
    curl.write_text("#!/bin/bash\n" + curl_body)
    curl.chmod(0o755)
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", HEALTH_WAIT_SECONDS=wait, HEALTH_SETTLE_SECONDS="0", HEALTH_SLOW_NOTE_SECONDS="1")
    return subprocess.run(["bash", "-c", f'source "{REPO_DIR}/scripts/deploy-common.sh"; wait_for_health http://x/api/health "the API" "config.json api_base_url"'],
                          env=env, capture_output=True, text=True, timeout=60)


def test_a_site_that_never_answers_gets_one_note_of_what_runs_and_the_warning(tmp_path):
    proc = _wait(tmp_path, "exit 28\n")
    assert proc.returncode == 1
    assert proc.stdout.count("the site's processes:") == 1
    assert "the health check of the API failed" in proc.stderr + proc.stdout


def test_a_site_that_answers_late_says_how_late(tmp_path):
    counter = tmp_path / "count"
    body = f'n=$(cat {counter} 2>/dev/null || echo 0); echo $((n+1)) > {counter}\nif (( n < 3 )); then exit 28; fi\nprintf \'ok\\n200\'\n'
    proc = _wait(tmp_path, body, wait="30")
    assert proc.returncode == 0
    assert "the site answered" in proc.stdout and "the site's processes:" in proc.stdout


def test_a_credential_in_an_error_log_line_is_masked_in_the_update_log(tmp_path):
    error_log = tmp_path / "error.log"
    error_log.write_text("[wsgi:error] redis.exceptions.ConnectionError: redis://planetgen:SECRETPASSWORD123@127.0.0.1:6379/0\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    curl = bin_dir / "curl"
    curl.write_text("#!/bin/bash\nexit 28\n")
    curl.chmod(0o755)
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", HEALTH_WAIT_SECONDS="3", HEALTH_SETTLE_SECONDS="0", HEALTH_SLOW_NOTE_SECONDS="1",
               HEALTH_ERROR_LOGS=str(error_log))
    proc = subprocess.run(["bash", "-c", f'source "{REPO_DIR}/scripts/deploy-common.sh"; wait_for_health http://x/api/health "the API" "config.json api_base_url"'],
                          env=env, capture_output=True, text=True, timeout=60)
    text = proc.stdout + proc.stderr
    assert "Apache's error log:" in text and "ConnectionError" in text
    assert "SECRETPASSWORD123" not in text


def _apache_dir(tmp_path, sites):
    enabled = tmp_path / "apache" / "sites-enabled"
    enabled.mkdir(parents=True)
    for name, text in sites.items():
        (enabled / name).write_text(text)
    return str(tmp_path / "apache")


def _wait_404(tmp_path, sites):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    curl = bin_dir / "curl"
    curl.write_text("#!/bin/bash\nprintf 'nf\\n404'\n")
    curl.chmod(0o755)
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", HEALTH_WAIT_SECONDS="3", HEALTH_SETTLE_SECONDS="0", HEALTH_SLOW_NOTE_SECONDS="1",
               HEALTH_ERROR_LOGS="/nonexistent", HEALTH_APACHE_DIR=_apache_dir(tmp_path, sites))
    proc = subprocess.run(["bash", "-c", f'source "{REPO_DIR}/scripts/deploy-common.sh"; wait_for_health http://localhost/api/health "the API" "config.json api_base_url"'],
                          env=env, capture_output=True, text=True, timeout=60)
    return proc.stdout + proc.stderr


def test_a_404_with_no_planetgen_site_enabled_says_to_enable_it(tmp_path):
    text = _wait_404(tmp_path, {"000-default.conf": "<VirtualHost *:80>\nDocumentRoot /var/www/html\n</VirtualHost>\n"})
    assert "no enabled Apache site mounts the planetGen app" in text and "a2ensite planetgen" in text


def test_a_404_when_the_site_claims_another_name_says_so(tmp_path):
    text = _wait_404(tmp_path, {"planetgen.conf": "<VirtualHost *:80>\nServerName planetgen.example.com\nWSGIScriptAlias / /x/wsgi.py\n</VirtualHost>\n"})
    assert "'localhost' is not a ServerName/ServerAlias of planetgen.conf" in text
