"""The compiled kernels cache somewhere writable even when the code tree is read-only to the service user (SEC.37)."""
import os
import subprocess
import sys

import planetgen


def test_an_explicit_numba_cache_dir_is_left_alone(tmp_path):
    assert planetgen.choose_numba_cache_dir({"NUMBA_CACHE_DIR": "/x"}, str(tmp_path)) is None


def test_a_writable_default_folder_is_used(tmp_path, monkeypatch):
    monkeypatch.setattr(planetgen, "NUMBA_CACHE_DEFAULT", str(tmp_path))
    monkeypatch.setattr(os, "geteuid", lambda: 1000)
    assert planetgen.choose_numba_cache_dir({}, "/nonexistent") == str(tmp_path)


def test_a_read_only_code_tree_gets_a_private_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(planetgen, "NUMBA_CACHE_DEFAULT", str(tmp_path / "missing"))
    monkeypatch.setattr(planetgen, "_writable", lambda folder: folder != "/ro" and folder != "/ro/__pycache__" and os.path.isdir(folder))
    monkeypatch.setattr("tempfile.gettempdir", lambda: str(tmp_path))
    folder = planetgen.choose_numba_cache_dir({}, "/ro")
    assert folder == str(tmp_path / ("planetgen-numba-%d" % os.getuid()))
    assert os.path.isdir(folder)


def test_the_kernel_imports_and_caches_into_the_chosen_folder(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "NUMBA_CACHE_DIR"}
    env["NUMBA_CACHE_DIR"] = str(tmp_path)
    src = os.path.dirname(os.path.dirname(os.path.abspath(planetgen.__file__)))
    code = f"import sys; sys.path.insert(0, {src!r}); from planetgen.physics import bright_piece_kernel, field_kernel, state_kernel, radiative_kernel; print('ok')"
    out = subprocess.run([sys.executable, "-I", "-c", code], env=env, capture_output=True, text=True)
    assert out.stdout.strip() == "ok", out.stderr


def test_root_caches_in_a_folder_of_its_own(tmp_path, monkeypatch):
    """Root's runs (the update's warm-up) left subfolders the web user could not write in its folder, and its job failed with "no locator available"."""
    monkeypatch.setattr(planetgen, "NUMBA_CACHE_DEFAULT", str(tmp_path / "numba"))
    (tmp_path / "numba").mkdir()
    monkeypatch.setattr(os, "geteuid", lambda: 0)
    folder = planetgen.choose_numba_cache_dir({}, "/ro")
    assert folder == str(tmp_path / "numba-root") and os.path.isdir(folder)


def test_a_default_folder_with_a_subfolder_this_user_cannot_write_is_not_used(tmp_path, monkeypatch):
    monkeypatch.setattr(planetgen, "NUMBA_CACHE_DEFAULT", str(tmp_path / "numba"))
    (tmp_path / "numba").mkdir()
    monkeypatch.setattr(os, "geteuid", lambda: 1000)
    monkeypatch.setattr(planetgen, "_foreign_subfolders", lambda folder: True)
    monkeypatch.setattr(planetgen, "_writable", lambda folder: folder == str(tmp_path / "numba") or (folder != "/ro" and os.path.isdir(folder)))
    monkeypatch.setattr("tempfile.gettempdir", lambda: str(tmp_path))
    assert planetgen.choose_numba_cache_dir({}, "/ro") == str(tmp_path / ("planetgen-numba-%d" % os.getuid()))


def test_a_foreign_unwritable_subfolder_is_seen(tmp_path):
    if os.geteuid() == 0:
        import pytest
        pytest.skip("root can write anywhere")
    (tmp_path / "physics_abc").mkdir()
    assert not planetgen._foreign_subfolders(str(tmp_path))
    (tmp_path / "physics_abc").chmod(0o500)
    assert planetgen._foreign_subfolders(str(tmp_path))
    (tmp_path / "physics_abc").chmod(0o700)


def test_a_service_user_loads_the_kernels_from_a_read_only_tree_with_root_made_subfolders():
    """The update's failure (12-01): root's warm-up made numba's subfolder inside the service user's cache folder, and the user's job then found "no locator available"."""
    import shutil
    import pytest
    if os.geteuid() != 0 or not shutil.which("setpriv"):
        pytest.skip("needs root and setpriv to run as another user")
    import pathlib
    import tempfile
    src = os.path.dirname(os.path.dirname(os.path.abspath(planetgen.__file__)))
    tmp_path = pathlib.Path(tempfile.mkdtemp())      # not pytest's tmp_path: its folders are root's alone, and the service user must reach the tree
    os.chmod(tmp_path, 0o755)
    tree = tmp_path / "tree"
    shutil.copytree(src, tree, ignore=shutil.ignore_patterns("__pycache__", "tests"))
    for base, dirs, files in os.walk(tree):
        for name in dirs:
            os.chmod(os.path.join(base, name), 0o755)
        for name in files:
            os.chmod(os.path.join(base, name), 0o644)
    folder = tmp_path / "numba"
    folder.mkdir()
    first = "import sys; sys.path.insert(0, %r); from planetgen.physics import bright_piece_kernel" % str(tree)      # root's own run makes numba's subfolder
    subprocess.run([sys.executable, "-I", "-c", first], env={"PATH": os.environ["PATH"], "NUMBA_CACHE_DIR": str(folder)}, check=True, capture_output=True)
    os.chown(folder, 65534, 65534)                                    # the folder is the service user's, the subfolder in it root's
    code = ("import sys; sys.path.insert(0, %r); import planetgen, os; os.environ.pop('NUMBA_CACHE_DIR', None); planetgen.NUMBA_CACHE_DEFAULT = %r; "
            "planetgen._set_numba_cache_dir(); print(os.environ.get('NUMBA_CACHE_DIR')); from planetgen.physics import bright_piece_kernel; print('ok')") % (str(tree), str(folder))
    done = subprocess.run(["setpriv", "--reuid=nobody", "--regid=nogroup", "--clear-groups", sys.executable, "-I", "-c", code],
                          env={"PATH": os.environ["PATH"], "HOME": "/nonexistent"}, capture_output=True, text=True)
    shutil.rmtree(tmp_path, ignore_errors=True)
    assert done.stdout.split()[-1:] == ["ok"], done.stderr[-1500:]
    assert done.stdout.split()[0] != str(folder), done.stdout      # not the folder holding a subfolder this user cannot write
