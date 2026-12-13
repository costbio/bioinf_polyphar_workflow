"""Docker image + host wrapper tests. Build the image first:

    docker build --build-arg POLYPHAR_GIT_COMMIT=$(git rev-parse HEAD) \
        -f docker/Dockerfile -t polyphar:dev .
"""
import os
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
IMAGE = "polyphar:dev"
WRAPPER = REPO / "bin" / "polyphar-docker"


@pytest.fixture(scope="session")
def image():
    r = subprocess.run(["docker", "image", "inspect", IMAGE], capture_output=True)
    if r.returncode != 0:
        pytest.skip(f"image {IMAGE} not built (see module docstring for the build command)")
    return IMAGE


def _sh(image, script, **kw):
    return subprocess.run(
        ["docker", "run", "--rm", "--entrypoint", "bash", image, "-c", script],
        capture_output=True, text=True, **kw)


def test_wrapper_writes_into_local_folder(image, tmp_path):
    (tmp_path / "inputs").mkdir()
    (tmp_path / "inputs" / "ids.txt").write_text("P25815\nQ05586\n")
    env = {**os.environ, "POLYPHAR_RUN_DIR": str(tmp_path), "POLYPHAR_VERSION": "dev",
           "POLYPHAR_HOME": str(tmp_path / "home")}
    r = subprocess.run([str(WRAPPER), "ids", "--txt", "inputs/ids.txt", "--no-notify"],
                       cwd=tmp_path, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    out = tmp_path / "00_ids" / "ids.txt"
    assert out.is_file()
    assert out.stat().st_uid == os.getuid()
    assert out.read_text().split() == ["P25815", "Q05586"]


@pytest.mark.docker
def test_image_has_no_dogsite_or_credentials(image):
    r = _sh(image, "find / -xdev -iname 'dogsite*' -not -path '/proc/*' 2>/dev/null; "
                   "echo ---; env")
    assert r.returncode == 0, r.stderr
    found, env = r.stdout.split("---\n", 1)
    assert found.strip() == "", f"dogsite files in image: {found}"
    assert "PUSHOVER_" not in env



@pytest.mark.repo_files
def test_wrapper_rejects_missing_run_dir(tmp_path):
    # Must fail before docker is invoked (no docker / image needed).
    missing = tmp_path / "no_such_run"
    env = {**os.environ, "POLYPHAR_RUN_DIR": str(missing), "POLYPHAR_HOME": str(tmp_path / "home"),
           "PATH": "/usr/bin:/bin"}
    r = subprocess.run([str(WRAPPER), "ids"], env=env, capture_output=True, text=True)
    assert r.returncode == 2
    assert r.stderr.strip() == f"polyphar-docker: run dir {missing} does not exist"
    assert not missing.exists()

