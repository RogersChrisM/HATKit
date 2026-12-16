"""
FileName: test_runner.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Tests for bin/hatkit-run on a toy pipeline (no external tools needed).

Script Requirements:
    pytest, bash

Associated Package:
    HATKit

First version: 2026-11-10
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    pytest tests/test_runner.py
"""

import os
import subprocess
from pathlib import Path

import pytest

RUNNER = Path(__file__).resolve().parents[1] / "bin" / "hatkit-run"

STEPS = """\
step make        make.sh               -- "${GREETING} world" "two words"
step count       count.py  after=make
step fig         fig.py    after=count plot=1
step boom        boom.sh
step after_boom  after.sh  after=boom
"""
SCRIPTS = {
    "make.sh": 'printf "%s|%s\\n" "$1" "$2" > "$RUN_DIR/shared.txt"; touch "$STEP_DIR/made"\n',
    "count.py": "import os\nt = open(os.environ['RUN_DIR'] + '/shared.txt').read()\n"
    "open(os.environ['STEP_DIR'] + '/n.txt', 'w').write(str(len(t.split())))\n",
    "helper.py": "VALUE = 42\n",
    "boom.sh": "exit 3\n",
    "after.sh": "true\n",
}


@pytest.fixture
def pipe(tmp_path):
    """
    Toy pipeline on disk: config.sh, steps.sh and five step scripts.

    Params:
        - tmp_path (Path): pytest temporary directory.

    Returns:
        - pipe (Path): the pipeline directory.
    """
    p = tmp_path / "toy"
    (p / "scripts").mkdir(parents=True)
    (p / "config.sh").write_text('GREETING="hello"\n')
    (p / "steps.sh").write_text(STEPS)
    for name, body in SCRIPTS.items():
        (p / "scripts" / name).write_text(body)
    return p


def run(pipe, *args, env=None, cwd=None):
    """
    Run bin/hatkit-run on the toy pipeline without a site config.

    Params:
        - pipe (Path): pipeline directory.
        - args (str): runner options.
        - env (dict): extra environment variables. Default None.
        - cwd (Path): working directory. Default the pipeline's parent.

    Returns:
        - result (subprocess.CompletedProcess): exit code and captured output.
    """
    e = {**os.environ, "HATKIT_SITE_CONFIG": "/nonexistent", **(env or {})}
    if "HATKIT_PLOTS_DIR" not in (env or {}):
        e.pop("HATKIT_PLOTS_DIR", None)
    return subprocess.run(
        [str(RUNNER), str(pipe), *args],
        capture_output=True,
        text=True,
        env=e,
        cwd=cwd or pipe.parent,
    )


def state(run_dir):
    """
    Read a run's state.tsv.

    Params:
        - run_dir (Path): run directory.

    Returns:
        - status (dict): step name -> status.
    """
    rows = (run_dir / "state.tsv").read_text().splitlines()[1:]
    return {r.split("\t")[0]: r.split("\t")[1] for r in rows}


def test_list_and_dry_run(pipe):
    """
    --list shows the steps in order; --dry-run prints commands and writes nothing.
    """
    out = run(pipe, "--list").stdout
    assert [ln.split()[1] for ln in out.splitlines()[1:]] == [
        "make",
        "count",
        "fig",
        "boom",
        "after_boom",
    ]
    dry = run(pipe, "--dry-run", "--run-dir", str(pipe.parent / "r"))
    assert dry.returncode == 0 and "[1] make: bash" in dry.stdout
    assert "hello\\ world" in dry.stdout and not (pipe.parent / "r").exists()


def test_stops_on_failure_and_records_state(pipe):
    """
    The run stops at the first failure, keeps argument quoting intact and records state.
    """
    r = run(pipe, "--run-dir", str(pipe.parent / "r"))
    assert r.returncode == 3
    rd = pipe.parent / "r"
    assert state(rd) == {"make": "SUCCESS", "count": "SUCCESS", "fig": "SKIPPED", "boom": "FAILED"}
    assert (rd / "shared.txt").read_text() == "hello world|two words\n"  # args quoted intact
    assert (rd / "02_count" / "n.txt").read_text() == "3"
    assert (rd / "config" / "steps.sh").exists() and (rd / "run_info.txt").exists()


def test_keep_going_skips_dependents(pipe):
    """
    --keep-going continues past a failure and skips its dependents.
    """
    r = run(pipe, "--run-dir", str(pipe.parent / "r"), "--keep-going")
    assert r.returncode != 0
    assert state(pipe.parent / "r")["after_boom"] == "SKIPPED"


def test_resume_reruns_only_changed_steps(pipe):
    """
    --resume skips unchanged successful steps and reruns edited ones.
    """
    run(pipe, "--keep-going")
    (pipe / "scripts" / "boom.sh").write_text("true\n")
    (pipe / "scripts" / "count.py").write_text(SCRIPTS["count.py"] + "# edited\n")
    r = run(pipe, "--resume", "latest")
    assert r.returncode == 0, r.stderr
    assert "DONE   make (unchanged" in r.stderr
    assert "RERUN  count" in r.stderr
    run_dir = next(pipe.parent.glob("toy_20*"))
    assert set(state(run_dir).values()) == {"SUCCESS", "SKIPPED"}  # fig still skipped


def test_config_change_invalidates_resume(pipe):
    """
    Editing config.sh makes --resume rerun the steps.
    """
    run(pipe, "--to", "count")
    (pipe / "config.sh").write_text('GREETING="bye"\n')
    r = run(pipe, "--resume", "latest", "--to", "count")
    assert "RERUN  make" in r.stderr and "RERUN  count" in r.stderr


def test_plot_step_from_private_repo(pipe, tmp_path):
    """
    A plot=1 step runs from HATKIT_PLOTS_DIR and can import helpers from scripts/.
    """
    plots = tmp_path / "plots" / "toy"
    plots.mkdir(parents=True)
    (plots / "fig.py").write_text(
        "import os, helper\n"
        "open(os.environ['STEP_DIR'] + '/fig.txt', 'w')"
        ".write(str(helper.VALUE))\n"
    )
    r = run(
        pipe,
        "--run-dir",
        str(tmp_path / "r"),
        "--to",
        "fig",
        env={"HATKIT_PLOTS_DIR": str(tmp_path / "plots")},
    )
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "r" / "03_fig" / "fig.txt").read_text() == "42"  # helper from scripts/


def test_single_step_and_bad_definitions(pipe):
    """
    --step runs one step; unknown keys and forward dependencies are rejected.
    """
    r = run(pipe, "--run-dir", str(pipe.parent / "r"), "--step", "boom")
    assert r.returncode == 3 and state(pipe.parent / "r") == {"boom": "FAILED"}
    (pipe / "steps.sh").write_text("step a make.sh colour=red\n")
    assert "unknown key 'colour'" in run(pipe, "--list").stderr
    (pipe / "steps.sh").write_text("step a make.sh after=b\nstep b make.sh\n")
    assert "not an earlier step" in run(pipe, "--list").stderr
