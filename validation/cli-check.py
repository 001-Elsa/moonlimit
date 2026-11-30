"""Verify CLI invocation, caller-relative paths, and failure exit codes."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
ROOT = Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(prefix='moonlimit-cli-') as temp:
    work = Path(temp)
    # Lightweight legacy example is sufficient to exercise the wrapper contract.
    source = ROOT / 'examples/mixed.json'
    (work / 'input with spaces.json').write_bytes(source.read_bytes())
    def run(*args, **kwargs):
        return subprocess.run([str(ROOT / 'run.sh'), *args], cwd=work,
                              capture_output=True, text=True, **kwargs)
    good = run('input with spaces.json')
    assert good.returncode == 0, good.stderr
    assert isinstance(json.loads(good.stdout), dict)
    assert run().returncode == 2
    assert run('missing.json').returncode == 2
    assert run('input with spaces.json', env={**os.environ, 'MOON_BIN': '/missing/moon'}).returncode == 2
print('PASS: caller-relative input, spaces, JSON output, missing input/tool and arity')
