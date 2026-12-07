"""Helpers shared by the example scripts (not part of the package)."""
import subprocess
import sys

# The `qoptct` command is `qoptct.qopt_core:main`; calling it through the interpreter works without a console script on PATH.
_CODE = "import sys; sys.argv[0] = 'qoptct'; from qoptct.qopt_core import main; main()"


def qoptct(*args, check_codes=(0,)):
    """Run `qoptct ARGS...`; print the command and its output; return (exit code, stdout)."""
    cmd = [sys.executable, "-c", _CODE, *map(str, args)]
    print("$ qoptct " + " ".join(map(str, args)))
    r = subprocess.run(cmd, capture_output=True, text=True)
    out = (r.stdout or "").strip()
    if out:
        print(out if len(out) < 1500 else out[:1500] + " ...")
    if r.returncode not in check_codes:
        print(r.stderr.strip()[-1500:])
        raise SystemExit(f"unexpected exit code {r.returncode} (allowed: {check_codes})")
    return r.returncode, r.stdout
