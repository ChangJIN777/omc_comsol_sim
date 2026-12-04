---
name: windows-cp1252-text-io
description: Loop scripts run on Windows Python 3.14 (cp1252 locale) and a Mac; text I/O needs explicit utf-8 and f-strings must stay pre-3.12 compatible
metadata:
  type: project
---

The user runs `scripts/run_opt_comsol.py` on Windows (conda env `tidy`, Python 3.14, locale cp1252), and COMSOL/MPh also runs on a Mac. A 2026-12-02 crash came from writing dashboard glyphs (box-drawing characters, arrows, >= signs) through `open(path, "w")` without an encoding, and from a child process whose stdout went to a file.

**Why:** On Windows, both the default `open()` encoding and the encoding of stdout redirected to a file are cp1252, so non-ASCII output raises UnicodeEncodeError.

**How to apply:** Any new text-mode `open()` should pass `encoding="utf-8"`. Any subprocess whose stdout goes to a file should get `env=dict(os.environ, PYTHONIOENCODING="utf-8")`. Avoid reusing the same quote character inside an f-string (that needs Python 3.12+), because the Mac Python may be older. WSL python3 has no numpy. Run tests with Windows `python.exe`, which has no pytest.
