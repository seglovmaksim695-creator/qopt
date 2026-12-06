# SPDX-License-Identifier: Apache-2.0
"""Explicit sources of OpenQASM / .qc text (FIX3, AUD3 H6).

Before 0.9 several entry points decided "a string with a newline is the text itself, otherwise a path".  A PATH that
contains a newline (e.g. `//dir/\nOPENQASM 3;\n...`, the first line becomes a `//` comment) was then proved as text,
while the standard-reading gate looked at the file: a false PROVED.  Now:

  * a path (str, bytes or os.PathLike) is always a path: the file is read, whatever characters its name has;
  * text is passed only explicitly, wrapped in `QasmText` (a str subclass), e.g. `aprove(QasmText(txt), spec)`.

`read_source(src)` returns the text of a source; `snapshot(text)` writes text to a private temporary file, so that
engines which need a path read exactly the text that was already checked (read once, then passed on).
"""
import contextlib
import os
import shutil
import tempfile

__all__ = ['QasmText', 'is_text', 'read_source', 'snapshot', 'snapshot_dir', 'write_snapshot']


class QasmText(str):
    """A string that IS the source text (OpenQASM, or a .qc reference), never a path."""
    __slots__ = ()


def is_text(src):
    return isinstance(src, QasmText)


def read_source(src, what='file'):
    """QasmText -> its text; a path (str / bytes / os.PathLike) -> the content of that file (always read).
    Raises OSError (FileNotFoundError, ...) when the file cannot be read; TypeError for other types."""
    if isinstance(src, QasmText):
        return str(src)
    if not isinstance(src, (str, bytes, os.PathLike)):
        raise TypeError('%s: expected a path or qoptct.qsource.QasmText, got %s' % (what, type(src).__name__))
    p = os.fsdecode(os.fspath(src))
    try:
        with open(p, encoding='utf8') as fh:
            return fh.read()
    except FileNotFoundError:
        if '\n' in p or p.lstrip().startswith('OPENQASM'):
            raise FileNotFoundError('%s: no such file (a string is a PATH; pass OpenQASM text as '
                                    'qoptct.qsource.QasmText(text)): %r' % (what, p[:80])) from None
        raise


@contextlib.contextmanager
def snapshot_dir(prefix='qoptct_src_'):
    """A private temporary directory (removed at the end)."""
    d = tempfile.mkdtemp(prefix=prefix)
    try:
        yield d
    finally:
        shutil.rmtree(d, ignore_errors=True)


def write_snapshot(directory, name, text):
    """Write text to directory/name (newline='' keeps the text byte for byte) and return the path."""
    p = os.path.join(directory, name)
    with open(p, 'w', encoding='utf8', newline='') as fh:
        fh.write(text)
    return p


@contextlib.contextmanager
def snapshot(text, suffix='.qasm'):
    """Context manager: a private temporary file that holds exactly `text`; yields its path."""
    with snapshot_dir() as d:
        yield write_snapshot(d, 'src' + suffix, str(text))
