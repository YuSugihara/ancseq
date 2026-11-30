"""Utility helpers for ancseq (logging, formatting)."""

from datetime import datetime
import os
import shlex
import sys

__all__ = ["time_stamp", "clean_cmd", "call_log"]


def time_stamp():
    """Return a standardized timestamp prefix used in logs."""
    return f"[ancseq:{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}]"


def clean_cmd(cmd):
    """Normalize whitespace in a command string or format a command sequence."""
    if isinstance(cmd, (list, tuple)):
        return shlex.join(str(part) for part in cmd)
    return " ".join(str(cmd).split())


def _print_tail(path, stream, max_lines=60):
    """Print up to max_lines trailing lines of a log file if non-empty."""
    if not path or not os.path.isfile(path):
        return False
    with open(path, encoding="utf-8", errors="replace") as log_file:
        lines = log_file.readlines()
    if not any(line.strip() for line in lines):
        return False
    for line in lines[-max_lines:]:
        print(line, end="", file=stream)
    if lines and not lines[-1].endswith("\n"):
        print(file=stream)
    return True


def call_log(err_path, cmd, out_path=None):
    """Report a failed command and its IQ-TREE diagnostic logs to stderr."""
    cmd_str = clean_cmd(cmd)
    print(time_stamp(), f"!!ERROR!! {cmd_str}\n", file=sys.stderr, flush=True)
    print("Please check below:\n", file=sys.stderr)
    printed_err = _print_tail(err_path, sys.stderr)
    if not printed_err:
        printed_out = _print_tail(out_path, sys.stderr)
        if not printed_out:
            print("(No diagnostic output was written by IQ-TREE.)", file=sys.stderr)
