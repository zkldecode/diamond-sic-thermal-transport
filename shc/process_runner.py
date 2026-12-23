"""Child processes with persistent logs, heartbeats and bounded startup waits."""
import json
import os
from pathlib import Path
import shlex
import signal
import subprocess
import time
from datetime import datetime, timezone


def stamp():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def tail(path, lines=3):
    path = Path(path)
    if not path.exists(): return ''
    with path.open('rb') as f:
        f.seek(max(0, path.stat().st_size - 8192))
        return '\n'.join(f.read().decode(errors='replace').splitlines()[-lines:])


def save_status(path, data):
    temp = path.with_suffix('.json.tmp')
    temp.write_text(json.dumps(data, indent=2) + '\n')
    temp.replace(path)


def stop_child(process):
    if process.poll() is not None: return
    try: os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError: return
    try: process.wait(timeout=10)
    except subprocess.TimeoutExpired:
        try: os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError: pass
        process.wait(timeout=10)


def run_stage(stage, command, case, logfile, timeout=None, heartbeat=30):
    case = Path(case)
    log = case / logfile
    statusfile = case / 'workflow_status.json'
    started = time.monotonic()
    data = dict(stage=stage, state='RUNNING', started_at=stamp(),
                command=command, log=str(log), timeout_seconds=timeout)
    save_status(statusfile, data)
    print(f'[{stamp()}] START {stage}: {shlex.join(command)}', flush=True)
    print(f'[{stamp()}] Log: {log}', flush=True)
    process = None
    try:
        with log.open('w') as output:
            process = subprocess.Popen(command, cwd=case, stdout=output,
                                       stderr=subprocess.STDOUT, start_new_session=True)
            while True:
                elapsed = time.monotonic() - started
                if timeout is not None and elapsed >= timeout:
                    raise TimeoutError(f'{stage} exceeded {timeout:g} s; see {log}')
                wait = min(heartbeat, max(0.01, timeout-elapsed)) if timeout is not None else heartbeat
                try:
                    code = process.wait(timeout=wait)
                    break
                except subprocess.TimeoutExpired:
                    data.update(updated_at=stamp(), elapsed_seconds=round(time.monotonic()-started, 1),
                                log_bytes=log.stat().st_size)
                    save_status(statusfile, data)
                    print(f'[{stamp()}] WAIT {stage}: {data["elapsed_seconds"]} s; log={data["log_bytes"]} bytes', flush=True)
                    if tail(log): print(tail(log), flush=True)
            if code: raise subprocess.CalledProcessError(code, command)
    except BaseException as error:
        if process is not None: stop_child(process)
        data.update(state='TIMEOUT' if isinstance(error, TimeoutError) else 'FAILED',
                    updated_at=stamp(), elapsed_seconds=round(time.monotonic()-started, 1), error=str(error))
        save_status(statusfile, data)
        print(tail(log, 30), flush=True)
        raise
    data.update(state='DONE', updated_at=stamp(), elapsed_seconds=round(time.monotonic()-started, 1))
    save_status(statusfile, data)
    print(f'[{stamp()}] DONE {stage}: {data["elapsed_seconds"]} s', flush=True)
    if stage != 'lammps_help': print(tail(log, 8), flush=True)
    return log
