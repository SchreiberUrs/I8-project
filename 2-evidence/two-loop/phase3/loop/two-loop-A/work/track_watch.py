"""Service the track while this worker is attached. Print events for the worker."""
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATE = ROOT / 'STATE.json'


def now():
    return datetime.now(timezone.utc)


def controls(name):
    return any((directory / name).is_file() for directory in (ROOT.parent, ROOT))


def persist(state):
    state['updated_utc'] = now().strftime('%Y-%m-%dT%H:%M:%SZ')
    temporary = ROOT / 'work' / 'heartbeat.tmp'
    temporary.write_text(json.dumps(state, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    # Dropbox or a short-lived controller read can temporarily deny replacement.
    # Refresh the timestamp on retry so a delayed write remains a true heartbeat.
    while True:
        try:
            os.replace(temporary, STATE)
            return
        except PermissionError:
            # Some synchronizers deny renaming an existing file while permitting
            # an in-place write through its existing identity.
            state['updated_utc'] = now().strftime('%Y-%m-%dT%H:%M:%SZ')
            blob = (json.dumps(state, ensure_ascii=False, indent=2) + chr(10)).encode('utf-8')
            try:
                with STATE.open('r+b') as stream:
                    stream.write(blob)
                    stream.truncate()
                return
            except PermissionError:
                time.sleep(1)
                temporary.write_bytes(blob)


def handoff(state, label):
    name = now().strftime('%Y%m%dT%H%M%SZ-') + label + '.md'
    if state['progress'] == 'paused by Urs after REPORT-A-0022':
        reflection = ("Track A is paused for usage planning. REPORT-A-0022 records the fixed-gravitino "
                      "dictionary and the rank-six forecast. Resume scientific work only when a new numbered "
                      "instruction arrives. Its starting point is the unmeasured complete rank-six product.")
    else:
        reflection = ("Read the latest outbox report and interim notes before selecting the next calculation. "
                      "Keep the physical CJS parity and the regulator's treatment of orientation tensors explicit. "
                      "A ten-point projection requires the lower BV comparison.")
    text = (f"# Track A {label} handoff\n\n"
            f"Instruction {state['instruction']}. {state['progress']}\n\n"
            f"Next step. {state['next_step']}\n\n"
            f"Filed reports. {', '.join(state['reports_written']) or 'None yet'}.\n\n"
            "## Strategy reflection\n\n"
            f"{reflection}\n")
    (ROOT / 'handoffs' / name).write_text(text, encoding='utf-8')


def tick():
    state = json.loads(STATE.read_bytes())
    state['reports_written'] = sorted(p.stem for p in (ROOT / 'outbox').glob('REPORT-A-*.md'))
    pending = sorted(p.stem for p in (ROOT / 'inbox').glob('INSTR-A-*.md')
                     if p.stem.replace('INSTR-', 'REPORT-', 1) not in state['reports_written'])
    if controls('STOP'):
        handoff(state, 'final')
        state.update(status='stopped', progress='STOP observed. Final handoff filed.', next_step='Stopped.')
        persist(state)
        return 'STOP'
    if controls('PAUSE'):
        state.update(status='waiting', progress='paused', next_step='Poll until PAUSE is removed.')
    elif pending and (state['progress'] == 'paused' or pending[0] != state['instruction']):
        state.update(status='working', instruction=pending[0], progress='Instruction available for review.',
                     next_step='Read the instruction and resume from the latest handoff.')
        persist(state)
        return 'INBOX ' + pending[0]
    elif not pending:
        if state['instruction'] == 'INSTR-A-0023' and 'REPORT-A-0023' in state['reports_written']:
            state.update(status='waiting', progress='paused by Urs after REPORT-A-0022',
                         next_step='Poll inbox in five minutes for a new numbered instruction.')
        elif state['status'] != 'waiting' or state['progress'] == 'paused':
            state.update(status='waiting', progress='Report filed. Polling for the next instruction.',
                         next_step='Poll inbox in five minutes.')
    elif any('--seen=' + name not in sys.argv for name in pending[1:]):
        # A new secondary instruction must be inspected for explicit supersession.
        persist(state)
        return 'INSPECT ' + ', '.join(pending)
    persist(state)
    milestones = list((ROOT / 'handoffs').glob('*.md'))
    reference = max((p.stat().st_mtime for p in milestones), default=(ROOT / 'work' / 'track_watch.py').stat().st_mtime)
    if time.time() - reference >= 7200:
        handoff(state, 'two-hour')
    return None


if __name__ == '__main__':
    while True:
        try:
            event = tick()
        except (PermissionError, json.JSONDecodeError):
            time.sleep(1)
            continue
        if event:
            print(event, flush=True)
            break
        if '--once' in sys.argv:
            break
        # Remain attached to the chat's foreground execution session.
        time.sleep(300)

